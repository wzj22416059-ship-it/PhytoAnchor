#!/usr/bin/env python3
"""Arm-independent M2 comparability benchmark evaluator (protocol v1.3-final §6–§8).

This module consumes a tidy benchmark bundle, not a simulator-internal object:

``--truth`` TSV
    One row per ``(sample_id, gene_id)``.  Required: ``sample_id``, ``gene_id``,
    ``E_count`` (truth expected count), ``CDS_length_bp``, ``chrom``, ``start``,
    ``end``.  Optional: ``orthogroup_id`` (defaults to gene_id),
    ``homology_class`` (default ONE_TO_ONE), ``genotype_state``,
    ``mismatch_stratum`` (NONE/M1..M5), ``is_true_deg``, ``is_true_zero``,
    ``pav_parent`` (A/B) and ``homolog_link``.
``--arms`` TSV
    Long table with columns ``arm``, ``sample_id``, ``gene_id``, ``NumReads``,
    ``TPM`` and optionally ``InfRV_mean``, ``InfRV_var``, ``InfRV``,
    ``multi_map_frac``, ``q_direct``, ``q_group``, ``p_hat``,
    ``comparison_action``, ``prediction_scope``, ``reason_tags`` and
    ``availability_status``.  Missing gene rows are zero-imputed for end-to-end
    views, with structural / unmeasurable status recorded explicitly.
``--q-direct`` TSV
    Scorer output for the primary target arm.  Required: ``sample_id``,
    ``gene_id``, ``q_direct``; optional and authoritative when present:
    ``comparison_action``, ``prediction_scope``, ``reason_tags``.  Duplicate
    ``(sample_id, gene_id)`` keys fail fast.  If an ``arm`` column exists only
    rows matching ``--target-arm`` are applied; otherwise the table is scoped to
    the target arm only.  External q-direct scores are never injected into the
    paired M5-OFF arms (which use their own columns only).
``--m5-off-arms`` TSV (optional)
    Same schema as ``--arms`` for the paired M5-OFF run.  Its primary G3
    statistic is reported alongside M5-ON; it is never used to replace ON.

Important boundaries implemented here
-------------------------------------
* ``q_direct`` is scored on individual-gene error.  We never sum counts over an
  orthogroup before computing it.  OG sums are only used to align coordinate
  spaces and define gene blocks; ``GROUP_ONLY`` is reported separately.
* AURC and E-AURC use deterministic expected tie-group prefix risk
  ``(e0 + j * (k/m)) / (n0 + j)`` for a tie group of size ``m`` with total loss
  ``k`` after ``n0`` rows with cumulative loss ``e0``; point estimates and
  every bootstrap replicate are therefore invariant to row order.
* ``comparison_action`` supplied by the scorer is authoritative for G2/G4;
  ``--abstain-threshold`` is used only when the column is absent (or blank) and
  the fallback is explicitly logged.  GROUP_ONLY rows (by action or scope) are
  excluded from individual-gene G2/G3/G4 regardless of input path.
* Primary universe: ``U_ref_expr(s) = {g: E_count(g,s) >= 10}``.
* Primary scale: ``log2(cgCPM + 1)`` with the exact common-gene formulas of
  protocol §6.0.  ``cgCPM_hat`` and ``cgCPM_true`` use the same universe.
* Unique primary G3 statistic: median over samples of paired
  ``ΔE-AURC(s) = E-AURC_s(q_direct) - E-AURC_s(baseline)``.  It is recomputed
  in every 100 kb / shared-orthogroup gene-block bootstrap replicate
  (B=1000, seed=20261218 by default).  Pooled ``(g,s)`` Δ is descriptive only.
* B0 constant-risk, B1 higher predicted cgCPM, B2 longer CDS, B3 ``-InfRV``
  (Salmon canonical formula), B4 true-loss oracle.
* Block components connect shared ``orthogroup_id``/``homolog_link`` and
  same-chromosome starts within 100 kb (single-link components are reported
  as a block-size distribution); non-overlapping fixed 100 kb bins are run as
  the chaining sensitivity check.
* G5 (cross-species PRJDB14723) and G6 (optional calibration) are emitted as
  explicit NOT_EVALUABLE unless their inputs are present (G6 needs p_hat);
  this evaluator never touches held-out FASTQs.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

LOCKED_ARMS = (
    "Single-Parent A", "Single-Parent B", "Single-Parent ITAG4.0",
    "Naive Dual-Parent v1", "v2-Tier2", "Two-Pass-b", "Terminus",
)
BASELINES = ("B0", "B1", "B2", "B3", "B4")
BOOTSTRAP_B = 1000
BOOTSTRAP_SEED = 20261218
BLOCK_BP = 100_000
ABSTAIN_THRESHOLD = 0.5
PRIMARY_UNIVERSE_MIN = 10.0
LOSS_THRESHOLD = 1.0


# ---------------------------------------------------------------------------
# small numeric/data helpers
# ---------------------------------------------------------------------------
def _read_table(path: Path, sep: str | None = None) -> pd.DataFrame:
    p = Path(path)
    if sep is None:
        name = p.name.lower()
        sep = "\t" if (name.endswith(".tsv") or name.endswith(".tsv.gz")
                       or name.endswith(".txt") or name.endswith(".txt.gz")) else ","
    return pd.read_csv(p, sep=sep)


def _text_value(value) -> str:
    """Missing-value-safe scalar to stripped text (pandas 3.x compatible)."""
    if value is None:
        return ""
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    text = str(value).strip()
    return "" if text.lower() in {"nan", "none", "<na>"} else text


def _clean_text(series) -> pd.Series:
    return series.map(_text_value)


def _truthy(value) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if value is None:
        return False
    try:
        if pd.isna(value):
            return False
    except (TypeError, ValueError):
        pass
    text = str(value).strip().lower()
    if text in {"1", "true", "yes", "y", "t"}:
        return True
    if text in {"0", "false", "no", "n", "f", "", "nan", "none"}:
        return False
    try:
        return float(text) != 0.0
    except (TypeError, ValueError):
        return False


def _json_safe(value):
    if isinstance(value, dict):
        return {str(k): _json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating, float)):
        if math.isfinite(float(value)):
            return float(value)
        return None
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if value is pd.NA:
        return None
    return value


def _finite(x) -> bool:
    try:
        return math.isfinite(float(x))
    except (TypeError, ValueError):
        return False


def _numeric(series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce")


def _ci95(values) -> list[float]:
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) == 0:
        return [float("nan"), float("nan")]
    lo, hi = np.percentile(arr, [2.5, 97.5])
    return [float(lo), float(hi)]


def _prepare_truth(truth: pd.DataFrame) -> pd.DataFrame:
    df = truth.copy()
    required = {"sample_id", "gene_id", "E_count"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"truth table lacks columns: {sorted(missing)}")
    df["sample_id"] = df["sample_id"].astype(str).str.strip()
    df["gene_id"] = df["gene_id"].astype(str).str.strip()
    if "orthogroup_id" not in df.columns:
        df["orthogroup_id"] = df["gene_id"]
    df["orthogroup_id"] = df["orthogroup_id"].astype(str).str.strip()
    df["E_count"] = _numeric(df["E_count"])
    for col, default in (("chrom", ""), ("start", np.nan), ("end", np.nan),
                         ("CDS_length_bp", np.nan), ("homology_class", "ONE_TO_ONE"),
                         ("genotype_state", ""), ("mismatch_stratum", "NONE"),
                         ("pav_parent", "")):
        if col not in df.columns:
            df[col] = default
    for col in ("start", "end", "CDS_length_bp"):
        df[col] = _numeric(df[col])
    for col in ("is_true_deg", "is_true_zero"):
        if col not in df.columns:
            df[col] = False
        else:
            df[col] = df[col].map(_truthy)
    if "homolog_link" not in df.columns:
        df["homolog_link"] = ""
    if df.duplicated(["sample_id", "gene_id"]).any():
        raise ValueError("truth table has duplicated (sample_id, gene_id) rows")
    return df


VALID_COMPARISON_ACTIONS = ("DIRECT", "GROUP_ONLY", "PRESENCE_ONLY", "ABSTAIN")


def _normalise_action_series(series) -> pd.Series:
    text = _clean_text(series).str.upper()
    allowed = {"", *VALID_COMPARISON_ACTIONS}
    bad = sorted(set(text[~text.isin(allowed)]))
    if bad:
        raise ValueError(f"unknown comparison_action value(s): {bad}")
    return text


def _normalise_scope_series(series) -> pd.Series:
    return _clean_text(series).str.upper().replace({"NAN": "", "NONE": ""})


def _prepare_q_direct(q_direct: pd.DataFrame, target_arm: str | None) -> pd.DataFrame:
    """Validate and scope an external scorer table (never keep-last duplicates)."""
    q = q_direct.copy()
    for col in ("sample_id", "gene_id", "q_direct"):
        if col not in q.columns:
            raise ValueError(f"--q-direct table lacks required column {col!r}")
    q["sample_id"] = _clean_text(q["sample_id"])
    q["gene_id"] = _clean_text(q["gene_id"])
    optional = [c for c in ("comparison_action", "prediction_scope", "reason_tags", "q_group")
                if c in q.columns]
    if "arm" in q.columns:
        q["arm"] = _clean_text(q["arm"])
        if target_arm is not None:
            q = q.loc[q["arm"].eq(str(target_arm))].copy()
            if q.empty:
                raise ValueError(
                    f"--q-direct table has an arm column but no rows for target arm {target_arm!r}")
    if q.duplicated(["sample_id", "gene_id"]).any():
        dup = q.loc[q.duplicated(["sample_id", "gene_id"], keep=False),
                    ["sample_id", "gene_id"]].head(3).to_dict("records")
        raise ValueError(f"--q-direct table has duplicated (sample_id, gene_id) keys, e.g. {dup}")
    if "comparison_action" in q.columns:
        q["comparison_action"] = _normalise_action_series(q["comparison_action"])
    if "prediction_scope" in q.columns:
        q["prediction_scope"] = _normalise_scope_series(q["prediction_scope"])
    q = q[["sample_id", "gene_id", "q_direct"] + optional].copy()
    q["q_direct"] = _numeric(q["q_direct"])
    return q


def _resolve_arm_frame(truth: pd.DataFrame, arms: pd.DataFrame, target_arm: str,
                       q_direct: pd.DataFrame | None = None) -> pd.DataFrame:
    """Merge truth with one arm (all expected keys) and compute cgCPM/losses.

    Returns the raw merged arm frame including GROUP_ONLY rows; callers use
    ``_group_only_mask`` / ``prepare_arm_frame`` to exclude them from
    individual-gene scoring.  External ``q_direct`` is applied only to this
    target arm; M5-OFF arms are resolved without it.
    """
    truth = _prepare_truth(truth)
    if "arm" not in arms.columns:
        raise ValueError("arms table lacks an 'arm' column")
    arm = arms.loc[arms["arm"].astype(str).str.strip() == str(target_arm)].copy()
    if arm.empty:
        raise ValueError(f"arm {target_arm!r} is absent from the arms table")
    arm["sample_id"] = _clean_text(arm["sample_id"])
    arm["gene_id"] = _clean_text(arm["gene_id"])
    if arm.duplicated(["sample_id", "gene_id"]).any():
        raise ValueError(f"arm {target_arm!r} has duplicated (sample_id, gene_id) rows")
    if q_direct is not None:
        q = _prepare_q_direct(q_direct, target_arm)
        # Scorer-supplied action/scope/tags are authoritative; drop arm copies
        # only when q actually supplies that column, so a partial q table does
        # not erase arm-side GROUP_ONLY scope metadata.
        q_provides = [c for c in ("q_direct", "q_group", "comparison_action",
                                  "prediction_scope", "reason_tags") if c in q.columns]
        drop_cols = [c for c in q_provides if c in arm.columns]
        arm = arm.drop(columns=drop_cols).merge(
            q, on=["sample_id", "gene_id"], how="left", validate="many_to_one")
    if "comparison_action" in arm.columns:
        arm["comparison_action"] = _normalise_action_series(arm["comparison_action"])
    if "prediction_scope" in arm.columns:
        arm["prediction_scope"] = _normalise_scope_series(arm["prediction_scope"])
    arm_all_group_only = bool(
        len(arm) > 0
        and ("prediction_scope" in arm.columns or "comparison_action" in arm.columns)
        and _group_only_mask(arm).all())
    keep = [c for c in ("sample_id", "gene_id", "NumReads", "TPM", "InfRV_mean",
                        "InfRV_var", "InfRV", "multi_map_frac", "q_direct", "q_group",
                        "p_hat", "prediction_scope", "comparison_action", "reason_tags",
                        "availability_status") if c in arm.columns]
    arm = arm[keep].copy()
    merged = truth.merge(arm, on=["sample_id", "gene_id"], how="left", validate="many_to_one")
    if arm_all_group_only:
        # A group-only arm has no individual-gene rows at all; unmatched truth
        # keys are also covered by the group-only declaration, not UNMEASURABLE
        # individual genes.
        merged["prediction_scope"] = "GROUP_ONLY"
    merged["observed_in_arm"] = merged["NumReads"].notna()
    for col in ("NumReads", "TPM"):
        if col not in merged.columns:
            merged[col] = 0.0
        merged[col] = _numeric(merged[col]).fillna(0.0)
    # Explicit availability is preferred.  Otherwise derive only the obvious
    # single-parent PAV structural absence; everything else is MEASURED when a
    # row exists and UNMEASURABLE when it is absent.
    if "availability_status" not in merged.columns:
        merged["availability_status"] = ""
    status = _clean_text(merged["availability_status"]).str.upper()
    missing = status.eq("")
    arm_name = str(target_arm).lower()
    is_pav = _clean_text(merged["homology_class"]).str.upper().str.startswith("PAV")
    pav_parent = _clean_text(merged["pav_parent"]).str.upper()
    inferred_missing = np.where(
        ("single-parent a" in arm_name) & is_pav & pav_parent.eq("B"),
        "STRUCTURAL_ABSENCE",
        np.where(("single-parent b" in arm_name) & is_pav & pav_parent.eq("A"),
                 "STRUCTURAL_ABSENCE", "UNMEASURABLE"))
    present_status = np.where(merged["is_true_zero"], "TRUE_ZERO", "MEASURED")
    derived = np.where(merged["observed_in_arm"].to_numpy(), present_status, inferred_missing)
    merged["availability_status"] = np.where(missing.to_numpy(), derived, status.to_numpy())
    merged["in_U_ref_expr"] = merged["E_count"] >= PRIMARY_UNIVERSE_MIN
    # Exact common-gene CPM formulas.  An all-zero expressed library has
    # denominator 0 on U_ref_expr: cgCPM_hat is defined as 0 for every
    # expressed gene and the loss is forced to the maximal severe category.
    per_sample_true = merged.loc[merged["in_U_ref_expr"]].groupby("sample_id")["E_count"].sum()
    per_sample_hat = merged.loc[merged["in_U_ref_expr"]].groupby("sample_id")["NumReads"].sum()
    denom_true = merged["sample_id"].map(per_sample_true)
    denom_hat = merged["sample_id"].map(per_sample_hat)
    merged["cgCPM_true"] = 1e6 * merged["E_count"] / denom_true
    with np.errstate(divide="ignore", invalid="ignore"):
        hat = 1e6 * merged["NumReads"] / denom_hat
    zero_lib = merged["in_U_ref_expr"] & denom_hat.notna() & denom_hat.le(0.0)
    merged["cgCPM_hat"] = hat.where(~zero_lib, 0.0)
    zero_samples = set(merged.loc[zero_lib, "sample_id"].astype(str))
    merged["all_zero_library"] = merged["sample_id"].astype(str).isin(zero_samples)
    merged["log2_cgcpm_true_p1"] = np.log2(merged["cgCPM_true"] + 1.0)
    merged["log2_cgcpm_hat_p1"] = np.log2(merged["cgCPM_hat"] + 1.0)
    merged["delta"] = merged["log2_cgcpm_hat_p1"] - merged["log2_cgcpm_true_p1"]
    merged["loss_cat_2x"] = merged["delta"].abs().ge(LOSS_THRESHOLD).astype(float)
    merged["loss_cat_4x"] = merged["delta"].abs().ge(2.0).astype(float)
    merged["loss_cat_1_5x"] = merged["delta"].abs().ge(0.585).astype(float)
    merged["loss_abs"] = merged["delta"].abs().astype(float)
    merged["loss_sq"] = merged["loss_abs"] ** 2
    if zero_lib.any():
        for col in ("loss_cat_2x", "loss_cat_4x", "loss_cat_1_5x"):
            merged[col] = merged[col].mask(zero_lib, 1.0)
        severe_abs = merged["delta"].abs().clip(lower=2.0)
        merged["loss_abs"] = merged["loss_abs"].where(~zero_lib, severe_abs)
        merged["loss_sq"] = merged["loss_sq"].where(~zero_lib, merged["loss_abs"] ** 2)
    merged["log2_numreads_hat_p1"] = np.log2(merged["NumReads"] + 1.0)
    merged["log2_tpm_hat_p1"] = np.log2(merged["TPM"] + 1.0)
    total_reads = merged.groupby("sample_id")["NumReads"].transform("sum")
    with np.errstate(divide="ignore", invalid="ignore"):
        full_cpm = np.where(total_reads > 0, 1e6 * merged["NumReads"] / total_reads, 0.0)
    merged["log2_full_cpm_hat_p1"] = np.log2(full_cpm + 1.0)
    # InfRV: accept an explicit value, otherwise the Swish canonical formula.
    if "InfRV" in merged.columns:
        merged["InfRV_value"] = _numeric(merged["InfRV"])
    else:
        merged["InfRV_value"] = np.nan
    if "InfRV_mean" in merged.columns and "InfRV_var" in merged.columns:
        mean = _numeric(merged["InfRV_mean"])
        var = _numeric(merged["InfRV_var"])
        formula = np.maximum(0.0, (var - mean) / (mean + 5.0)) + 0.01
        merged["InfRV_value"] = merged["InfRV_value"].fillna(formula)
    merged["B1"] = merged["cgCPM_hat"]
    merged["B2"] = merged["CDS_length_bp"]
    merged["B3"] = -merged["InfRV_value"]
    merged["B4"] = -merged["loss_cat_2x"]
    if "q_direct" not in merged.columns:
        merged["q_direct"] = np.nan
    if "q_group" not in merged.columns:
        merged["q_group"] = np.nan
    for col in ("q_direct", "p_hat", "q_group"):
        if col in merged.columns:
            merged[col] = _numeric(merged[col])
    return merged


def _group_only_mask(frame: pd.DataFrame) -> pd.Series:
    scope = (_normalise_scope_series(frame["prediction_scope"])
             if "prediction_scope" in frame.columns
             else pd.Series([""] * len(frame), index=frame.index))
    action = (_normalise_action_series(frame["comparison_action"])
              if "comparison_action" in frame.columns
              else pd.Series([""] * len(frame), index=frame.index))
    return scope.eq("GROUP_ONLY") | action.eq("GROUP_ONLY")


def _individual_frame(merged: pd.DataFrame, target_arm: str) -> pd.DataFrame:
    group_only = _group_only_mask(merged)
    arm = merged.loc[~group_only].copy().reset_index(drop=True)
    if arm.empty:
        raise ValueError(f"arm {target_arm!r} has only GROUP_ONLY rows; use evaluate_group_only")
    return arm


def prepare_arm_frame(truth: pd.DataFrame, arms: pd.DataFrame, target_arm: str,
                      q_direct: pd.DataFrame | None = None) -> pd.DataFrame:
    """Merge truth with one arm and compute exact cgCPM, deltas and losses.

    GROUP_ONLY rows (by ``prediction_scope`` or authoritative
    ``comparison_action``) are excluded from the returned individual-gene
    frame regardless of whether they arrived via the arm table or --q-direct.
    """
    merged = _resolve_arm_frame(truth, arms, target_arm, q_direct)
    return _individual_frame(merged, target_arm)


# ---------------------------------------------------------------------------
# Risk–coverage / E-AURC
# ---------------------------------------------------------------------------
def aurc(losses, scores) -> float:
    """Area under the risk–coverage curve (lower is better).

    Rows are ordered from highest reliability score to lowest.  Ties are NOT
    broken by input order: for a tie group of ``m`` rows with total loss ``k``
    preceded by ``n0`` rows with cumulative loss ``e0``, the expected prefix
    risk at the ``j``-th position inside the group (j = 1..m) is
    ``(e0 + j * (k / m)) / (n0 + j)``.  AURC is the average expected prefix
    risk.  The result is deterministic and invariant to row permutations for
    all-tied, partially-tied and untied scores.
    """
    loss = np.asarray(losses, dtype=float)
    score = np.asarray(scores, dtype=float)
    ok = np.isfinite(loss) & np.isfinite(score)
    loss, score = loss[ok], score[ok]
    n = len(loss)
    if n == 0:
        return float("nan")
    # Primary: score descending.  Secondary: loss ascending makes the loss sum
    # inside a tie group deterministic under any input permutation.
    order = np.lexsort((loss, -score))
    s = score[order]
    ordered_loss = loss[order]
    new_group = np.empty(n, dtype=bool)
    new_group[0] = True
    new_group[1:] = s[1:] != s[:-1]
    group_id = np.cumsum(new_group) - 1
    group_sizes = np.bincount(group_id).astype(float)
    group_loss = np.bincount(group_id, weights=ordered_loss)
    group_starts = np.cumsum(group_sizes) - group_sizes          # n0 for each row's group
    group_loss_before = np.cumsum(group_loss) - group_loss       # e0 for each row's group
    j = np.arange(1, n + 1, dtype=float) - group_starts[group_id]
    n0 = group_starts[group_id]
    m = group_sizes[group_id]
    k = group_loss[group_id]
    expected_prefix_risk = (group_loss_before[group_id] + j * (k / m)) / (n0 + j)
    return float(np.mean(expected_prefix_risk))


def oracle_aurc(losses) -> float:
    loss = np.asarray(losses, dtype=float)
    loss = loss[np.isfinite(loss)]
    if len(loss) == 0:
        return float("nan")
    return aurc(loss, -loss)


def baseline_aurc(losses, scores, baseline: str) -> float:
    loss = np.asarray(losses, dtype=float)
    if baseline == "B0":
        return float(np.mean(loss[np.isfinite(loss)]))
    if baseline == "B4":
        return oracle_aurc(loss)
    return aurc(loss, np.asarray(scores, dtype=float))


def per_sample_eaurc(df: pd.DataFrame) -> pd.DataFrame:
    """Per-sample AURC/E-AURC/deltas on ``in_U_ref_expr`` scored rows."""
    rows = []
    for sample, g in df.groupby("sample_id", sort=True):
        g = g[g["in_U_ref_expr"] & g["q_direct"].notna()].copy()
        if len(g) == 0:
            continue
        loss = g["loss_cat_2x"].to_numpy(dtype=float)
        q = g["q_direct"].to_numpy(dtype=float)
        orc = oracle_aurc(loss)
        aq = aurc(loss, q)
        row = {
            "sample_id": sample, "n_scored": len(g), "aurc_q_direct": aq,
            "aurc_oracle": orc, "eaurc_q_direct": aq - orc,
        }
        for b in BASELINES:
            if b == "B0":
                a_b = baseline_aurc(loss, None, "B0")
            elif b == "B4":
                a_b = orc
            else:
                score = g[b].to_numpy(dtype=float)
                ok = np.isfinite(score)
                if not ok.any():
                    row[f"eaurc_{b}"] = float("nan")
                    row[f"delta_q_vs_{b}"] = float("nan")
                    continue
                a_b = aurc(loss[ok], score[ok])
            row[f"eaurc_{b}"] = a_b - orc
            row[f"delta_q_vs_{b}"] = aq - a_b
        rows.append(row)
    return pd.DataFrame(rows)


def _median_delta_from_frame(df: pd.DataFrame) -> dict:
    table = per_sample_eaurc(df)
    out = {}
    for b in BASELINES:
        col = f"delta_q_vs_{b}"
        vals = table[col].dropna() if col in table.columns else pd.Series(dtype=float)
        out[b] = float(vals.median()) if len(vals) else float("nan")
    return out


# ---------------------------------------------------------------------------
# 100 kb gene blocks and block bootstrap
# ---------------------------------------------------------------------------
def build_gene_blocks(gene_meta: pd.DataFrame, block_bp: int = BLOCK_BP) -> pd.Series:
    """Return gene_id -> connected-component block id (protocol §6.3)."""
    meta = gene_meta.drop_duplicates("gene_id").copy()
    genes = meta["gene_id"].astype(str).tolist()
    parent = {g: g for g in genes}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    # Shared orthogroup / explicit homolog-link grouping (cross-chromosome too).
    for col in ("orthogroup_id", "homolog_link"):
        if col not in meta.columns:
            continue
        values = meta[col].fillna("").astype(str).str.strip()
        # An empty homolog_link is "no link", not a group containing every gene.
        mask = values.ne("") & values.ne("nan")
        for _, grp in meta.loc[mask].groupby(values[mask], sort=False):
            glist = grp["gene_id"].astype(str).tolist()
            for other in glist[1:]:
                union(glist[0], other)
    # Same-chromosome starts within 100 kb (transitive single linkage).
    for chrom, grp in meta.dropna(subset=["start"]).groupby("chrom", sort=True):
        sub = grp.copy()
        sub["_start"] = _numeric(sub["start"])
        sub = sub.sort_values(["_start", "gene_id"])
        previous = None
        previous_start = None
        for gid, start in sub[["gene_id", "_start"]].itertuples(index=False, name=None):
            gid, start = str(gid), float(start)
            if previous is not None and abs(start - previous_start) <= float(block_bp):
                union(previous, gid)
            previous, previous_start = gid, start
    groups = defaultdict(list)
    for g in genes:
        groups[find(g)].append(g)
    # deterministic names ordered by chromosome/start/min gene id
    meta_idx = meta.set_index("gene_id")
    records = []
    for members in groups.values():
        sub = meta_idx.loc[members]
        chrom = str(sub["chrom"].iloc[0]) if len(sub) and "chrom" in sub else ""
        starts = _numeric(sub["start"]).dropna()
        min_start = float(starts.min()) if len(starts) else float("inf")
        records.append((chrom, min_start, min(members), sorted(members)))
    records.sort(key=lambda x: (x[0], x[1], x[2]))
    mapping = {}
    for i, (_, _, _, members) in enumerate(records, 1):
        for member in members:
            mapping[member] = f"BLK_{i:05d}"
    return pd.Series(mapping, name="block_id")


def fixed_gene_bins(gene_meta: pd.DataFrame, width_bp: int = BLOCK_BP) -> pd.Series:
    """Non-overlapping fixed-width physical bins for the chaining sensitivity check."""
    meta = gene_meta.drop_duplicates("gene_id")
    out = {}
    for row in meta.itertuples(index=False):
        gid = str(row.gene_id)
        start = _numeric(pd.Series([getattr(row, "start", np.nan)])).iloc[0]
        chrom = str(getattr(row, "chrom", "") or "")
        if _finite(start):
            out[gid] = f"BIN::{chrom}::{int(math.floor((float(start) - 1.0) / float(width_bp)))}"
        else:
            out[gid] = f"BIN::SINGLE::{gid}"
    return pd.Series(out, name="bin_id")


def block_size_distribution(block_map: pd.Series) -> dict:
    sizes = block_map.value_counts().to_numpy(dtype=int)
    if len(sizes) == 0:
        return {"n_blocks": 0, "n_genes": 0}
    return {
        "n_blocks": int(len(sizes)), "n_genes": int(sizes.sum()),
        "min": int(sizes.min()), "p25": float(np.percentile(sizes, 25)),
        "median": float(np.median(sizes)), "p75": float(np.percentile(sizes, 75)),
        "p95": float(np.percentile(sizes, 95)), "max": int(sizes.max()),
        "n_blocks_gt1": int((sizes > 1).sum()),
        "n_blocks_gt10": int((sizes > 10).sum()),
        "largest_blocks": sorted((int(x) for x in sizes), reverse=True)[:10],
    }


def _bootstrap_counts(rng: np.random.Generator, n_clusters: int,
                      n_replicates: int):
    probs = np.full(n_clusters, 1.0 / n_clusters)
    for _ in range(n_replicates):
        yield rng.multinomial(n_clusters, probs)


def block_bootstrap_g3(scored: pd.DataFrame, cluster_map: pd.Series,
                       B: int = BOOTSTRAP_B, seed: int = BOOTSTRAP_SEED,
                       baselines: tuple = ("B0", "B1", "B2", "B3", "B4")) -> dict:
    """Bootstrap the median across samples of paired ΔE-AURC (protocol G3).

    ``cluster_map`` is gene_id -> block/bin id.  Each replicate samples gene
    blocks with replacement, duplicates all rows of a sampled block (all
    samples together), recomputes each sample's AURC for q_direct and every
    baseline, then takes the median paired Δ across samples inside that
    replicate.
    """
    data = scored.copy()
    data["_cluster"] = data["gene_id"].astype(str).map(cluster_map)
    data = data[data["_cluster"].notna() & data["in_U_ref_expr"]].copy()
    if data.empty:
        return {"point": {}, "ci95": {}, "n_replicates": int(B), "draws": {}}
    clusters = sorted(data["_cluster"].astype(str).unique())
    cluster_index = {c: i for i, c in enumerate(clusters)}
    arrays = {}
    for sample, g in data.groupby("sample_id", sort=True):
        g = g[g["q_direct"].notna()]
        if len(g) == 0:
            continue
        entry = {
            "cluster": g["_cluster"].astype(str).map(cluster_index).to_numpy(dtype=int),
            "loss": g["loss_cat_2x"].to_numpy(dtype=float),
            "q_direct": g["q_direct"].to_numpy(dtype=float),
        }
        for b in ("B1", "B2", "B3", "B4"):
            entry[b] = g[b].to_numpy(dtype=float)
        arrays[str(sample)] = entry
    if not arrays:
        return {"point": {}, "ci95": {}, "n_replicates": int(B), "draws": {}}
    point = _median_delta_from_frame(data)
    rng = np.random.default_rng(int(seed))
    draws = {b: np.empty(int(B), dtype=float) for b in baselines}
    n_clusters = len(clusters)
    for bi, counts in enumerate(_bootstrap_counts(rng, n_clusters, int(B))):
        per_sample = {b: [] for b in baselines}
        for sample, arr in arrays.items():
            weights = counts[arr["cluster"]]
            total_w = int(weights.sum())
            if total_w <= 0:
                continue
            idx = np.repeat(np.arange(len(weights)), weights.astype(int))
            loss = arr["loss"][idx]
            q = arr["q_direct"][idx]
            if len(loss) == 0:
                continue
            aq = aurc(loss, q)
            orc = oracle_aurc(loss)
            for b in baselines:
                if b == "B0":
                    a_b = float(np.mean(loss))
                elif b == "B4":
                    a_b = orc
                else:
                    a_b = aurc(loss, arr[b][idx])
                per_sample[b].append(aq - a_b)
        for b in baselines:
            vals = np.asarray(per_sample[b], dtype=float)
            vals = vals[np.isfinite(vals)]
            draws[b][bi] = float(np.median(vals)) if len(vals) else float("nan")
    ci = {b: _ci95(draws[b]) for b in baselines}
    return {"point": point, "ci95": ci, "n_replicates": int(B), "draws": draws,
            "n_clusters": int(n_clusters), "n_samples": int(len(arrays))}


# ---------------------------------------------------------------------------
# Baselines and gates
# ---------------------------------------------------------------------------
def _resolve_actions(frame: pd.DataFrame, threshold: float) -> dict:
    """Authoritative comparison_action resolution for G2/G4.

    When the scorer's ``comparison_action`` column is present and non-blank it
    is used verbatim (ABSTAIN vs DIRECT; PRESENCE_ONLY is neither and is
    excluded from both risk groups).  Only absent/blank action entries fall
    back to ``q_direct < --abstain-threshold`` and every fallback is counted
    and logged through ``action_source`` / ``abstain_threshold_fallback``.
    """
    n = len(frame)
    q = (_numeric(frame["q_direct"]).to_numpy(dtype=float)
         if "q_direct" in frame.columns else np.full(n, np.nan))
    fallback_abstain = ~(q >= threshold)
    fallback = pd.Series(np.where(fallback_abstain, "ABSTAIN", "DIRECT"),
                         index=frame.index, dtype=object)
    if "comparison_action" in frame.columns:
        raw = _normalise_action_series(frame["comparison_action"])
        present = raw.ne("")
        if present.any():
            action = raw.where(present, fallback)
            n_fallback = int((~present).sum())
            source = ("comparison_action" if n_fallback == 0
                      else "comparison_action_with_partial_threshold_fallback")
        else:
            action = fallback.copy()
            n_fallback = int(n)
            source = "abstain_threshold_fallback"
    else:
        action = fallback.copy()
        n_fallback = int(n)
        source = "abstain_threshold_fallback"
    abstain = action.eq("ABSTAIN")
    direct = action.eq("DIRECT")
    other = ~(abstain | direct)
    return {
        "action": action, "abstain": abstain, "direct": direct, "other": other,
        "action_source": source,
        "abstain_threshold_fallback": bool(source != "comparison_action"),
        "n_threshold_fallback_rows": n_fallback,
        "n_direct": int(direct.sum()), "n_abstain": int(abstain.sum()),
        "n_other_action": int(other.sum()), "threshold": float(threshold),
    }


def _risk_at_threshold(frame: pd.DataFrame, threshold: float) -> dict:
    resolved = _resolve_actions(frame, threshold)
    abstain = resolved["abstain"].to_numpy(dtype=bool)
    direct = resolved["direct"].to_numpy(dtype=bool)
    loss = _numeric(frame["loss_cat_2x"]).to_numpy(dtype=float) if len(frame) else np.array([])
    risk_a = float(np.mean(loss[abstain])) if abstain.any() else float("nan")
    risk_d = float(np.mean(loss[direct])) if direct.any() else float("nan")
    diff = risk_a - risk_d if _finite(risk_a) and _finite(risk_d) else float("nan")
    ratio = (risk_a / risk_d) if _finite(risk_a) and _finite(risk_d) and risk_d > 0 else (
        float("inf") if _finite(risk_a) and risk_d == 0 and risk_a > 0 else float("nan"))
    finite_loss = loss[np.isfinite(loss)]
    all_risk = float(np.mean(finite_loss)) if len(finite_loss) else float("nan")
    return {"risk_abstain": risk_a, "risk_direct": risk_d, "risk_diff": diff,
            "risk_ratio": ratio, "risk_all_100pct": all_risk,
            "n_abstain": int(abstain.sum()), "n_direct": int(direct.sum()),
            "n_other_action": int(resolved["other"].sum()),
            "n_total": int(len(frame)),
            "action_source": resolved["action_source"],
            "abstain_threshold_fallback": resolved["abstain_threshold_fallback"],
            "n_threshold_fallback_rows": resolved["n_threshold_fallback_rows"],
            "threshold": float(threshold)}


def _bootstrap_risk_g2(frame: pd.DataFrame, cluster_map: pd.Series,
                       threshold: float, B: int, seed: int) -> dict:
    """Gene-block bootstrap for pooled risk difference and ratio."""
    data = frame.copy()
    data["_cluster"] = data["gene_id"].astype(str).map(cluster_map)
    data = data[data["_cluster"].notna()].copy()
    if data.empty:
        point = _risk_at_threshold(data, threshold)
        point["ci95_risk_diff"] = [float("nan"), float("nan")]
        point["ci95_risk_ratio"] = [float("nan"), float("nan")]
        point["bootstrap_B"] = int(B)
        return point
    clusters = sorted(data["_cluster"].astype(str).unique())
    idx = {c: i for i, c in enumerate(clusters)}
    ci = data["_cluster"].astype(str).map(idx).to_numpy(dtype=int)
    resolved = _resolve_actions(data, threshold)
    abstain = resolved["abstain"].to_numpy(dtype=bool)
    direct = resolved["direct"].to_numpy(dtype=bool)
    loss = _numeric(data["loss_cat_2x"]).to_numpy(dtype=float)
    nc = len(clusters)
    n_abs = np.bincount(ci, weights=abstain.astype(float), minlength=nc)
    n_dir = np.bincount(ci, weights=direct.astype(float), minlength=nc)
    l_abs = np.bincount(ci, weights=loss * abstain, minlength=nc)
    l_dir = np.bincount(ci, weights=loss * direct, minlength=nc)
    point = _risk_at_threshold(data, threshold)
    rng = np.random.default_rng(int(seed))
    diffs, ratios = [], []
    for counts in _bootstrap_counts(rng, nc, int(B)):
        na = float(np.dot(counts, n_abs))
        nd = float(np.dot(counts, n_dir))
        ra = float(np.dot(counts, l_abs) / na) if na > 0 else float("nan")
        rd = float(np.dot(counts, l_dir) / nd) if nd > 0 else float("nan")
        diffs.append(ra - rd)
        ratios.append((ra / rd) if _finite(rd) and rd > 0 else (
            float("inf") if _finite(ra) and rd == 0 and ra > 0 else float("nan")))
    diffs = np.asarray(diffs, dtype=float)
    ratios = np.asarray(ratios, dtype=float)
    point["ci95_risk_diff"] = _ci95(diffs)
    point["ci95_risk_ratio"] = _ci95(ratios)
    point["bootstrap_B"] = int(B)
    return point


def evaluate_g2(frame: pd.DataFrame, cluster_map: pd.Series,
                threshold: float = ABSTAIN_THRESHOLD, B: int = BOOTSTRAP_B,
                seed: int = BOOTSTRAP_SEED) -> dict:
    scorable = frame[frame["in_U_ref_expr"] & frame["q_direct"].notna()].copy()
    overall = _bootstrap_risk_g2(scorable, cluster_map, threshold, B, seed)
    ratio = overall.get("risk_ratio", float("nan"))
    diff = overall.get("risk_diff", float("nan"))
    ci_d = overall.get("ci95_risk_diff", [float("nan"), float("nan")])
    ci_r = overall.get("ci95_risk_ratio", [float("nan"), float("nan")])
    passed = bool(_finite(ratio) and ratio >= 2.0 and _finite(diff) and diff >= 0.05
                  and ci_d[0] > 0 and ci_r[0] > 1.0)
    overall["pass"] = passed
    overall["status"] = "PASS" if passed else "FAIL"
    strata = {}
    if "mismatch_stratum" in scorable.columns:
        stratum_text = _clean_text(scorable["mismatch_stratum"])
        for stratum in sorted(str(x) for x in stratum_text.unique()
                              if str(x).upper() not in {"", "NONE", "NAN"}):
            sub = scorable[stratum_text.eq(stratum)]
            if sub.empty:
                continue
            sres = _bootstrap_risk_g2(sub, cluster_map, threshold, B, seed)
            sr, sd = sres.get("risk_ratio", float("nan")), sres.get("risk_diff", float("nan"))
            scid = sres.get("ci95_risk_diff", [float("nan"), float("nan")])
            scir = sres.get("ci95_risk_ratio", [float("nan"), float("nan")])
            sres["pass"] = bool(_finite(sr) and sr >= 2.0 and _finite(sd) and sd >= 0.05
                                and scid[0] > 0 and scir[0] > 1.0)
            sres["status"] = "PASS" if sres["pass"] else "FAIL"
            strata[stratum] = sres
    return {"overall": overall, "strata": strata}


def evaluate_g3(scored: pd.DataFrame, genes: pd.DataFrame, cluster_map: pd.Series,
                fixed_bins: pd.Series | None, B: int = BOOTSTRAP_B,
                seed: int = BOOTSTRAP_SEED) -> dict:
    """Unique primary G3 statistic + block-size + non-overlap sensitivity."""
    overall = block_bootstrap_g3(scored, cluster_map, B, seed)
    point = overall["point"]
    ci = overall["ci95"]
    baseline_results = {}
    # G3 requires strictly lower E-AURC than B0, B1, B2 and B3.
    for b in ("B0", "B1", "B2", "B3", "B4"):
        value = point.get(b, float("nan"))
        lo, hi = ci.get(b, [float("nan"), float("nan")])
        if b == "B4":
            baseline_results[b] = {"delta_eaurc_q_vs_baseline": value,
                                   "ci95": [lo, hi], "required_for_g3": False}
        else:
            baseline_results[b] = {
                "delta_eaurc_q_vs_baseline": value, "ci95": [lo, hi],
                "required_for_g3": True,
                "pass": bool(_finite(value) and value < 0 and _finite(hi) and hi < 0),
            }
    strata = {}
    if "mismatch_stratum" in scored.columns:
        stratum_text = _clean_text(scored["mismatch_stratum"])
        for stratum in sorted(str(x) for x in stratum_text.unique()
                              if str(x).upper() not in {"", "NONE", "NAN"}):
            sub = scored[stratum_text.eq(stratum)]
            if sub.empty:
                continue
            sr = block_bootstrap_g3(sub, cluster_map, B, seed)
            sp = sr["point"]
            sci = sr["ci95"]
            sres = {}
            all_pass = True
            for b in ("B0", "B1", "B2", "B3"):
                v, (lo, hi) = sp.get(b, float("nan")), sci.get(b, [float("nan"), float("nan")])
                ok = bool(_finite(v) and v < 0 and _finite(hi) and hi < 0)
                sres[b] = {"delta_eaurc_q_vs_baseline": v, "ci95": [lo, hi], "pass": ok}
                all_pass = all_pass and ok
            sres["pass"] = bool(all_pass)
            sres["status"] = "PASS" if all_pass else "FAIL"
            strata[stratum] = sres
    m1_m4 = [strata[s] for s in ("M1", "M2", "M3", "M4") if s in strata]
    n_fail = sum(1 for x in m1_m4 if not x["pass"])
    all_required_pass = all(baseline_results[b].get("pass", False)
                            for b in ("B0", "B1", "B2", "B3"))
    g3_pass = bool(all_required_pass and len(m1_m4) == 4 and n_fail <= 1)
    sens = None
    if fixed_bins is not None:
        sr = block_bootstrap_g3(scored, fixed_bins, B, seed)
        sens = {"point": sr["point"], "ci95": sr["ci95"],
                "n_bins": sr["n_clusters"]}
    return {
        "primary_statistic": "median_of_per_sample_paired_delta_eaurc",
        "n_bootstrap": int(B), "seed": int(seed),
        "point_delta_eaurc": point, "ci95": ci,
        "baselines": baseline_results,
        "strata": strata, "n_failing_m1_m4_strata": int(n_fail),
        "m1_m4_strata_evaluated": int(len(m1_m4)),
        "block_size_distribution": block_size_distribution(cluster_map),
        "non_overlapping_fixed_100kb_sensitivity": sens,
        "pass": g3_pass,
        "status": "PASS" if g3_pass else "FAIL",
        "note": "G3 needs all four M1–M4 strata evaluable and at most one failing stratum; B0–B3 95% CIs must lie strictly below 0.",
    }


def evaluate_g4(scored: pd.DataFrame, threshold: float = ABSTAIN_THRESHOLD) -> dict:
    frame = scored[scored["in_U_ref_expr"] & scored["q_direct"].notna()].copy()
    resolved = _resolve_actions(frame, threshold)
    direct = resolved["direct"].to_numpy(dtype=bool)
    abstain = resolved["abstain"].to_numpy(dtype=bool)
    loss_cat = _numeric(frame["loss_cat_2x"]).to_numpy(dtype=float) if len(frame) else np.array([])
    loss_abs = _numeric(frame["loss_abs"]).to_numpy(dtype=float) if len(frame) else np.array([])
    risk_direct = float(np.mean(loss_cat[direct])) if direct.any() else float("nan")
    finite_loss = loss_cat[np.isfinite(loss_cat)]
    risk_all = float(np.mean(finite_loss)) if len(finite_loss) else float("nan")
    false_abstain = (float(np.mean(loss_abs[abstain] < 0.585))
                     if abstain.any() else float("nan"))
    rrr = ((risk_all - risk_direct) / risk_all
           if _finite(risk_all) and risk_all > 0 and _finite(risk_direct) else float("nan"))
    true_deg = None
    if "is_true_deg" in frame.columns:
        true_deg = frame["is_true_deg"].map(_truthy).to_numpy(dtype=bool)
    retention = None
    if true_deg is not None and true_deg.any():
        retention = float(direct[true_deg].mean())
    alt = ((retention is not None and _finite(retention) and retention >= 0.75)
           or (_finite(rrr) and rrr >= 0.40))
    passed = bool(_finite(false_abstain) and false_abstain <= 0.50 and alt)
    return {
        "false_abstention_rate": false_abstain,
        "true_deg_retention": retention,
        "relative_risk_reduction": rrr,
        "risk_direct": risk_direct, "risk_all_100pct": risk_all,
        "n_direct": int(direct.sum()), "n_abstain": int(abstain.sum()),
        "n_other_action": int(resolved["other"].sum()),
        "n_true_deg": int(true_deg.sum()) if true_deg is not None else 0,
        "action_source": resolved["action_source"],
        "abstain_threshold_fallback": resolved["abstain_threshold_fallback"],
        "n_threshold_fallback_rows": resolved["n_threshold_fallback_rows"],
        "threshold": float(threshold),
        "pass": passed, "status": "PASS" if passed else "FAIL",
    }


def evaluate_g6(scored: pd.DataFrame) -> dict:
    if "p_hat" not in scored.columns:
        return {"pass": None, "status": "NOT_EVALUABLE",
                "reason": "no p_hat reliability-probability column supplied"}
    frame = scored[scored["in_U_ref_expr"] & scored["p_hat"].notna()].copy()
    if frame.empty:
        return {"pass": None, "status": "NOT_EVALUABLE", "reason": "no finite p_hat rows"}
    y = (frame["loss_abs"] < 1.0).astype(float).to_numpy()
    p = np.clip(frame["p_hat"].to_numpy(dtype=float), 0.0, 1.0)
    brier = float(np.mean((p - y) ** 2))
    base = float(np.mean((y.mean() - y) ** 2))
    bins = np.minimum((p * 10).astype(int), 9)
    ece = 0.0
    for b in range(10):
        mask = bins == b
        if mask.any():
            ece += float(mask.mean()) * abs(float(p[mask].mean()) - float(y[mask].mean()))
    passed = bool(_finite(brier) and brier < base and _finite(ece) and ece <= 0.05)
    return {"brier": brier, "constant_baseline_brier": base,
            "ece_10bin": float(ece), "n": int(len(frame)),
            "pass": passed, "status": "PASS" if passed else "FAIL"}


def evaluate_g1(expected_arms: list[str], observed_arms: list[str],
                zero_look_attested: bool,
                breakpoint_iou: float | None = None,
                pav_recall: float | None = None,
                false_pav_rate: float | None = None) -> dict:
    observed = sorted(set(str(x) for x in observed_arms))
    expected = sorted(set(str(x) for x in expected_arms))
    sub = {
        "zero_look_lock_intact": bool(zero_look_attested),
        "zero_leakage_attested": bool(zero_look_attested),
        "all_expected_arms_present": observed == expected,
        "breakpoint_iou": breakpoint_iou,
        "introgressed_wild_pav_recall": pav_recall,
        "introgressed_region_false_pav_rate": false_pav_rate,
    }
    checks = [sub["zero_look_lock_intact"], sub["zero_leakage_attested"],
              sub["all_expected_arms_present"]]
    if breakpoint_iou is None or pav_recall is None or false_pav_rate is None:
        status = "NOT_EVALUABLE"
        passed = None if all(checks) else False
        if not all(checks):
            status = "FAIL"
    else:
        checks += [breakpoint_iou >= 0.95, pav_recall >= 0.80, false_pav_rate <= 0.01]
        passed = bool(all(checks))
        status = "PASS" if passed else "FAIL"
    return {"subchecks": sub, "pass": passed, "status": status,
            "expected_arms": expected, "observed_arms": observed}


def evaluate_g5_unavailable() -> dict:
    return {"pass": None, "status": "NOT_EVALUABLE",
            "reason": "requires cross-species PRJDB14723 observable universe (U_cross_obs) and rice arm tables; zero-look held-out data are not touched by T25a"}


# ---------------------------------------------------------------------------
# GROUP_ONLY: pre-fixed orthogroup-sum target, kept away from q_direct
# ---------------------------------------------------------------------------
def _group_scope_mask(df: pd.DataFrame) -> pd.Series:
    mask = pd.Series([False] * len(df), index=df.index)
    if "prediction_scope" in df.columns:
        mask = mask | _normalise_scope_series(df["prediction_scope"]).eq("GROUP_ONLY")
    if "comparison_action" in df.columns:
        mask = mask | _normalise_action_series(df["comparison_action"]).eq("GROUP_ONLY")
    return mask


def _normalise_group_value_mode(value) -> str:
    text = str(value if value is not None else "auto").strip().lower().replace("-", "_")
    if text in {"", "auto"}:
        return "auto"
    if text in {"member_sum", "member_count", "member_counts", "counts", "sum"}:
        return "member_sum"
    if text in {"family_total", "preaggregated", "pre_aggregated", "total", "family"}:
        return "family_total"
    raise ValueError(f"unknown group_value_mode {value!r}; use auto, member_sum or family_total")


def _aggregate_group_predictions(chosen: pd.DataFrame,
                                 group_value_mode: str = "auto") -> pd.DataFrame:
    """Aggregate one arm's GROUP_ONLY rows to family totals with explicit semantics.

    * ``member_sum``: rows are member-gene counts (gene_id != orthogroup_id);
      their NumReads are summed per (sample, orthogroup).
    * ``family_total``: rows are pre-aggregated family totals (gene_id ==
      orthogroup_id); identical repeated values are deduplicated, and
      conflicting totals fail fast.
    * ``auto`` picks per group: family_total when every row has
      gene_id == orthogroup_id, otherwise member_sum.  An explicit per-row
      ``group_value_mode`` column overrides auto when present.
    """
    mode = _normalise_group_value_mode(group_value_mode)
    records = []
    for (sid, og), grp in chosen.groupby(["sample_id", "orthogroup_id"], sort=True):
        row_mode = mode
        if "group_value_mode" in grp.columns:
            col_modes = [_normalise_group_value_mode(x)
                         for x in _clean_text(grp["group_value_mode"]) if _normalise_group_value_mode(x) != "auto"]
            distinct = sorted(set(col_modes))
            if len(distinct) > 1:
                raise ValueError(f"conflicting group_value_mode values for {sid}/{og}: {distinct}")
            if distinct and row_mode == "auto":
                row_mode = distinct[0]
            elif distinct and distinct[0] != row_mode:
                raise ValueError(f"group_value_mode argument {row_mode!r} conflicts with column value {distinct[0]!r}")
        if row_mode == "auto":
            gids = (_clean_text(grp["gene_id"]) if "gene_id" in grp.columns
                    else pd.Series([""] * len(grp), index=grp.index))
            row_mode = "member_sum" if gids.ne(str(og)).any() else "family_total"
        vals = _numeric(grp["NumReads"])
        if row_mode == "member_sum":
            value = float(vals.fillna(0.0).sum())
        else:
            finite = vals.dropna()
            if len(finite) == 0:
                value = float("nan")
            else:
                if finite.nunique() > 1:
                    raise ValueError(
                        f"conflicting pre-aggregated family totals for sample {sid!r}, orthogroup {og!r}")
                value = float(finite.iloc[0])
        q_group_value = float("nan")
        if "q_group" in grp.columns:
            qv = _numeric(grp["q_group"]).dropna()
            if len(qv):
                q_group_value = float(qv.mean())
        records.append({"sample_id": sid, "orthogroup_id": og, "NumReads": value,
                        "q_group": q_group_value, "group_value_mode": row_mode,
                        "n_group_rows": int(len(grp))})
    return pd.DataFrame(records, columns=["sample_id", "orthogroup_id", "NumReads",
                                          "q_group", "group_value_mode", "n_group_rows"])


def _evaluate_group_only_arm(truth: pd.DataFrame, chosen: pd.DataFrame,
                             arm_label: str, group_value_mode: str = "auto") -> dict:
    if chosen.empty:
        return {"status": "NOT_EVALUABLE", "pass": None, "arm": arm_label,
                "reason": f"arm {arm_label!r} has no GROUP_ONLY rows"}
    chosen = chosen.copy()
    chosen["sample_id"] = _clean_text(chosen["sample_id"])
    chosen["gene_id"] = _clean_text(chosen["gene_id"])
    if "orthogroup_id" in chosen.columns:
        chosen["orthogroup_id"] = _clean_text(chosen["orthogroup_id"])
    else:
        mapping = truth.drop_duplicates("gene_id").set_index("gene_id")["orthogroup_id"]
        chosen["orthogroup_id"] = chosen["gene_id"].map(mapping).fillna(chosen["gene_id"])
    blank = chosen["orthogroup_id"].eq("")
    chosen.loc[blank, "orthogroup_id"] = chosen.loc[blank, "gene_id"]
    if "NumReads" not in chosen.columns:
        raise ValueError("GROUP_ONLY arms table needs a NumReads column")
    chosen["NumReads"] = _numeric(chosen["NumReads"])
    gpred = _aggregate_group_predictions(chosen, group_value_mode)
    gtruth = truth.groupby(["sample_id", "orthogroup_id"], sort=True).agg(
        E_count=("E_count", "sum"),
        n_genes=("gene_id", "nunique"),
        any_gene_in_U=("E_count", lambda x: bool((_numeric(x) >= PRIMARY_UNIVERSE_MIN).any())),
    ).reset_index()
    gtruth = gtruth[gtruth["any_gene_in_U"]].drop(columns="any_gene_in_U")
    df = gtruth.merge(gpred, on=["sample_id", "orthogroup_id"], how="left")
    df["NumReads"] = _numeric(df["NumReads"]).fillna(0.0)
    if "q_group" not in df.columns:
        df["q_group"] = np.nan
    sum_true = df.groupby("sample_id")["E_count"].transform("sum")
    sum_hat = df.groupby("sample_id")["NumReads"].transform("sum")
    df["cgCPM_true"] = 1e6 * df["E_count"] / sum_true
    with np.errstate(divide="ignore", invalid="ignore"):
        hat = 1e6 * df["NumReads"] / sum_hat
    zero_lib = sum_hat.le(0.0) & df["E_count"].notna()
    df["cgCPM_hat"] = hat.where(~zero_lib, 0.0)
    df["delta"] = np.log2(df["cgCPM_hat"] + 1.0) - np.log2(df["cgCPM_true"] + 1.0)
    df["loss_cat_2x"] = df["delta"].abs().ge(LOSS_THRESHOLD).astype(float)
    df["loss_abs"] = df["delta"].abs()
    if zero_lib.any():
        df.loc[zero_lib, "loss_cat_2x"] = 1.0
        df.loc[zero_lib, "loss_abs"] = df.loc[zero_lib, "delta"].abs().clip(lower=2.0)
    per_sample = []
    for sample, g in df.groupby("sample_id", sort=True):
        loss = g["loss_cat_2x"].to_numpy(dtype=float)
        row = {"sample_id": sample, "n_groups": int(len(g)),
               "pct_gt_2x": float(np.mean(loss)) if len(loss) else float("nan"),
               "median_abs_log2fc": float(g["loss_abs"].median()) if len(g) else float("nan")}
        if "q_group" in g.columns and g["q_group"].notna().any():
            ok = g["q_group"].notna().to_numpy()
            q = g["q_group"].to_numpy(dtype=float)[ok]
            l = loss[ok]
            orc = oracle_aurc(l)
            aq = aurc(l, q)
            row.update({"aurc_q_group": aq, "eaurc_q_group": aq - orc,
                        "n_scored_q_group": int(ok.sum())})
        per_sample.append(row)
    mode_counts = {str(k): int(v) for k, v in gpred["group_value_mode"].value_counts().items()}
    return {
        "status": "EVALUATED", "pass": None, "arm": arm_label,
        "group_value_mode": group_value_mode, "mode_counts": mode_counts,
        "note": "Separate GROUP_ONLY / orthogroup-sum target; never merged into q_direct.",
        "n_groups": int(len(df)),
        "pct_gt_2x": float(df["loss_cat_2x"].mean()) if len(df) else float("nan"),
        "median_abs_log2fc": float(df["loss_abs"].median()) if len(df) else float("nan"),
        "per_sample": per_sample,
    }


def evaluate_group_only(truth: pd.DataFrame, arms: pd.DataFrame,
                        arm_name: str | None = None,
                        threshold: float = ABSTAIN_THRESHOLD,
                        group_value_mode: str = "auto") -> dict:
    """Evaluate GROUP_ONLY orthogroup-sum targets separately, strictly per arm.

    Each arm is aggregated in isolation (never pooled across arms).  ``auto``
    sums member-gene rows (gene_id != orthogroup_id) and deduplicates
    pre-aggregated family-total rows (gene_id == orthogroup_id); explicit
    ``member_sum`` / ``family_total`` or a per-row ``group_value_mode`` column
    overrides auto.  Perfect predictions yield 0.0 error; adding a second arm
    never perturbs an existing arm's metrics.
    """
    truth = _prepare_truth(truth)
    arm = arms.copy()
    if "arm" not in arm.columns:
        raise ValueError("arms table lacks an 'arm' column")
    for col in ("sample_id", "gene_id"):
        if col not in arm.columns:
            raise ValueError(f"arms table lacks required column {col!r}")
    arm["arm"] = _clean_text(arm["arm"])
    arm["sample_id"] = _clean_text(arm["sample_id"])
    arm["gene_id"] = _clean_text(arm["gene_id"])
    if "orthogroup_id" in arm.columns:
        arm["orthogroup_id"] = _clean_text(arm["orthogroup_id"])
    else:
        mapping = truth.drop_duplicates("gene_id").set_index("gene_id")["orthogroup_id"]
        arm["orthogroup_id"] = arm["gene_id"].map(mapping).fillna(arm["gene_id"])
    has_group_col = ("prediction_scope" in arm.columns) or ("comparison_action" in arm.columns)
    scope_group = _group_scope_mask(arm) if has_group_col else pd.Series(False, index=arm.index)
    groups: dict[str, pd.DataFrame] = {}
    if arm_name is not None:
        sel = arm.loc[arm["arm"].eq(str(arm_name))].copy()
        if sel.empty:
            return {"status": "NOT_EVALUABLE", "pass": None, "arm": str(arm_name),
                    "reason": f"arm {arm_name!r} is absent from the group-only arms table"}
        if has_group_col:
            sg = scope_group.loc[sel.index]
            if sg.any():
                sel = sel.loc[sg].copy()
        groups[str(arm_name)] = sel
    else:
        if has_group_col:
            sel = arm.loc[scope_group].copy()
            if sel.empty:
                return {"status": "NOT_EVALUABLE", "pass": None,
                        "reason": "no GROUP_ONLY rows supplied (prediction_scope/comparison_action)"}
        else:
            sel = arm.copy()
        for label, sub in sel.groupby("arm", sort=True):
            groups[str(label)] = sub.copy()
    if not groups:
        return {"status": "NOT_EVALUABLE", "pass": None, "reason": "no GROUP_ONLY arms supplied"}
    results = {label: _evaluate_group_only_arm(truth, sub, label, group_value_mode)
               for label, sub in groups.items()}
    if len(results) == 1:
        return next(iter(results.values()))
    return {"status": "EVALUATED", "pass": None, "arm": None,
            "n_arms": int(len(results)), "arms": sorted(results),
            "per_arm": results,
            "note": "Separate GROUP_ONLY orthogroup-sum targets, evaluated per arm in isolation."}


# ---------------------------------------------------------------------------
# Arm-level descriptive metrics / structural absence views
# ---------------------------------------------------------------------------
def _finite_mask(series) -> pd.Series:
    return pd.Series(np.isfinite(_numeric(series).to_numpy(dtype=float)), index=series.index)


def _scored_mask(frame: pd.DataFrame) -> pd.Series:
    """Primary individual-gene scored rows: U_ref_expr + finite q/B1/B2/B3."""
    if "q_direct" not in frame.columns or "in_U_ref_expr" not in frame.columns:
        return pd.Series([False] * len(frame), index=frame.index)
    mask = frame["in_U_ref_expr"].astype(bool) & _finite_mask(frame["q_direct"])
    for col in ("B1", "B2", "B3"):
        if col not in frame.columns:
            return pd.Series([False] * len(frame), index=frame.index)
        mask = mask & _finite_mask(frame[col])
    return mask


def _arm_denominators(raw: pd.DataFrame) -> dict:
    """Explicit per-arm row accounting (never silently drop rows)."""
    n = len(raw)
    group_only = _group_only_mask(raw)
    expected_ind = ~group_only
    in_u_flag = raw["in_U_ref_expr"].astype(bool) if "in_U_ref_expr" in raw.columns else pd.Series([False] * n, index=raw.index)
    in_u = in_u_flag & expected_ind
    q_ok = _finite_mask(raw["q_direct"]) if "q_direct" in raw.columns else pd.Series([False] * n, index=raw.index)
    b3_ok = _finite_mask(raw["B3"]) if "B3" in raw.columns else pd.Series([False] * n, index=raw.index)
    b1_ok = _finite_mask(raw["B1"]) if "B1" in raw.columns else pd.Series([False] * n, index=raw.index)
    b2_ok = _finite_mask(raw["B2"]) if "B2" in raw.columns else pd.Series([False] * n, index=raw.index)
    scored_mask = in_u & q_ok & b1_ok & b2_ok & b3_ok
    n_scored = int(scored_mask.sum())
    drop_q = int((in_u & ~q_ok).sum())
    rem_q = in_u & q_ok
    drop_infrv = int((rem_q & ~b3_ok).sum())
    rem_infrv = rem_q & b3_ok
    drop_other = int((rem_infrv & ~(b1_ok & b2_ok)).sum())
    drop_non_u = int(((~in_u_flag) & expected_ind).sum())
    n_group = int(group_only.sum())
    accounted = n_scored + drop_q + drop_infrv + drop_other + drop_non_u + n_group
    all_zero = (raw["all_zero_library"].astype(bool) & in_u_flag) if "all_zero_library" in raw.columns else pd.Series([False] * n, index=raw.index)
    return {
        "n_expected_rows": int(n),
        "n_group_only_excluded_rows": n_group,
        "n_in_U_ref_expr_rows": int(in_u.sum()),
        "n_scored_rows": n_scored,
        "n_dropped_missing_q": drop_q,
        "n_dropped_missing_infrv": drop_infrv,
        "n_dropped_missing_other_baseline": drop_other,
        "n_dropped_not_in_U_ref_expr": drop_non_u,
        "n_all_zero_library_rows": int(all_zero.sum()),
        "n_all_zero_library_samples": int(raw.loc[all_zero, "sample_id"].nunique()) if len(raw) else 0,
        "identity_ok": bool(accounted == n),
        "definition": "n_expected_rows = n_group_only_excluded_rows + n_dropped_not_in_U_ref_expr + n_dropped_missing_q + n_dropped_missing_infrv + n_dropped_missing_other_baseline + n_scored_rows",
    }


def summarise_arms(truth: pd.DataFrame, arms: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for arm_name in sorted(arms["arm"].astype(str).unique()):
        try:
            df = prepare_arm_frame(truth, arms, arm_name)
        except Exception as exc:  # noqa: BLE001
            rows.append({"arm": arm_name, "error": str(exc)})
            continue
        u = df["in_U_ref_expr"]
        measured = u & df["availability_status"].eq("MEASURED")
        status_counts = df["availability_status"].value_counts().to_dict()
        row = {"arm": arm_name, "n_U_ref_expr_rows": int(u.sum()),
               "n_measured_U_rows": int(measured.sum()),
               **{f"status_{k}": int(v) for k, v in status_counts.items()},
               "end_to_end_pct_gt_2x": float(df.loc[u, "loss_cat_2x"].mean()) if u.any() else float("nan"),
               "native_measurable_pct_gt_2x": float(df.loc[measured, "loss_cat_2x"].mean()) if measured.any() else float("nan"),
               "end_to_end_median_abs_log2fc": float(df.loc[u, "loss_abs"].median()) if u.any() else float("nan"),
               "native_median_abs_log2fc": float(df.loc[measured, "loss_abs"].median()) if measured.any() else float("nan"),
               "end_to_end_rmse": float(np.sqrt(df.loc[u, "loss_sq"].mean())) if u.any() else float("nan")}
        if u.sum() > 2:
            x = df.loc[u, "log2_cgcpm_true_p1"].to_numpy(dtype=float)
            y = df.loc[u, "log2_cgcpm_hat_p1"].to_numpy(dtype=float)
            ok = np.isfinite(x) & np.isfinite(y)
            row["pearson_r"] = float(np.corrcoef(x[ok], y[ok])[0, 1]) if ok.sum() > 2 else float("nan")
            row["spearman_rho"] = (float(spearmanr(x[ok], y[ok]).statistic)
                                   if ok.sum() > 2 else float("nan"))
        rows.append(row)
    return pd.DataFrame(rows)


def structural_absence_views(arm_metrics: pd.DataFrame) -> pd.DataFrame:
    cols = [c for c in arm_metrics.columns if c == "arm" or c.startswith("status_")
            or c in {"n_U_ref_expr_rows", "n_measured_U_rows",
                     "end_to_end_pct_gt_2x", "native_measurable_pct_gt_2x",
                     "end_to_end_median_abs_log2fc", "native_median_abs_log2fc"}]
    return arm_metrics[cols].copy() if len(arm_metrics) else arm_metrics


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _gate_rows(g1: dict, g2: dict, g3: dict, g4: dict, g5: dict, g6: dict) -> list[dict]:
    rows = []
    def add(gate, check, value, threshold, passed, detail=""):
        rows.append({"gate": gate, "check": check, "value": _json_safe(value),
                     "threshold": threshold, "passed": passed, "detail": detail})
    sub = g1["subchecks"]
    for key, value in sub.items():
        threshold = {"zero_look_lock_intact": "true", "zero_leakage_attested": "true",
                     "all_expected_arms_present": "true",
                     "breakpoint_iou": ">=0.95",
                     "introgressed_wild_pav_recall": ">=0.80",
                     "introgressed_region_false_pav_rate": "<=0.01"}[key]
        rows.append({"gate": "G1", "check": key, "value": _json_safe(value),
                     "threshold": threshold, "passed": bool(value) if isinstance(value, bool)
                     else (None if value is None else _json_safe(value)), "detail": ""})
    add("G1", "overall", g1.get("pass"), "all required subchecks", g1.get("pass"), g1.get("status"))
    ov = g2["overall"]
    add("G2", "risk_abstain_over_direct", ov.get("risk_ratio"), ">=2.0",
        _finite(ov.get("risk_ratio")) and ov["risk_ratio"] >= 2.0)
    add("G2", "risk_abstain_minus_direct", ov.get("risk_diff"), ">=0.05",
        _finite(ov.get("risk_diff")) and ov["risk_diff"] >= 0.05)
    add("G2", "risk_diff_ci95_low", ov.get("ci95_risk_diff", [None, None])[0], ">0",
        _finite(ov.get("ci95_risk_diff", [float("nan")])[0]) and ov["ci95_risk_diff"][0] > 0)
    add("G2", "overall", ov.get("pass"), "ratio>=2 & diff>=0.05 & CI excludes 0", ov.get("pass"), ov.get("status"))
    for stratum, sres in g2.get("strata", {}).items():
        add("G2", f"stratum_{stratum}_risk_ratio", sres.get("risk_ratio"), ">=2.0",
            _finite(sres.get("risk_ratio")) and sres["risk_ratio"] >= 2.0)
        add("G2", f"stratum_{stratum}_pass", sres.get("pass"), "same G2 rule in stratum",
            sres.get("pass"), sres.get("status"))
    for b, val in g3.get("point_delta_eaurc", {}).items():
        lower = g3.get("ci95", {}).get(b, [None, None])
        add("G3", f"point_delta_vs_{b}", val, "<0", _finite(val) and val < 0)
        add("G3", f"upper95_vs_{b}", lower[1], "<0",
            _finite(lower[1]) and lower[1] < 0)
    add("G3", "n_failing_M1_M4_strata", g3.get("n_failing_m1_m4_strata"), "<=1",
        g3.get("n_failing_m1_m4_strata", 99) <= 1)
    add("G3", "overall", g3.get("pass"), "B0-B3 all CI<0 & <=1 failed M1-M4 stratum",
        g3.get("pass"), g3.get("status"))
    for stratum, sres in g3.get("strata", {}).items():
        add("G3", f"stratum_{stratum}_pass", sres.get("pass"),
            "B0-B3 all 95% CI<0", sres.get("pass"), sres.get("status"))
    add("G4", "false_abstention_rate", g4.get("false_abstention_rate"), "<=0.50",
        _finite(g4.get("false_abstention_rate")) and g4["false_abstention_rate"] <= 0.50)
    add("G4", "true_deg_retention", g4.get("true_deg_retention"), ">=0.75 or RRR>=0.40",
        g4.get("true_deg_retention"), "")
    add("G4", "relative_risk_reduction", g4.get("relative_risk_reduction"), ">=0.40",
        _finite(g4.get("relative_risk_reduction")) and g4["relative_risk_reduction"] >= 0.40)
    add("G4", "overall", g4.get("pass"), "false_abst<=.5 & (DEG-retention>=.75 or RRR>=.40)",
        g4.get("pass"), g4.get("status"))
    add("G5", "overall", g5.get("pass"), "cross-species protocol thresholds", g5.get("pass"), g5.get("status"))
    add("G6", "brier", g6.get("brier"), "<constant baseline Brier",
        g6.get("pass") if g6.get("status") != "NOT_EVALUABLE" else None)
    add("G6", "ece_10bin", g6.get("ece_10bin"), "<=0.05",
        _finite(g6.get("ece_10bin")) and g6["ece_10bin"] <= 0.05)
    add("G6", "overall", g6.get("pass"), "Brier improves & ECE<=0.05", g6.get("pass"), g6.get("status"))
    return rows


def evaluate(truth: pd.DataFrame, arms: pd.DataFrame, target_arm: str = "Two-Pass-b",
             q_direct: pd.DataFrame | None = None,
             m5_off_arms: pd.DataFrame | None = None,
             group_only_arms: pd.DataFrame | None = None,
             group_only_arm: str | None = None,
             expected_arms: list[str] | None = None,
             B: int = BOOTSTRAP_B, seed: int = BOOTSTRAP_SEED,
             threshold: float = ABSTAIN_THRESHOLD,
             zero_look_attested: bool = False,
             breakpoint_iou: float | None = None,
             pav_recall: float | None = None,
             false_pav_rate: float | None = None,
             group_value_mode: str = "auto") -> dict:
    truth = _prepare_truth(truth)
    genes = truth[["gene_id", "orthogroup_id", "chrom", "start", "homolog_link"]].drop_duplicates("gene_id")
    blocks = build_gene_blocks(genes, BLOCK_BP)
    bins = fixed_gene_bins(genes, BLOCK_BP)
    raw_on = _resolve_arm_frame(truth, arms, target_arm, q_direct)
    target = _individual_frame(raw_on, target_arm)
    acc_on = _arm_denominators(raw_on)
    # Primary scored frame requires q_direct and all four comparator scores
    # (B1/B2/B3) to be finite; otherwise that baseline is explicitly missing.
    scored = target.loc[_scored_mask(target)].copy()
    g2 = evaluate_g2(target, blocks, threshold, B, seed)
    g3 = evaluate_g3(scored, genes, blocks, bins, B, seed)
    g4 = evaluate_g4(scored, threshold)
    g6 = evaluate_g6(scored)
    expected = list(expected_arms) if expected_arms is not None else list(LOCKED_ARMS)
    g1 = evaluate_g1(expected, arms["arm"].astype(str).unique().tolist(),
                     zero_look_attested, breakpoint_iou, pav_recall, false_pav_rate)
    g5 = evaluate_g5_unavailable()
    per_sample = per_sample_eaurc(scored)
    # Pooled delta (secondary descriptive only).
    point_pool = _median_delta_from_frame(scored)
    pooled = {}
    if len(scored):
        loss = scored["loss_cat_2x"].to_numpy(dtype=float)
        q = scored["q_direct"].to_numpy(dtype=float)
        aq = aurc(loss, q)
        oracle = oracle_aurc(loss)
        for b in BASELINES:
            if b == "B0":
                ab = baseline_aurc(loss, None, "B0")
            elif b == "B4":
                ab = oracle
            else:
                ab = aurc(loss, scored[b].to_numpy(dtype=float))
            pooled[b] = aq - ab
    m5_off = None
    acc_off = None
    if m5_off_arms is not None:
        # M5-OFF is a paired separate arm table: its own q_direct/action/scope
        # columns are authoritative and external ON-run --q-direct scores are
        # NEVER injected into or allowed to overwrite M5-OFF.
        raw_off = _resolve_arm_frame(truth, m5_off_arms, target_arm, None)
        off = _individual_frame(raw_off, target_arm)
        acc_off = _arm_denominators(raw_off)
        off_scored = off.loc[_scored_mask(off)].copy()
        m5_off = {"g3": evaluate_g3(off_scored, genes, blocks, bins, B, seed),
                  "g2": evaluate_g2(off, blocks, threshold, B, seed),
                  "g4": evaluate_g4(off_scored, threshold),
                  "denominators": acc_off,
                  "n_scored_individual_gene_rows": int(len(off_scored)),
                  "score_source": "m5_off_arms_own_columns",
                  "external_q_direct_applied": False}
    go_source = group_only_arms if group_only_arms is not None else arms
    go_arm = group_only_arm
    if go_arm is None and "arm" in go_source.columns:
        has_scope_cols = ("prediction_scope" in go_source.columns) or (
            "comparison_action" in go_source.columns)
        if has_scope_cols:
            cand_mask = _group_scope_mask(go_source)
            cand_arms = sorted(set(_clean_text(go_source.loc[cand_mask, "arm"])))
            if target_arm in cand_arms:
                go_arm = target_arm
            elif cand_arms:
                go_arm = cand_arms[0]
    group_only = evaluate_group_only(
        truth, go_source, arm_name=go_arm, threshold=threshold,
        group_value_mode=group_value_mode)
    arm_metrics = summarise_arms(truth, arms)
    arm_denominators = {str(target_arm): acc_on}
    for arm_name in sorted(set(_clean_text(arms["arm"]))):
        if arm_name == str(target_arm):
            continue
        try:
            # Other arms are audited only on their own columns; external
            # --q-direct is scoped exclusively to the primary target arm.
            other_raw = _resolve_arm_frame(truth, arms, arm_name, None)
            arm_denominators[arm_name] = _arm_denominators(other_raw)
        except Exception as exc:  # noqa: BLE001
            arm_denominators[arm_name] = {"error": str(exc)}
    if m5_off_arms is not None and acc_off is not None:
        arm_denominators[f"{target_arm}::M5-OFF"] = acc_off
    gates = {"G1": g1, "G2": g2, "G3": g3, "G4": g4, "G5": g5, "G6": g6}
    result = {
        "protocol": "BENCHMARK_PROTOCOL v1.3-final §6–§8",
        "target_arm": target_arm, "expected_arms": expected,
        "observed_arms": sorted(set(arms["arm"].astype(str))),
        "n_truth_rows": int(len(truth)),
        "n_target_rows": int(len(target)), "n_scored_individual_gene_rows": int(len(scored)),
        "n_scored_samples": int(scored["sample_id"].nunique()) if len(scored) else 0,
        "primary_universe": "U_ref_expr(s): E_count >= 10",
        "primary_scale": "log2(cgCPM + 1) with exact cgCPM_true and cgCPM_hat over U_ref_expr",
        "q_direct_contract": "individual-gene error; OG sums are never substituted for individual-gene q_direct",
        "group_only": "Not merged into q_direct; GROUP_ONLY predictions are evaluated separately when supplied.",
        "group_only_arm_evaluated": go_arm,
        "action_contract": {
            "g2_action_source": g2["overall"].get("action_source"),
            "g2_abstain_threshold_fallback": g2["overall"].get("abstain_threshold_fallback"),
            "g4_action_source": g4.get("action_source"),
            "g4_abstain_threshold_fallback": g4.get("abstain_threshold_fallback"),
            "group_only_excluded_from_individual_gates": True,
            "external_q_direct_applied_to_target_arm_only": q_direct is not None,
            "m5_off_external_q_direct_applied": False,
        },
        "denominators": {"primary": acc_on, "m5_off": acc_off,
                         "arms": arm_denominators},
        "gates": gates,
        "g3_secondary_pooled": {"pooled_delta_eaurc": pooled,
                                "median_of_per_sample_delta_eaurc": point_pool,
                                "note": "descriptive secondary only; unique primary G3 is the block-bootstrap median of per-sample paired ΔE-AURC"},
        "per_sample": per_sample.to_dict("records"),
        "block_sizes": g3["block_size_distribution"],
        "m5_off": m5_off,
        "m5_on_off": {"on": {"g3": g3, "g2": g2, "g4": g4}, "off": m5_off},
        "group_only": group_only,
        "arm_metrics": arm_metrics.to_dict("records"),
    }
    return result


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True, type=Path)
    ap.add_argument("--arms", required=True, type=Path)
    ap.add_argument("--q-direct", type=Path, default=None)
    ap.add_argument("--m5-off-arms", type=Path, default=None)
    ap.add_argument("--group-only-arms", type=Path, default=None)
    ap.add_argument("--group-only-arm", default=None)
    ap.add_argument("--group-value-mode", default="auto",
                    choices=["auto", "member_sum", "family_total"],
                    help="GROUP_ONLY NumReads semantics: auto/member_sum/family_total")
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--target-arm", default="Two-Pass-b")
    ap.add_argument("--expected-arms", default=None,
                    help="comma-separated expected locked roster (default protocol 7 arms)")
    ap.add_argument("--bootstrap-B", type=int, default=BOOTSTRAP_B)
    ap.add_argument("--seed", type=int, default=BOOTSTRAP_SEED)
    ap.add_argument("--abstain-threshold", type=float, default=ABSTAIN_THRESHOLD)
    ap.add_argument("--zero-look-attested", action="store_true")
    ap.add_argument("--breakpoint-iou", type=float, default=None)
    ap.add_argument("--pav-recall", type=float, default=None)
    ap.add_argument("--false-pav-rate", type=float, default=None)
    args = ap.parse_args(argv)
    truth = _read_table(args.truth)
    arms = _read_table(args.arms)
    required = {"arm", "sample_id", "gene_id", "NumReads", "TPM"}
    missing = required - set(arms.columns)
    if missing:
        print(f"ERROR: arms table lacks columns {sorted(missing)}")
        return 2
    q = _read_table(args.q_direct) if args.q_direct else None
    m5_off = _read_table(args.m5_off_arms) if args.m5_off_arms else None
    group_only = _read_table(args.group_only_arms) if args.group_only_arms else None
    expected = ([x.strip() for x in args.expected_arms.split(",") if x.strip()]
                if args.expected_arms else None)
    if args.bootstrap_B < 1:
        print("ERROR: --bootstrap-B must be positive")
        return 2
    try:
        result = evaluate(truth, arms, target_arm=args.target_arm, q_direct=q,
                          m5_off_arms=m5_off, expected_arms=expected,
                          group_only_arms=group_only, group_only_arm=args.group_only_arm,
                          B=args.bootstrap_B, seed=args.seed,
                          threshold=args.abstain_threshold,
                          zero_look_attested=args.zero_look_attested,
                          breakpoint_iou=args.breakpoint_iou, pav_recall=args.pav_recall,
                          false_pav_rate=args.false_pav_rate,
                          group_value_mode=args.group_value_mode)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    gates = result.pop("gates")
    metadata_keys = ("protocol", "target_arm", "expected_arms", "observed_arms",
                     "n_truth_rows", "n_target_rows", "n_scored_individual_gene_rows",
                     "n_scored_samples", "primary_universe", "primary_scale",
                     "q_direct_contract", "g3_secondary_pooled", "block_sizes",
                     "denominators", "action_contract", "group_only_arm_evaluated")
    # Machine-readable gate + tidy summary outputs required by T25a.
    (out / "benchmark_gates.json").write_text(
        json.dumps(_json_safe({"gates": gates, "m5_off": result.get("m5_off"),
                               "m5_on_off": result.get("m5_on_off"),
                               "group_only": result.get("group_only"),
                               "denominators": result.get("denominators"),
                               "action_contract": result.get("action_contract"),
                               "metadata": {k: result[k] for k in metadata_keys
                                            if k in result}}),
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    summary = pd.DataFrame(_gate_rows(gates["G1"], gates["G2"], gates["G3"],
                                      gates["G4"], gates["G5"], gates["G6"]))
    if result.get("m5_off"):
        offg3 = result["m5_off"]["g3"]
        for b, val in offg3.get("point_delta_eaurc", {}).items():
            summary.loc[len(summary)] = {
                "gate": "G3", "check": f"M5_OFF_point_delta_vs_{b}",
                "value": _json_safe(val), "threshold": "<0",
                "passed": bool(_finite(val) and val < 0),
                "detail": f"M5-OFF status={offg3.get('status')}"}
        summary.loc[len(summary)] = {
            "gate": "G3", "check": "M5_ON_vs_OFF_reported",
            "value": "reported", "threshold": "must be explicitly reported",
            "passed": True,
            "detail": f"M5-ON status={gates['G3'].get('status')}; M5-OFF status={offg3.get('status')}"}
    summary.to_csv(out / "summary_table.tsv", sep="\t", index=False, lineterminator="\n")
    if "per_sample" in result:
        pd.DataFrame(result["per_sample"]).to_csv(out / "per_sample_eaurc.tsv", sep="\t",
                                                   index=False, lineterminator="\n")
    if "block_sizes" in result:
        (out / "block_sizes.json").write_text(
            json.dumps(_json_safe(result["block_sizes"]), indent=2) + "\n", encoding="utf-8")
    if gates["G3"].get("point_delta_eaurc"):
        pd.DataFrame([gates["G3"]["point_delta_eaurc"]]).to_csv(
            out / "g3_point_delta_eaurc.tsv", sep="\t", index=False, lineterminator="\n")
    arm_df = pd.DataFrame(result["arm_metrics"])
    arm_df.to_csv(out / "arm_metrics.tsv", sep="\t", index=False, lineterminator="\n")
    structural_absence_views(arm_df).to_csv(
        out / "structural_absence_views.tsv", sep="\t", index=False, lineterminator="\n")
    (out / "evaluator_metadata.json").write_text(
        json.dumps(_json_safe({k: result[k] for k in
                               ("protocol", "target_arm", "expected_arms", "observed_arms",
                                "n_truth_rows", "n_target_rows", "n_scored_individual_gene_rows",
                                "n_scored_samples", "primary_universe", "primary_scale",
                                "q_direct_contract", "g3_secondary_pooled", "denominators",
                                "action_contract", "group_only_arm_evaluated")
                               if k in result}),
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "group_only_metrics.json").write_text(
        json.dumps(_json_safe(result.get("group_only")), ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    print(json.dumps({
        "out_dir": str(out), "target_arm": result["target_arm"],
        "n_scored_individual_gene_rows": result["n_scored_individual_gene_rows"],
        "G1": gates["G1"].get("status"), "G2": gates["G2"]["overall"].get("status"),
        "G3": gates["G3"].get("status"), "G4": gates["G4"].get("status"),
        "G5": gates["G5"].get("status"), "G6": gates["G6"].get("status"),
    }, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
