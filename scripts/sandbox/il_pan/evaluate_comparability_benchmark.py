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
    ``multi_map_frac``, ``q_direct``, ``p_hat`` and ``availability_status``.
    Missing gene rows are zero-imputed for end-to-end views, with structural /
    unmeasurable status recorded explicitly in the output.  A separate
    ``--q-direct`` TSV (sample_id, gene_id, q_direct) is also accepted.
``--m5-off-arms`` TSV (optional)
    Same schema as ``--arms`` for the paired M5-OFF run.  Its primary G3
    statistic is reported alongside M5-ON; it is never used to replace ON.

Important boundaries implemented here
-------------------------------------
* ``q_direct`` is scored on individual-gene error.  We never sum counts over an
  orthogroup before computing it.  OG sums are only used to align coordinate
  spaces and define gene blocks; ``GROUP_ONLY`` is reported separately.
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
        sep = "\t" if p.suffix.lower() in {".tsv", ".tsv.gz"} else ","
    return pd.read_csv(p, sep=sep)


def _truthy(value) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    return str(value).strip().lower() in {"1", "true", "yes", "y", "t"}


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
    df["sample_id"] = df["sample_id"].astype(str)
    df["gene_id"] = df["gene_id"].astype(str)
    if "orthogroup_id" not in df.columns:
        df["orthogroup_id"] = df["gene_id"]
    df["orthogroup_id"] = df["orthogroup_id"].astype(str)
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


def prepare_arm_frame(truth: pd.DataFrame, arms: pd.DataFrame, target_arm: str,
                      q_direct: pd.DataFrame | None = None) -> pd.DataFrame:
    """Merge truth with one arm and compute exact cgCPM, deltas and losses."""
    truth = _prepare_truth(truth)
    arm = arms.loc[arms["arm"].astype(str) == str(target_arm)].copy()
    if arm.empty:
        raise ValueError(f"arm {target_arm!r} is absent from the arms table")
    arm["sample_id"] = arm["sample_id"].astype(str)
    arm["gene_id"] = arm["gene_id"].astype(str)
    if arm.duplicated(["sample_id", "gene_id"]).any():
        raise ValueError(f"arm {target_arm!r} has duplicated (sample_id, gene_id) rows")
    # GROUP_ONLY is a separate pre-fixed orthogroup-sum target and must never
    # leak into q_direct individual-gene scoring.
    if "prediction_scope" in arm.columns:
        scope = arm["prediction_scope"].fillna("DIRECT").astype(str).str.upper()
        arm = arm[scope.ne("GROUP_ONLY")].copy()
        if arm.empty:
            raise ValueError(f"arm {target_arm!r} has only GROUP_ONLY rows; use evaluate_group_only")
    if q_direct is not None:
        q = q_direct.copy()
        q["sample_id"] = q["sample_id"].astype(str)
        q["gene_id"] = q["gene_id"].astype(str)
        if "q_direct" not in q.columns:
            raise ValueError("--q-direct table lacks q_direct column")
        q = q[["sample_id", "gene_id", "q_direct"]].drop_duplicates(
            ["sample_id", "gene_id"], keep="last")
        drop = [c for c in ("q_direct", "q_direct_x", "q_direct_y") if c in arm.columns]
        arm = arm.drop(columns=drop).merge(q, on=["sample_id", "gene_id"], how="left")
    keep = [c for c in ("sample_id", "gene_id", "NumReads", "TPM", "InfRV_mean",
                        "InfRV_var", "InfRV", "multi_map_frac", "q_direct", "q_group",
                        "p_hat", "prediction_scope",
                        "availability_status") if c in arm.columns]
    arm = arm[keep].copy()
    merged = truth.merge(arm, on=["sample_id", "gene_id"], how="left", validate="many_to_one")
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
    status = merged["availability_status"].fillna("").astype(str)
    missing = status.eq("")
    arm_name = str(target_arm).lower()
    is_pav = merged["homology_class"].astype(str).str.upper().str.startswith("PAV")
    pav_parent = merged["pav_parent"].astype(str).str.upper()
    inferred_missing = np.where(
        ("single-parent a" in arm_name) & is_pav & pav_parent.eq("B"),
        "STRUCTURAL_ABSENCE",
        np.where(("single-parent b" in arm_name) & is_pav & pav_parent.eq("A"),
                 "STRUCTURAL_ABSENCE", "UNMEASURABLE"))
    present_status = np.where(merged["is_true_zero"], "TRUE_ZERO", "MEASURED")
    derived = np.where(merged["observed_in_arm"].to_numpy(), present_status, inferred_missing)
    merged["availability_status"] = np.where(missing.to_numpy(), derived, status.to_numpy())
    merged["in_U_ref_expr"] = merged["E_count"] >= PRIMARY_UNIVERSE_MIN
    # Exact common-gene CPM formulas (denominator is the same U_ref_expr for
    # truth and prediction).
    per_sample_true = merged.loc[merged["in_U_ref_expr"]].groupby("sample_id")["E_count"].sum()
    per_sample_hat = merged.loc[merged["in_U_ref_expr"]].groupby("sample_id")["NumReads"].sum()
    merged["cgCPM_true"] = (1e6 * merged["E_count"]
                             / merged["sample_id"].map(per_sample_true))
    merged["cgCPM_hat"] = (1e6 * merged["NumReads"]
                            / merged["sample_id"].map(per_sample_hat))
    merged["log2_cgcpm_true_p1"] = np.log2(merged["cgCPM_true"] + 1.0)
    merged["log2_cgcpm_hat_p1"] = np.log2(merged["cgCPM_hat"] + 1.0)
    merged["delta"] = merged["log2_cgcpm_hat_p1"] - merged["log2_cgcpm_true_p1"]
    merged["loss_cat_2x"] = merged["delta"].abs().ge(LOSS_THRESHOLD).astype(float)
    merged["loss_cat_4x"] = merged["delta"].abs().ge(2.0).astype(float)
    merged["loss_cat_1_5x"] = merged["delta"].abs().ge(0.585).astype(float)
    merged["loss_abs"] = merged["delta"].abs().astype(float)
    merged["loss_sq"] = merged["loss_abs"] ** 2
    merged["log2_numreads_hat_p1"] = np.log2(merged["NumReads"] + 1.0)
    merged["log2_tpm_hat_p1"] = np.log2(merged["TPM"] + 1.0)
    merged["log2_full_cpm_hat_p1"] = (
        np.log2(1e6 * merged["NumReads"]
                / merged.groupby("sample_id")["NumReads"].transform("sum") + 1.0))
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
    for col in ("q_direct", "p_hat"):
        if col in merged.columns:
            merged[col] = _numeric(merged[col])
    return merged


# ---------------------------------------------------------------------------
# Risk–coverage / E-AURC
# ---------------------------------------------------------------------------
def aurc(losses, scores) -> float:
    """Area under the risk–coverage curve (lower is better).

    Rows are ordered from highest reliability score to lowest; the curve value
    at coverage k/n is the mean loss of the top-k rows.  This is the standard
    prefix-risk average convention used consistently for every arm/baseline.
    """
    loss = np.asarray(losses, dtype=float)
    score = np.asarray(scores, dtype=float)
    ok = np.isfinite(loss) & np.isfinite(score)
    loss, score = loss[ok], score[ok]
    if len(loss) == 0:
        return float("nan")
    order = np.argsort(-score, kind="stable")
    ordered_loss = loss[order]
    risk = np.cumsum(ordered_loss) / np.arange(1, len(loss) + 1)
    return float(np.mean(risk))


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
def _risk_at_threshold(frame: pd.DataFrame, threshold: float) -> dict:
    abstain = frame["q_direct"].lt(threshold)
    direct = ~abstain
    a = frame.loc[abstain, "loss_cat_2x"]
    d = frame.loc[direct, "loss_cat_2x"]
    risk_a = float(a.mean()) if len(a) else float("nan")
    risk_d = float(d.mean()) if len(d) else float("nan")
    diff = risk_a - risk_d if _finite(risk_a) and _finite(risk_d) else float("nan")
    ratio = (risk_a / risk_d) if _finite(risk_a) and _finite(risk_d) and risk_d > 0 else (
        float("inf") if _finite(risk_a) and risk_d == 0 and risk_a > 0 else float("nan"))
    all_risk = float(frame["loss_cat_2x"].mean()) if len(frame) else float("nan")
    return {"risk_abstain": risk_a, "risk_direct": risk_d, "risk_diff": diff,
            "risk_ratio": ratio, "risk_all_100pct": all_risk,
            "n_abstain": int(len(a)), "n_direct": int(len(d)),
            "n_total": int(len(frame))}


def _bootstrap_risk_g2(frame: pd.DataFrame, cluster_map: pd.Series,
                       threshold: float, B: int, seed: int) -> dict:
    """Gene-block bootstrap for pooled risk difference and ratio."""
    data = frame.copy()
    data["_cluster"] = data["gene_id"].astype(str).map(cluster_map)
    data = data[data["_cluster"].notna()]
    clusters = sorted(data["_cluster"].astype(str).unique())
    idx = {c: i for i, c in enumerate(clusters)}
    ci = data["_cluster"].astype(str).map(idx).to_numpy(dtype=int)
    abstain = data["q_direct"].lt(threshold).to_numpy(dtype=bool)
    loss = data["loss_cat_2x"].to_numpy(dtype=float)
    nc = len(clusters)
    n_abs = np.bincount(ci, weights=abstain.astype(float), minlength=nc)
    n_dir = np.bincount(ci, weights=(~abstain).astype(float), minlength=nc)
    l_abs = np.bincount(ci, weights=loss * abstain, minlength=nc)
    l_dir = np.bincount(ci, weights=loss * (~abstain), minlength=nc)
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
        for stratum in sorted(str(x) for x in scorable["mismatch_stratum"].dropna().unique()
                              if str(x).upper() not in {"", "NONE", "NAN"}):
            sub = scorable[scorable["mismatch_stratum"].astype(str) == stratum]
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
        for stratum in sorted(str(x) for x in scored["mismatch_stratum"].dropna().unique()
                              if str(x).upper() not in {"", "NONE", "NAN"}):
            sub = scored[scored["mismatch_stratum"].astype(str) == stratum]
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
    direct = frame["q_direct"].ge(threshold)
    abstain = ~direct
    risk_direct = float(frame.loc[direct, "loss_cat_2x"].mean()) if direct.any() else float("nan")
    risk_all = float(frame["loss_cat_2x"].mean()) if len(frame) else float("nan")
    false_abstain = (float(frame.loc[abstain, "loss_abs"].lt(0.585).mean())
                     if abstain.any() else float("nan"))
    rrr = ((risk_all - risk_direct) / risk_all
           if _finite(risk_all) and risk_all > 0 and _finite(risk_direct) else float("nan"))
    true_deg = frame["is_true_deg"].astype(bool) if "is_true_deg" in frame.columns else None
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
def evaluate_group_only(truth: pd.DataFrame, arms: pd.DataFrame,
                        arm_name: str | None = None,
                        threshold: float = ABSTAIN_THRESHOLD) -> dict:
    """Evaluate a group-sum target separately from individual-gene q_direct.

    Rows marked ``prediction_scope == GROUP_ONLY`` (or, when that column is
    absent, an explicitly named group-only arm such as Terminus) are summed to
    ``orthogroup_id`` per sample.  A q_group column, if supplied, is scored
    only on this orthogroup-sum error; it is never included in q_direct.
    """
    truth = _prepare_truth(truth)
    arm = arms.copy()
    scope_col = "prediction_scope" if "prediction_scope" in arm.columns else None
    if arm_name is not None:
        chosen = arm[arm["arm"].astype(str) == str(arm_name)].copy()
        if scope_col is not None and chosen["prediction_scope"].astype(str).str.upper().eq("GROUP_ONLY").any():
            chosen = chosen[chosen["prediction_scope"].astype(str).str.upper().eq("GROUP_ONLY")]
    elif scope_col is not None:
        chosen = arm[arm["prediction_scope"].fillna("").astype(str).str.upper().eq("GROUP_ONLY")].copy()
        if chosen.empty:
            return {"status": "NOT_EVALUABLE", "pass": None,
                    "reason": "no prediction_scope=GROUP_ONLY rows supplied"}
    else:
        return {"status": "NOT_EVALUABLE", "pass": None,
                "reason": "no prediction_scope=GROUP_ONLY rows or --group-only-arm supplied"}
    if chosen.empty:
        return {"status": "NOT_EVALUABLE", "pass": None,
                "reason": f"arm {arm_name!r} has no GROUP_ONLY rows"}
    chosen["sample_id"] = chosen["sample_id"].astype(str)
    chosen["orthogroup_id"] = chosen["orthogroup_id"].astype(str)
    # Collapse repeated per-gene copies of one orthogroup prediction.  A real
    # group-level arm has one value per sample/orthogroup; mean is harmless for
    # identical repeated copies and avoids double-counting.
    agg_kwargs = {"NumReads": ("NumReads", lambda x: float(_numeric(x).mean()))}
    if "q_group" in chosen.columns:
        agg_kwargs["q_group"] = ("q_group", lambda x: float(_numeric(x).mean()))
    gpred = chosen.groupby(["sample_id", "orthogroup_id"], sort=False).agg(**agg_kwargs).reset_index()
    if "q_group" not in gpred.columns:
        gpred["q_group"] = np.nan
    gtruth = truth.groupby(["sample_id", "orthogroup_id"], sort=False).agg(
        E_count=("E_count", "sum"),
        n_genes=("gene_id", "nunique"),
        any_gene_in_U=("E_count", lambda x: bool((_numeric(x) >= PRIMARY_UNIVERSE_MIN).any())),
    ).reset_index()
    gtruth = gtruth[gtruth["any_gene_in_U"]].drop(columns="any_gene_in_U")
    df = gtruth.merge(gpred, on=["sample_id", "orthogroup_id"], how="left")
    df["NumReads"] = _numeric(df["NumReads"]).fillna(0.0)
    sum_true = df.groupby("sample_id")["E_count"].sum()
    sum_hat = df.groupby("sample_id")["NumReads"].sum()
    df["cgCPM_true"] = 1e6 * df["E_count"] / df["sample_id"].map(sum_true)
    df["cgCPM_hat"] = 1e6 * df["NumReads"] / df["sample_id"].map(sum_hat)
    df["delta"] = np.log2(df["cgCPM_hat"] + 1.0) - np.log2(df["cgCPM_true"] + 1.0)
    df["loss_cat_2x"] = df["delta"].abs().ge(LOSS_THRESHOLD).astype(float)
    df["loss_abs"] = df["delta"].abs()
    per_sample = []
    for sample, g in df.groupby("sample_id", sort=True):
        loss = g["loss_cat_2x"].to_numpy(dtype=float)
        row = {"sample_id": sample, "n_groups": int(len(g)),
               "pct_gt_2x": float(loss.mean()),
               "median_abs_log2fc": float(g["loss_abs"].median())}
        if "q_group" in g.columns and g["q_group"].notna().any():
            ok = g["q_group"].notna().to_numpy()
            q = g["q_group"].to_numpy(dtype=float)[ok]
            l = loss[ok]
            orc = oracle_aurc(l)
            aq = aurc(l, q)
            row.update({"aurc_q_group": aq, "eaurc_q_group": aq - orc,
                        "n_scored_q_group": int(ok.sum())})
        per_sample.append(row)
    return {
        "status": "EVALUATED", "pass": None,
        "note": "Separate GROUP_ONLY / orthogroup-sum target; never merged into q_direct.",
        "n_groups": int(df.groupby(["sample_id", "orthogroup_id"]).ngroups),
        "pct_gt_2x": float(df["loss_cat_2x"].mean()) if len(df) else float("nan"),
        "median_abs_log2fc": float(df["loss_abs"].median()) if len(df) else float("nan"),
        "per_sample": per_sample,
    }


# ---------------------------------------------------------------------------
# Arm-level descriptive metrics / structural absence views
# ---------------------------------------------------------------------------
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
             false_pav_rate: float | None = None) -> dict:
    truth = _prepare_truth(truth)
    genes = truth[["gene_id", "orthogroup_id", "chrom", "start", "homolog_link"]].drop_duplicates("gene_id")
    blocks = build_gene_blocks(genes, BLOCK_BP)
    bins = fixed_gene_bins(genes, BLOCK_BP)
    target = prepare_arm_frame(truth, arms, target_arm, q_direct)
    # Primary scored frame requires q_direct and all four comparator scores
    # (B1/B2/B3) to be finite; otherwise that baseline is explicitly missing.
    scored = target[target["in_U_ref_expr"] & target["q_direct"].notna()
                    & target["B1"].notna() & target["B2"].notna()
                    & target["B3"].notna()].copy()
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
    if m5_off_arms is not None:
        off = prepare_arm_frame(truth, m5_off_arms, target_arm, q_direct)
        off_scored = off[off["in_U_ref_expr"] & off["q_direct"].notna()
                         & off["B1"].notna() & off["B2"].notna() & off["B3"].notna()].copy()
        m5_off = {"g3": evaluate_g3(off_scored, genes, blocks, bins, B, seed),
                  "g2": evaluate_g2(off, blocks, threshold, B, seed)}
    group_only = evaluate_group_only(
        truth, group_only_arms if group_only_arms is not None else arms,
        arm_name=group_only_arm, threshold=threshold)
    arm_metrics = summarise_arms(truth, arms)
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
        "gates": gates,
        "g3_secondary_pooled": {"pooled_delta_eaurc": pooled,
                                "median_of_per_sample_delta_eaurc": point_pool,
                                "note": "descriptive secondary only; unique primary G3 is the block-bootstrap median of per-sample paired ΔE-AURC"},
        "per_sample": per_sample.to_dict("records"),
        "block_sizes": g3["block_size_distribution"],
        "m5_off": m5_off,
        "m5_on_off": {"on": {"g3": g3, "g2": g2}, "off": m5_off},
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
    result = evaluate(truth, arms, target_arm=args.target_arm, q_direct=q,
                      m5_off_arms=m5_off, expected_arms=expected,
                      group_only_arms=group_only, group_only_arm=args.group_only_arm,
                      B=args.bootstrap_B, seed=args.seed,
                      threshold=args.abstain_threshold,
                      zero_look_attested=args.zero_look_attested,
                      breakpoint_iou=args.breakpoint_iou, pav_recall=args.pav_recall,
                      false_pav_rate=args.false_pav_rate)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    gates = result.pop("gates")
    # Machine-readable gate + tidy summary outputs required by T25a.
    (out / "benchmark_gates.json").write_text(
        json.dumps(_json_safe({"gates": gates, "m5_off": result.get("m5_off"),
                               "m5_on_off": result.get("m5_on_off"),
                               "group_only": result.get("group_only"),
                               "metadata": {k: result[k] for k in
                                            ("protocol", "target_arm", "expected_arms",
                                             "observed_arms", "n_truth_rows", "n_scored_individual_gene_rows",
                                             "primary_universe", "primary_scale", "q_direct_contract",
                                             "g3_secondary_pooled", "block_sizes")}}),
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
                                "q_direct_contract", "g3_secondary_pooled")}),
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
