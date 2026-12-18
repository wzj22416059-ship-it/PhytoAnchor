#!/usr/bin/env python
"""Structured co-expression evidence cards (T20, Phase 3B).

Instead of summing a pair of genes into one opaque ``w50`` score, an evidence
card reports every component separately:

* ``r_global`` (M2 global Spearman),
* ``r_within`` (M3 Fisher-z, per-study, ``nan_mask`` zero-variance handling),
* organ-specific within-study correlations for leaf and fruit,
* effective independent study count (Kish ``N_eff``),
* DerSimonian-Laird cross-study heterogeneity (``tau^2`` and ``I^2`` on Fisher-z),
* Simpson direction-conflict flag,
* leave-one-study-out stability,
* nested technical sensitivity deltas (protocol+rRNA+map vs +chloroplast).

T20 adds a support-aware score (``r_within_shrunk``), a heuristic conservative
lower-magnitude bound (``r_within_lcb90``; this is NOT a coverage-calibrated
DL 90% CI), explicit
GOLD/SILVER/BRONZE/LOW_SUPPORT/CONFLICT tiers, ITAG4.0 GO annotation, and an
independent GSE151451 fruit-pericarp replication column.  The study labels are
the canonical connected-component studies from ``study_dedup.py``.  Top-N cards
default to ranking by |``r_within_shrunk``| while ``--rank-by raw|lcb90``
remains available; ``missing_reason``, ``n_valid_studies`` and
``evidence_tier`` keep every row's support explicit.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.coexpr.coexpr_engine import (  # noqa: E402
    R_CLIP,
    filter_expressed,
    fisher_aggregate,
    gene_of,
    load_expression,
    load_metadata,
    rank_rows,
    standardize_rows,
    study_weight,
)
from scripts.sandbox.coexpr.joint_engine import load_gse151451_counts  # noqa: E402
from scripts.sandbox.coexpr.study_dedup import attach_canonical_studies  # noqa: E402

TPM = REPO_ROOT / "data" / "pilot_260" / "tomato_full_tpm_matrix.tsv.gz"
QC = REPO_ROOT / "data" / "pilot_260" / "tomato_full_qc_fingerprints.csv"
CANON = REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
MANIFEST = REPO_ROOT / "data" / "manifests" / "tomato_pilot_284_srr_resolved.csv"
GMT = REPO_ROOT / "data" / "reference" / "tomato_itag4_go.gmt"
GSE151451 = REPO_ROOT / "data" / "pilot_260" / "GSE151451_processed_ind-count.tsv.gz"
OUT = REPO_ROOT / "tasks" / "inbox" / "T20_evidence_cards_v2"

#: One-sided 90% normal quantile used for the conservative Fisher-z bound.
Z90 = 1.2815515655446004
SHRINK_K_DEFAULT = 5.0
SHRINK_K_SENSITIVITY = (3.0, 5.0, 10.0)
GSE151451_MIN_TOTAL = 50_000.0

#: T19 module definitions: display label -> ITAG4.0 base gene id.
MODULES = {
    "carotenoid_ripening_LCYE_PSY1_RIN": [
        ("LCYE", "Solyc12g008980"),
        ("PSY1", "Solyc03g031860"),
        ("RIN", "Solyc05g012020"),
    ],
    "acylsugar_ASAT": [
        ("ASAT2", "Solyc04g012020"),
        ("ASAT3", "Solyc11g067270"),
        ("ASAT4", "Solyc01g105580"),
    ],
}

GENE_SYMBOLS = {
    "Solyc03g031860": "PSY1", "Solyc03g123760": "PDS",
    "Solyc01g097810": "ZDS", "Solyc10g081650": "CRTISO",
    "Solyc12g008980": "LCYE", "Solyc06g074240": "CYCB",
    "Solyc08g075490": "CCD4B", "Solyc05g012020": "RIN",
    "Solyc10g006880": "NOR", "Solyc06g069430": "FUL1",
    "Solyc07g055920": "TAGL1", "Solyc10g083630": "SlDML2",
    "Solyc04g012020": "ASAT2", "Solyc11g067270": "ASAT3",
    "Solyc01g105580": "ASAT4", "Solyc12g006820": "Solyc12g006820",
}


# ---------------------------------------------------------------------------
# standalone statistical diagnostics (also directly unit-tested)
# ---------------------------------------------------------------------------
def effective_study_count(weights) -> float:
    """Kish effective count: ``(sum w)^2 / sum(w^2)``.

    ``weights`` is a 1-D sequence of positive study weights.  For
    ``[0.90] + [0.01]*10`` this returns approximately 1.233.
    """
    w = np.asarray(weights, dtype=np.float64)
    w = w[np.isfinite(w) & (w > 0)]
    if w.size == 0:
        return float("nan")
    sw2 = float(np.sum(w * w))
    if sw2 <= 0:
        return float("nan")
    return float(np.sum(w) ** 2 / sw2)


#: Common aliases used in the task text / downstream code.
neff = effective_study_count
n_eff = effective_study_count
N_eff = effective_study_count


def shrunk_score(r_within, neff_value, k: float = SHRINK_K_DEFAULT):
    """Support-shrunk signed score used for T20 ranking.

    ``sign(r) * |r| * sqrt(N_eff / (N_eff + k))``.  It preserves direction while
    penalising pairs whose apparent r_within rests on only a few effective
    studies.  Works on scalars or arrays.
    """
    r = np.asarray(r_within, dtype=np.float64)
    n = np.asarray(neff_value, dtype=np.float64)
    k = float(k)
    if k < 0:
        raise ValueError("shrink k must be non-negative")
    with np.errstate(invalid="ignore", divide="ignore"):
        scale = np.where((n >= 0) & np.isfinite(n), np.sqrt(n / (n + k)), np.nan)
        out = np.sign(r) * np.abs(r) * scale
    out = np.where(np.isfinite(r), out, np.nan)
    return float(out) if out.ndim == 0 else out


def within_study_lcb90(r_within, weight_sum, neff_value, tau2, z90: float = Z90):
    """Conservative lower-magnitude confidence bound at 90% (Fisher-z based).

    Heuristic conservative magnitude bound, NOT a coverage-calibrated
    DerSimonian-Laird 90% confidence interval.  The point estimate is the
    fixed-effect Fisher-z pool while the standard-error term below is an
    approximation; use this column for ranking/transparency, not as a formal
    significance test.  The numeric formula is intentionally frozen in T24.

    The random-effects standard error is
    ``sqrt(1 / sum(w_s) + tau2 / N_eff)``.  The function returns the non-negative
    lower bound on |r|, ``tanh(max(0, |zbar| - z90*se))``; if the interval
    crosses zero the bound is clamped to 0.  Inputs may be scalars or arrays.
    """
    r = np.asarray(r_within, dtype=np.float64)
    sw = np.asarray(weight_sum, dtype=np.float64)
    n = np.asarray(neff_value, dtype=np.float64)
    t2 = np.asarray(tau2, dtype=np.float64)
    with np.errstate(invalid="ignore", divide="ignore"):
        se = np.sqrt(1.0 / sw + t2 / n)
        zbar = np.arctanh(np.clip(r, -R_CLIP, R_CLIP))
        lower = np.tanh(np.maximum(0.0, np.abs(zbar) - float(z90) * se))
    lower = np.where(np.isfinite(r) & np.isfinite(se) & (sw > 0) & (n > 0),
                     lower, np.nan)
    return float(lower) if lower.ndim == 0 else lower


def simpson_conflict(r_global, r_within, min_abs: float = 0.25):
    """True when global and within-study estimates have opposite signs.

    A conflict is only flagged when both estimates are at least ``min_abs`` in
    magnitude, so a near-zero estimate does not create a spurious conflict.
    Supports scalar inputs (returns bool) or arrays (returns bool array).
    """
    rg = np.asarray(r_global, dtype=np.float64)
    rw = np.asarray(r_within, dtype=np.float64)
    ok = np.isfinite(rg) & np.isfinite(rw)
    opposite = np.sign(rg) != np.sign(rw)
    big = np.minimum(np.abs(rg), np.abs(rw)) >= float(min_abs)
    out = ok & opposite & big
    if out.ndim == 0:
        return bool(out)
    return out


def assign_evidence_tier(df: pd.DataFrame) -> pd.Series:
    """Assign T20 evidence tiers to an evidence-card table.

    CONFLICT overrides all other tiers.  GOLD/SILVER/BRONZE require a valid
    within-study estimate and drop-1 sign stability; all remaining rows are
    LOW_SUPPORT.  The thresholds are the literal T20 specification.
    """
    n = len(df)
    tier = pd.Series("LOW_SUPPORT", index=df.index, dtype=object)
    if n == 0:
        return tier
    ok = df["missing_reason"].eq("OK") & np.isfinite(df["r_within"])
    stable = df["sign_stable_drop1"].eq(True)
    n_valid = pd.to_numeric(df["n_valid_studies"], errors="coerce")
    neff_v = pd.to_numeric(df["N_eff"], errors="coerce")
    abs_rw = np.abs(pd.to_numeric(df["r_within"], errors="coerce"))
    lcb = pd.to_numeric(df["r_within_lcb90"], errors="coerce")
    bronze = ok & stable & (n_valid >= 5)
    tier[bronze] = "BRONZE"
    silver = ok & stable & (neff_v >= 5) & (abs_rw >= 0.35)
    tier[silver] = "SILVER"
    gold = (ok & stable & (neff_v >= 10) & (abs_rw >= 0.40)
            & (lcb >= 0.25))
    tier[gold] = "GOLD"
    conflict = df["simpson_conflict"].eq(True)
    tier[conflict] = "CONFLICT"
    return tier


def load_go_gene_terms(gmt_path: str | Path = GMT) -> dict[str, list[str]]:
    """Map ITAG4.0 gene id -> sorted GO-term strings (''GOID|name'')."""
    p = Path(gmt_path)
    gene_terms: dict[str, set[str]] = defaultdict(set)
    if not p.is_file():
        return {}
    with open(p, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            go_id, go_name = parts[0], parts[1]
            label = f"{go_id}|{go_name}"
            for gene in parts[2:]:
                if gene:
                    gene_terms[gene].add(label)
    return {g: sorted(v) for g, v in gene_terms.items()}


def load_gse151451_ranked(
    gse_path: str | Path | None = GSE151451,
    genes: list[str] | None = None,
) -> dict:
    """Load the independent GSE151451 fruit-pericarp cohort for replication.

    The ``ind-count`` matrix is filtered to samples with >=50k shared reads,
    CPM-normalised within GSE151451 (totals over all 34,761 genes), then
    ``log2(CPM+1)`` rank-standardised.  This is strictly an external column:
    it is never concatenated into the AWS M2/M3 matrix.
    """
    if gse_path is None:
        return {"genes": [], "Z": None, "valid": np.array([], dtype=bool),
                "depth": {}, "caveat": "GSE151451 not loaded"}
    p = Path(gse_path)
    if not p.is_file():
        return {"genes": [], "Z": None, "valid": np.array([], dtype=bool),
                "depth": {}, "caveat": f"GSE151451 file not found: {p}"}
    counts, depth = load_gse151451_counts(p, min_total_reads=GSE151451_MIN_TOTAL)
    totals = counts.sum(axis=0).astype(float)
    wanted = list(dict.fromkeys(str(g) for g in (genes or counts.index)))
    present = [g for g in wanted if g in counts.index]
    if not present:
        return {"genes": [], "Z": None, "valid": np.array([], dtype=bool),
                "depth": depth, "caveat": "no requested genes in GSE151451"}
    sub = counts.loc[present].div(totals, axis=1) * 1e6
    log = np.log2(sub.to_numpy(dtype=np.float64) + 1.0)
    valid = np.ptp(log, axis=1) > 0
    Z = standardize_rows(rank_rows(log))
    depth = dict(depth)
    depth["normalisation"] = "CPM over all GSE151451 genes; log2(CPM+1); Spearman rank rows"
    depth["caveat"] = ("ind-count is the ~4% dual-parent shared-read subset on "
                       "breaker skin tissue, independent of AWS and never pooled")
    return {"genes": present, "Z": Z, "valid": valid, "depth": depth}


def _dl_heterogeneity_vec(z: np.ndarray, weights,
                          min_studies: int = 2) -> dict:
    """Vectorised DerSimonian-Laird heterogeneity on Fisher-z.

    ``z`` is (n_studies, n_features), with NaN marking invalid studies.  Returns
    arrays keyed by tau2, I2 (0-1), I2_percent, Q, df, k, C.
    """
    z = np.asarray(z, dtype=np.float64)
    if z.ndim == 1:
        z = z[:, None]
    w = np.asarray(weights, dtype=np.float64)
    if w.ndim != 1 or len(w) != z.shape[0]:
        raise ValueError("weights must be a 1-D array matching z rows")
    valid = np.isfinite(z) & np.isfinite(w)[:, None] & (w[:, None] > 0)
    k = valid.sum(axis=0)
    sw = np.where(valid, w[:, None], 0.0).sum(axis=0)
    sw2 = np.where(valid, (w * w)[:, None], 0.0).sum(axis=0)
    z0 = np.where(valid, z, 0.0)
    zsum = np.where(valid, z0 * w[:, None], 0.0).sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        zbar = np.where(sw > 0, zsum / sw, np.nan)
        Q = np.where(valid, w[:, None] * (z0 - zbar[None, :]) ** 2, 0.0).sum(axis=0)
        df = k - 1.0
        C = sw - sw2 / sw
        tau2 = np.where((k >= min_studies) & (C > 0),
                        np.maximum(0.0, (Q - df) / C), np.nan)
        I2 = np.where((k >= min_studies) & (Q > 0),
                      np.maximum(0.0, (Q - df) / Q),
                      np.where(k >= min_studies, 0.0, np.nan))
    return {
        "tau2": tau2, "I2": I2, "I2_percent": 100.0 * I2,
        "Q": Q, "df": df, "k": k, "C": C,
    }


def dl_heterogeneity(z, weights) -> dict:
    """Scalar DerSimonian-Laird heterogeneity for Fisher-z values.

    Returns a dict with ``tau2`` (Fisher-z scale), ``I2`` (fraction 0-1),
    ``I2_percent``, ``Q``, ``df``, ``k`` and ``C``.  Invalid/missing study
    entries (NaN or non-positive weights) are dropped.
    """
    z_arr = np.asarray(z, dtype=np.float64)
    res = _dl_heterogeneity_vec(z_arr[:, None], weights)
    return {
        "tau2": float(res["tau2"][0]),
        "I2": float(res["I2"][0]),
        "I2_percent": float(res["I2_percent"][0]),
        "Q": float(res["Q"][0]),
        "df": float(res["df"][0]),
        "k": int(res["k"][0]),
        "C": float(res["C"][0]),
    }


#: Explicit alias for readers/tests that use the full method name.
dersimonian_laird = dl_heterogeneity


def _drop1_matrix(rs: np.ndarray, weights,
                  min_remaining_studies: int = 1) -> dict:
    """Vectorised leave-one-study-out stability for correlation estimates.

    ``rs`` is (n_studies, n_features) with NaN marking invalid studies.  The
    full estimate is the nan-mask weighted Fisher-z pool (requiring >=2 valid
    studies).  Drop-1 estimates recompute that pool after deleting each study;
    they are defined when at least ``min_remaining_studies`` valid studies remain
    (default 1, so 2-study pairs still get a diagnostic).  Sign stability is
    False when any finite drop-1 estimate has the opposite sign to the full
    estimate.
    """
    rs = np.asarray(rs, dtype=np.float64)
    if rs.ndim == 1:
        rs = rs[:, None]
    w = np.asarray(weights, dtype=np.float64)
    if w.ndim != 1 or len(w) != rs.shape[0]:
        raise ValueError("weights must match rs rows")
    valid = np.isfinite(rs) & np.isfinite(w)[:, None] & (w[:, None] > 0)
    z = np.where(valid, np.arctanh(np.clip(rs, -R_CLIP, R_CLIP)), 0.0)
    k = valid.sum(axis=0)
    sw = np.where(valid, w[:, None], 0.0).sum(axis=0)
    sz = np.where(valid, z * w[:, None], 0.0).sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        full = np.where((k >= 2) & (sw > 0), np.tanh(sz / sw), np.nan)
    G = rs.shape[1]
    mn = np.full(G, np.inf)
    mx = np.full(G, -np.inf)
    n_drop = np.zeros(G, dtype=np.int32)
    flip = np.zeros(G, dtype=bool)
    for i in range(rs.shape[0]):
        vi = valid[i]
        rem_n = k - vi.astype(np.int32)
        rem_sw = sw - np.where(vi, w[i], 0.0)
        rem_sz = sz - np.where(vi, z[i] * w[i], 0.0)
        ok = (rem_n >= int(min_remaining_studies)) & (rem_sw > 0) & vi
        with np.errstate(invalid="ignore", divide="ignore"):
            drop = np.where(ok, np.tanh(rem_sz / rem_sw), np.nan)
        fin = np.isfinite(drop)
        mn = np.where(fin, np.minimum(mn, drop), mn)
        mx = np.where(fin, np.maximum(mx, drop), mx)
        n_drop += fin.astype(np.int32)
        flip |= fin & np.isfinite(full) & (full * drop < 0)
    any_drop = n_drop > 0
    mn = np.where(any_drop, mn, np.nan)
    mx = np.where(any_drop, mx, np.nan)
    stable = np.where(np.isfinite(full) & any_drop, ~flip, np.nan)
    return {"min": mn, "max": mx, "stable": stable, "n": n_drop,
            "full": full}


def drop1_stability(rs, weights, min_remaining_studies: int = 1) -> dict:
    """Scalar leave-one-study-out stability summary.

    Returns ``r_within_min_drop1``, ``r_within_max_drop1``,
    ``sign_stable_drop1`` and ``n_drop1_valid``.
    """
    r = np.asarray(rs, dtype=np.float64)
    res = _drop1_matrix(r[:, None], weights, min_remaining_studies)
    stable = res["stable"][0]
    return {
        "r_within_min_drop1": float(res["min"][0]),
        "r_within_max_drop1": float(res["max"][0]),
        "sign_stable_drop1": (bool(stable) if np.isfinite(stable) else None),
        "n_drop1_valid": int(res["n"][0]),
    }


# ---------------------------------------------------------------------------
@dataclass
class StudyBlock:
    study: str
    n: int
    Z: np.ndarray
    valid: np.ndarray
    weight: float


def _numeric_filled(meta: pd.DataFrame, col: str) -> np.ndarray:
    v = pd.to_numeric(meta[col], errors="coerce").to_numpy(dtype=np.float64)
    finite = np.isfinite(v)
    fill = float(np.median(v[finite])) if finite.any() else 0.0
    v = np.where(finite, v, fill)
    sd = float(np.std(v))
    if sd > 0:
        v = (v - float(np.mean(v))) / sd
    return v


def _design_matrix(meta: pd.DataFrame, include_chloro: bool) -> np.ndarray:
    cols = [np.ones(len(meta), dtype=np.float64)]
    proto = pd.get_dummies(meta["inferred_protocol_task1"].astype(str),
                           drop_first=True)
    if proto.shape[1]:
        cols.extend(proto.to_numpy(dtype=np.float64).T)
    for col in ("rrna_read_frac", "salmon_percent_mapped"):
        cols.append(_numeric_filled(meta, col))
    if include_chloro:
        cols.append(_numeric_filled(meta, "chloroplast_read_frac"))
    return np.column_stack(cols)


class EvidenceEngine:
    """Compute structured evidence-card metrics for one or more bait genes."""

    def __init__(self, mat: pd.DataFrame, meta: pd.DataFrame,
                 min_study_n: int = 4,
                 go_terms: dict[str, list[str]] | None = None,
                 gse_data: dict | None = None) -> None:
        if len(meta) != mat.shape[1]:
            raise ValueError("meta rows must align with mat columns")
        self.mat = mat
        self.meta = meta
        self.genes = list(mat.index.astype(str))
        self.gene_index = {g: i for i, g in enumerate(self.genes)}
        self.n_genes = len(self.genes)
        self.X = mat.to_numpy(dtype=np.float64)
        self.studies = meta["study"].astype(str).to_numpy()
        self.tissue = meta["tissue_v2"].astype(str).to_numpy()
        self.study_order = sorted(pd.unique(self.studies).tolist())
        self.min_study_n = int(min_study_n)

        self.main_blocks = self._study_blocks(None)
        self.leaf_blocks = self._study_blocks("leaf")
        self.fruit_blocks = self._study_blocks("fruit")
        if self.main_blocks:
            self.main_valid_counts = np.vstack(
                [b.valid for b in self.main_blocks]).sum(axis=0).astype(np.int32)
        else:
            self.main_valid_counts = np.zeros(self.n_genes, dtype=np.int32)
        self.valid_global = np.ptp(self.X, axis=1) > 0
        self.Z_global = standardize_rows(rank_rows(self.X))
        self.Z_res1, self.valid_res1 = self._residual_ranks(False)
        self.Z_res2, self.valid_res2 = self._residual_ranks(True)
        # GO annotation and independent GSE151451 replication are optional
        # annotation layers; the core card metrics remain usable without them.
        self.go_terms = go_terms or {}
        gse_data = gse_data or {}
        self.gse_depth = dict(gse_data.get("depth", {}))
        self.gse_caveat = gse_data.get("caveat", "") or self.gse_depth.get("caveat", "")
        self.gse_genes = list(gse_data.get("genes", []))
        self.gse_Z = gse_data.get("Z")
        self.gse_valid = np.asarray(gse_data.get("valid", []), dtype=bool)
        self.engine_gse_idx = np.full(self.n_genes, -1, dtype=np.int32)
        if self.gse_genes and self.gse_Z is not None:
            gse_index = {g: i for i, g in enumerate(self.gse_genes)}
            for i, g in enumerate(self.genes):
                if g in gse_index:
                    self.engine_gse_idx[i] = gse_index[g]
        self.gse_engine_indices = np.where(self.engine_gse_idx >= 0)[0]
        self.gse_rows_for_engine = (
            self.engine_gse_idx[self.gse_engine_indices]
            if len(self.gse_engine_indices) else np.array([], dtype=np.int32)
        )
        self.gse_valid_engine = np.zeros(self.n_genes, dtype=bool)
        if len(self.gse_engine_indices):
            self.gse_valid_engine[self.gse_engine_indices] = (
                self.gse_valid[self.gse_rows_for_engine])

    def _study_blocks(self, tissue_filter: str | None) -> list[StudyBlock]:
        blocks: list[StudyBlock] = []
        for s in self.study_order:
            idx = np.where(self.studies == s)[0]
            if tissue_filter is not None:
                idx = idx[self.tissue[idx] == tissue_filter]
            n = len(idx)
            if n < self.min_study_n:
                continue
            Xs = self.X[:, idx]
            Z = standardize_rows(rank_rows(Xs))
            valid = np.ptp(Xs, axis=1) > 0
            weight = float(study_weight(n, "linear_df"))
            if weight <= 0:
                continue
            blocks.append(StudyBlock(str(s), n, Z, valid, weight))
        return blocks

    def _residual_ranks(self, include_chloro: bool) -> tuple[np.ndarray, np.ndarray]:
        D = _design_matrix(self.meta, include_chloro)
        Xlog = np.log2(self.X + 1.0)
        beta, *_ = np.linalg.lstsq(D, Xlog.T, rcond=None)
        R = Xlog.T - D @ beta              # samples x genes
        valid = np.ptp(R, axis=0) > 0
        return standardize_rows(rank_rows(R.T)), valid

    def _global_corr(self, bi: int) -> np.ndarray:
        r = self.Z_global[bi] @ self.Z_global.T
        ok = self.valid_global & bool(self.valid_global[bi])
        return np.where(ok, r, np.nan)

    def _residual_corr(self, bi: int, Z: np.ndarray, valid_res: np.ndarray) -> np.ndarray:
        r = Z[bi] @ Z.T
        ok = valid_res & bool(valid_res[bi])
        return np.where(ok, r, np.nan)

    def _gse_corr(self, bi: int) -> np.ndarray:
        """Spearman correlation inside GSE151451 for one bait against all genes."""
        out = np.full(self.n_genes, np.nan, dtype=np.float64)
        if self.gse_Z is None or not len(self.gse_genes):
            return out
        bait_row = int(self.engine_gse_idx[bi])
        if bait_row < 0 or not self.gse_valid[bait_row]:
            return out
        r_present = self.gse_Z[bait_row] @ self.gse_Z.T
        valid_pair = self.gse_valid[bait_row] & self.gse_valid
        r_present = np.where(valid_pair, r_present, np.nan)
        rows = self.gse_rows_for_engine
        out[self.gse_engine_indices] = r_present[rows]
        out[~self.gse_valid_engine] = np.nan
        return out

    def _within_stats(self, bi: int) -> dict:
        G = self.n_genes
        blocks = self.main_blocks
        if not blocks:
            nan = np.full(G, np.nan)
            zero_i = np.zeros(G, dtype=np.int32)
            return {
                "r_within": nan, "n_valid_studies": zero_i,
                "n_valid_samples": zero_i, "N_eff": nan,
                "wsum": np.zeros(G, dtype=np.float64),
                "r_within_lcb90": nan,
                "tau2": nan, "I2": nan, "I2_percent": nan,
                "r_within_min_drop1": nan, "r_within_max_drop1": nan,
                "sign_stable_drop1": np.full(G, np.nan),
                "n_drop1_valid": zero_i,
            }
        S = len(blocks)
        rs = np.empty((S, G), dtype=np.float64)
        n_s = np.array([b.n for b in blocks], dtype=np.float64)
        weights = np.array([b.weight for b in blocks], dtype=np.float64)
        for k, b in enumerate(blocks):
            r = b.Z[bi] @ b.Z.T
            mask = b.valid[bi] & b.valid
            rs[k] = np.where(mask, r, np.nan)
        valid = np.isfinite(rs)
        r_within = fisher_aggregate(rs, weights, min_studies=2)
        n_valid = valid.sum(axis=0)
        n_samples = np.where(valid, n_s[:, None], 0.0).sum(axis=0)
        wsum = np.where(valid, weights[:, None], 0.0).sum(axis=0)
        w2sum = np.where(valid, (weights * weights)[:, None], 0.0).sum(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            neff_arr = np.where(wsum > 0, wsum * wsum / w2sum, np.nan)
        z = np.where(valid, np.arctanh(np.clip(rs, -R_CLIP, R_CLIP)), np.nan)
        dl = _dl_heterogeneity_vec(z, weights)
        drop = _drop1_matrix(rs, weights)
        lcb90 = within_study_lcb90(r_within, wsum, neff_arr, dl["tau2"])
        return {
            "r_within": r_within,
            "n_valid_studies": n_valid.astype(np.int32),
            "n_valid_samples": n_samples.astype(np.int32),
            "N_eff": neff_arr,
            "wsum": wsum,
            "r_within_lcb90": lcb90,
            "tau2": dl["tau2"], "I2": dl["I2"],
            "I2_percent": dl["I2_percent"],
            "r_within_min_drop1": drop["min"],
            "r_within_max_drop1": drop["max"],
            "sign_stable_drop1": drop["stable"],
            "n_drop1_valid": drop["n"],
        }

    def _organ_stats(self, blocks: list[StudyBlock], bi: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        G = self.n_genes
        if not blocks:
            nan = np.full(G, np.nan)
            zero = np.zeros(G, dtype=np.int32)
            return nan, zero, zero
        acc_w = np.zeros(G, dtype=np.float64)
        acc_wz = np.zeros(G, dtype=np.float64)
        n_valid = np.zeros(G, dtype=np.int32)
        n_samples = np.zeros(G, dtype=np.int32)
        for b in blocks:
            r = b.Z[bi] @ b.Z.T
            mask = b.valid[bi] & b.valid
            if not mask.any():
                continue
            z = np.arctanh(np.clip(r, -R_CLIP, R_CLIP))
            acc_w += np.where(mask, b.weight, 0.0)
            acc_wz += np.where(mask, b.weight * z, 0.0)
            n_valid += mask.astype(np.int32)
            n_samples += np.where(mask, b.n, 0).astype(np.int32)
        with np.errstate(invalid="ignore", divide="ignore"):
            r_out = np.where((n_valid >= 2) & (acc_w > 0),
                             np.tanh(acc_wz / acc_w), np.nan)
        return r_out, n_valid, n_samples

    def _missing_reason(self, bi: int, n_valid_studies: np.ndarray) -> np.ndarray:
        G = self.n_genes
        reason = np.full(G, "INSUFFICIENT_STUDIES", dtype=object)
        ok = n_valid_studies >= 2
        reason[ok] = "OK"
        if not self.main_blocks:
            return reason
        bait_valid = int(sum(int(b.valid[bi]) for b in self.main_blocks))
        if bait_valid == 0:
            zero_all = np.ones(G, dtype=bool)
        else:
            zero_all = self.main_valid_counts == 0
        reason[(~ok) & zero_all] = "ZERO_VAR_ALL"
        return reason

    def cards_for_bait(self, bait_id: str,
                       shrink_k: float = SHRINK_K_DEFAULT) -> pd.DataFrame:
        """Return one evidence-card row per candidate gene (self excluded)."""
        bait_id = gene_of(str(bait_id))
        if bait_id not in self.gene_index:
            raise KeyError(f"bait {bait_id!r} is not in the evidence-card gene universe")
        bi = self.gene_index[bait_id]
        rg = self._global_corr(bi)
        rres1 = self._residual_corr(bi, self.Z_res1, self.valid_res1)
        rres2 = self._residual_corr(bi, self.Z_res2, self.valid_res2)
        stats = self._within_stats(bi)
        r_leaf, nv_leaf, ns_leaf = self._organ_stats(self.leaf_blocks, bi)
        r_fruit, nv_fruit, ns_fruit = self._organ_stats(self.fruit_blocks, bi)
        reason = self._missing_reason(bi, stats["n_valid_studies"])
        rgse_all = self._gse_corr(bi)

        keep = np.arange(self.n_genes) != bi
        idx = np.where(keep)[0]
        candidates = [self.genes[i] for i in idx]
        symbol = [GENE_SYMBOLS.get(g, "") for g in candidates]
        with np.errstate(invalid="ignore"):
            delta1 = rg - rres1
            delta2 = rg - rres2

        stable_obj = np.array([
            bool(stats["sign_stable_drop1"][i])
            if np.isfinite(stats["sign_stable_drop1"][i]) else None
            for i in idx
        ], dtype=object)

        # GO functional context (ITAG4.0 GMT; empty when gene has no annotation).
        go_lists = [self.go_terms.get(g, []) for g in candidates]
        go_n_terms = np.array([len(x) for x in go_lists], dtype=np.int32)
        go_preview = ["; ".join(x[:3]) if x else "" for x in go_lists]
        bait_go = set(self.go_terms.get(bait_id, []))
        shared_go_n = np.array([len(set(x) & bait_go) for x in go_lists],
                               dtype=np.int32)
        shared_go = shared_go_n > 0

        # Independent external replication: GSE151451 fruit-pericarp only.
        rgse = rgse_all[idx]
        ref_for_agree = np.where(np.isfinite(r_fruit), r_fruit,
                                 stats["r_within"])[idx]
        agree_obj = np.empty(len(idx), dtype=object)
        for j, (a, b) in enumerate(zip(rgse, ref_for_agree)):
            if np.isfinite(a) and np.isfinite(b):
                agree_obj[j] = bool((a > 0 and b > 0) or (a < 0 and b < 0))
            else:
                agree_obj[j] = None

        r_within_shrunk = shrunk_score(stats["r_within"], stats["N_eff"],
                                       shrink_k)[idx]

        df = pd.DataFrame({
            "candidate_id": candidates,
            "candidate_symbol": symbol,
            "r_global": rg[idx],
            "r_within": stats["r_within"][idx],
            "r_within_shrunk": r_within_shrunk,
            "r_within_lcb90": stats["r_within_lcb90"][idx],
            "r_leaf_within": r_leaf[idx],
            "r_fruit_within": r_fruit[idx],
            "simpson_conflict": simpson_conflict(rg[idx], stats["r_within"][idx]),
            "n_valid_studies": stats["n_valid_studies"][idx],
            "n_valid_samples": stats["n_valid_samples"][idx],
            "missing_reason": reason[idx],
            "N_eff": stats["N_eff"][idx],
            "tau2": stats["tau2"][idx],
            "I2": stats["I2"][idx],
            "I2_percent": stats["I2_percent"][idx],
            "r_within_min_drop1": stats["r_within_min_drop1"][idx],
            "r_within_max_drop1": stats["r_within_max_drop1"][idx],
            "sign_stable_drop1": stable_obj,
            "n_drop1_valid": stats["n_drop1_valid"][idx],
            "r_gse151451_pericarp": rgse,
            "gse151451_sign_agree": agree_obj,
            "go_n_terms": go_n_terms,
            "go_terms_preview": go_preview,
            "shared_go_with_bait": shared_go,
            "shared_go_with_bait_n": shared_go_n,
            "n_valid_studies_leaf": nv_leaf[idx],
            "n_valid_samples_leaf": ns_leaf[idx],
            "n_valid_studies_fruit": nv_fruit[idx],
            "n_valid_samples_fruit": ns_fruit[idx],
            "r_resid_proto_rrna": rres1[idx],
            "r_resid_plus_chloro": rres2[idx],
            "delta_r_proto_rrna": delta1[idx],
            "delta_r_plus_chloro": delta2[idx],
        })
        df["evidence_tier"] = assign_evidence_tier(df)
        return df

    def top_cards(self, bait_id: str, top: int = 50,
                  rank_by: str = "shrunk",
                  shrink_k: float = SHRINK_K_DEFAULT) -> pd.DataFrame:
        """Evidence cards ranked for one bait.

        ``rank_by='shrunk'`` (default) sorts by ``|r_within_shrunk|`` so high-
        N_eff reproducible hits surface first; ``raw`` uses ``|r_within|`` and
        ``lcb90`` uses the conservative non-negative magnitude bound.  NaNs sort
        last.  Ties use ``|r_within|`` then candidate id so output is
        deterministic.  Simpson conflicts are labelled ``evidence_tier=CONFLICT``
        and separately surfaced in the PI highlights table.
        """
        if rank_by not in ("shrunk", "raw", "lcb90"):
            raise ValueError("rank_by must be one of 'shrunk', 'raw', 'lcb90'")
        df = self.cards_for_bait(bait_id, shrink_k=shrink_k).copy()
        if rank_by == "shrunk":
            score = df["r_within_shrunk"].abs()
        elif rank_by == "raw":
            score = df["r_within"].abs()
        else:
            score = df["r_within_lcb90"]
        df["_score"] = score
        df["_tie"] = df["r_within"].abs()
        df = df.sort_values(
            ["_score", "_tie", "candidate_id"],
            ascending=[False, False, True], na_position="last", kind="stable",
        ).head(int(top)).drop(columns=["_score", "_tie"])
        df.insert(0, "rank", np.arange(1, len(df) + 1, dtype=int))
        return df.reset_index(drop=True)


def _add_bait_columns(df: pd.DataFrame, bait_label: str, bait_id: str,
                      module: str) -> pd.DataFrame:
    out = df.copy()
    out.insert(0, "module", module)
    out.insert(1, "bait_label", bait_label)
    out.insert(2, "bait_id", bait_id)
    # Keep the evidence fields as-is; rank is already inserted by top_cards and
    # shifts to column 3 automatically.
    return out


def _as_manifest_list(manifest_path) -> list[Path]:
    if manifest_path is None:
        return []
    if isinstance(manifest_path, (str, Path)):
        return [Path(manifest_path)]
    return [Path(p) for p in manifest_path]


def _manifest_tissue_labels(manifest_path) -> dict[str, str]:
    """Best-effort tissue_v2 fallback for samples missing from the canonical table."""
    labels: dict[str, str] = {}
    for p in _as_manifest_list(manifest_path):
        if not p.is_file():
            continue
        df = pd.read_csv(p, low_memory=False)
        if "gsm" not in df.columns or "tissue_v2" not in df.columns:
            continue
        for gsm, tissue in zip(df["gsm"].astype(str), df["tissue_v2"]):
            if gsm in labels:
                continue
            if pd.isna(tissue):
                continue
            s = str(tissue).strip()
            if s and s.lower() not in ("nan", "other/unknown", "none"):
                labels[gsm] = s
    return labels


def load_evidence_engine(
    extra_genes: list[str] | None = None,
    tpm_path: str | Path = TPM,
    qc_path: str | Path = QC,
    canonical_path: str | Path = CANON,
    manifest_path: str | Path | list | tuple = MANIFEST,
    min_tpm: float = 1.0,
    min_samples: int = 10,
    min_study_n: int = 4,
    gmt_path: str | Path | None = GMT,
    gse_path: str | Path | None = GSE151451,
    strict_extra_genes: bool = True,
    samples: list[str] | None = None,
) -> EvidenceEngine:
    """Load an AWS cohort + metadata for evidence cards.

    ``manifest_path`` may be one manifest or a list (Wave-2 pilot + wave-2
    manifests).  For samples absent from the canonical table, ``tissue_v2`` is
    filled from the manifests; canonical study ids are always recomputed from
    the union of canonical + manifest GSE memberships.
    """
    raw = load_expression(tpm_path)
    if samples is not None:
        wanted_samples = [str(s) for s in samples if str(s) in raw.columns]
        raw = raw.loc[:, wanted_samples]
    mat = filter_expressed(raw, min_tpm=min_tpm, min_samples=min_samples)
    wanted = [gene_of(str(g)) for g in (extra_genes or [])]
    missing = [g for g in wanted if g not in raw.index]
    if missing and strict_extra_genes:
        raise ValueError(f"requested genes are not in the expression matrix: {missing}")
    extra = [g for g in wanted if g in raw.index and g not in mat.index]
    if extra:
        mat = pd.concat([mat, raw.loc[extra]])
    meta = load_metadata(qc_path, canonical_path, list(mat.columns))
    tissue_fallback = _manifest_tissue_labels(manifest_path)
    if tissue_fallback:
        tissues = meta["tissue_v2"].astype(object).tolist()
        for i, gsm in enumerate(meta.index.astype(str)):
            current = tissues[i]
            bad = (current is None or pd.isna(current)
                   or str(current).strip().lower() in ("", "nan", "none", "other/unknown"))
            if bad and gsm in tissue_fallback:
                tissues[i] = tissue_fallback[gsm]
        meta["tissue_v2"] = tissues
    meta = attach_canonical_studies(meta, canonical_path=canonical_path,
                                    manifest_path=manifest_path)
    go_terms = load_go_gene_terms(gmt_path) if gmt_path else {}
    gse_data = (load_gse151451_ranked(gse_path, genes=list(mat.index))
                if gse_path else {})
    return EvidenceEngine(mat, meta, min_study_n=min_study_n,
                          go_terms=go_terms, gse_data=gse_data)


def _collect_module_cards(engine: EvidenceEngine, shrink_k: float) -> pd.DataFrame:
    frames = []
    for module, baits in MODULES.items():
        for label, gid in baits:
            if gid not in engine.gene_index:
                continue
            cards = engine.cards_for_bait(gid, shrink_k=shrink_k)
            frames.append(_add_bait_columns(cards, label, gid, module))
    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True)


HIGHLIGHT_COLUMNS = [
    "highlight_type", "highlight_rank", "module", "bait_label", "bait_id",
    "candidate_id", "candidate_symbol", "evidence_tier",
    "r_global", "r_within", "r_within_shrunk", "r_within_lcb90",
    "r_leaf_within", "r_fruit_within", "r_gse151451_pericarp",
    "gse151451_sign_agree", "N_eff", "n_valid_studies",
    "sign_stable_drop1", "simpson_conflict",
    "cross_organ_opposite", "shared_go_with_bait",
    "shared_go_with_bait_n", "go_terms_preview",
    "tau2", "I2", "r_within_min_drop1", "r_within_max_drop1",
]


def _highlight_columns(df: pd.DataFrame) -> pd.DataFrame:
    return df[[c for c in HIGHLIGHT_COLUMNS if c in df.columns]].copy()


def build_pi_highlights(engine: EvidenceEngine,
                        top_per_module: int = 15,
                        top_conflicts: int = 10,
                        shrink_k: float = SHRINK_K_DEFAULT) -> pd.DataFrame:
    """PI-ready compact table: replicated GOLD/SILVER hits + conflict pairs."""
    full = _collect_module_cards(engine, shrink_k)
    if full.empty:
        return pd.DataFrame(columns=HIGHLIGHT_COLUMNS)
    full["cross_organ_opposite"] = (
        np.isfinite(full["r_leaf_within"])
        & np.isfinite(full["r_fruit_within"])
        & (full["r_leaf_within"] * full["r_fruit_within"] < 0)
    )
    tier_rank = {"GOLD": 0, "SILVER": 1}
    rep = full[
        full["evidence_tier"].isin(["GOLD", "SILVER"])
        & full["gse151451_sign_agree"].eq(True)
    ].copy()
    rep["_tier_rank"] = rep["evidence_tier"].map(tier_rank).fillna(9)
    rep["_score"] = rep["r_within_shrunk"].abs()
    pieces = []
    for module in MODULES:
        sub = rep[rep["module"] == module].sort_values(
            ["_tier_rank", "_score", "r_within_lcb90", "candidate_id"],
            ascending=[True, False, False, True], na_position="last",
            kind="stable",
        ).head(int(top_per_module)).copy()
        if sub.empty:
            continue
        sub["highlight_type"] = "GOLD_SILVER_REPLICATED"
        sub["highlight_rank"] = np.arange(1, len(sub) + 1, dtype=int)
        pieces.append(sub)
    conflict = full[full["evidence_tier"].eq("CONFLICT")].copy()
    if not conflict.empty:
        conflict["_cross"] = conflict["cross_organ_opposite"].astype(int)
        conflict["_cross_interest"] = np.where(
            conflict["cross_organ_opposite"],
            np.minimum(conflict["r_leaf_within"].abs(),
                       conflict["r_fruit_within"].abs()), 0.0)
        conflict["_conflict_strength"] = np.minimum(
            conflict["r_global"].abs(), conflict["r_within"].abs())
        conflict = conflict.sort_values(
            ["_cross", "_cross_interest", "_conflict_strength", "candidate_id"],
            ascending=[False, False, False, True], na_position="last",
            kind="stable",
        ).head(int(top_conflicts)).copy()
        if not conflict.empty:
            conflict["highlight_type"] = "CONFLICT_CROSS_ORGAN"
            conflict["highlight_rank"] = np.arange(1, len(conflict) + 1, dtype=int)
            pieces.append(conflict)
    if not pieces:
        return pd.DataFrame(columns=HIGHLIGHT_COLUMNS)
    out = pd.concat(pieces, ignore_index=True)
    return _highlight_columns(out)


def export_evidence_cards(out_dir: str | Path = OUT, top: int = 50,
                          engine: EvidenceEngine | None = None,
                          rank_by: str = "shrunk",
                          shrink_k: float = SHRINK_K_DEFAULT,
                          include_pi_highlights: bool = True) -> dict:
    """Export T20 module top-N cards plus PI gold/silver/conflict highlights."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if engine is None:
        engine = load_evidence_engine(
            extra_genes=[g for baits in MODULES.values() for _, g in baits],
            strict_extra_genes=False,
        )
    files = {}
    stats = {}
    for module, baits in MODULES.items():
        pieces = []
        for label, gid in baits:
            if gid not in engine.gene_index:
                continue
            cards = engine.top_cards(gid, top=top, rank_by=rank_by,
                                     shrink_k=shrink_k)
            cards = _add_bait_columns(cards, label, gid, module)
            pieces.append(cards)
            stats[f"{module}:{label}"] = {
                "n_rows": int(len(cards)),
                "n_ok": int((cards["missing_reason"] == "OK").sum())
                if len(cards) else 0,
                "n_valid_studies_max": int(cards["n_valid_studies"].max())
                if len(cards) else 0,
                "tier_counts": cards["evidence_tier"].value_counts().to_dict()
                if len(cards) else {},
            }
        if module.startswith("carotenoid"):
            fname = "lcye_psy1_rin_cards_v2.csv"
        else:
            fname = "asat234_cards_v2.csv"
        combined = (pd.concat(pieces, ignore_index=True) if pieces
                    else pd.DataFrame())
        combined.to_csv(out_dir / fname, index=False, encoding="utf-8-sig")
        files[module] = str(out_dir / fname)
    if include_pi_highlights:
        highlights = build_pi_highlights(engine, shrink_k=shrink_k)
        highlights.to_csv(out_dir / "pi_gold_highlights_v2.csv", index=False,
                          encoding="utf-8-sig")
        files["pi_gold_highlights_v2"] = str(out_dir / "pi_gold_highlights_v2.csv")
    summary = {
        "top": int(top),
        "rank_by": rank_by,
        "shrink_k": float(shrink_k),
        "files": files,
        "bait_stats": stats,
        "gse151451_depth": engine.gse_depth,
        "gse151451_caveat": engine.gse_caveat,
        "n_genes": int(engine.n_genes),
    }
    (out_dir / "evidence_cards_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8")
    return {"files": files, "bait_stats": stats}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", default=str(OUT))
    ap.add_argument("--top", type=int, default=50)
    ap.add_argument("--rank-by", choices=["shrunk", "raw", "lcb90"],
                    default="shrunk")
    ap.add_argument("--shrink-k", type=float, default=SHRINK_K_DEFAULT)
    ap.add_argument("--no-pi-highlights", action="store_true")
    args = ap.parse_args(argv)
    t0 = time.time()
    res = export_evidence_cards(args.out_dir, top=args.top,
                                rank_by=args.rank_by, shrink_k=args.shrink_k,
                                include_pi_highlights=not args.no_pi_highlights)
    for k, v in res["files"].items():
        print(f"wrote {v}")
    print(f"bait stats: {json.dumps(res['bait_stats'], ensure_ascii=False)}")
    print(f"runtime: {time.time() - t0:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
