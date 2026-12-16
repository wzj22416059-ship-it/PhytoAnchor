#!/usr/bin/env python
"""Structured co-expression evidence cards (T19, Phase 3B).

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

The study labels are the canonical connected-component studies from
``study_dedup.py``.  Top-50 cards prefer the evidence tier with >=2 valid
studies, drop-1 sign stability and >=5 valid studies, then sort by |r_within|
(then |r_global|); lower tiers are fallback only.  ``missing_reason`` and
``n_valid_studies`` make every row's coverage explicit.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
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
from scripts.sandbox.coexpr.study_dedup import attach_canonical_studies  # noqa: E402

TPM = REPO_ROOT / "data" / "pilot_260" / "tomato_full_tpm_matrix.tsv.gz"
QC = REPO_ROOT / "data" / "pilot_260" / "tomato_full_qc_fingerprints.csv"
CANON = REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
MANIFEST = REPO_ROOT / "data" / "manifests" / "tomato_pilot_284_srr_resolved.csv"
OUT = REPO_ROOT / "tasks" / "inbox" / "T19_evidence_cards"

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
        ("Solyc12g006820", "Solyc12g006820"),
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
    stable = np.where(np.isfinite(full), ~flip, np.nan)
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
                 min_study_n: int = 4) -> None:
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

    def _within_stats(self, bi: int) -> dict:
        G = self.n_genes
        blocks = self.main_blocks
        if not blocks:
            nan = np.full(G, np.nan)
            zero_i = np.zeros(G, dtype=np.int32)
            return {
                "r_within": nan, "n_valid_studies": zero_i,
                "n_valid_samples": zero_i, "N_eff": nan,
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
        return {
            "r_within": r_within,
            "n_valid_studies": n_valid.astype(np.int32),
            "n_valid_samples": n_samples.astype(np.int32),
            "N_eff": neff_arr,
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

    def cards_for_bait(self, bait_id: str) -> pd.DataFrame:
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

        df = pd.DataFrame({
            "candidate_id": candidates,
            "candidate_symbol": symbol,
            "r_global": rg[idx],
            "r_within": stats["r_within"][idx],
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
            "n_valid_studies_leaf": nv_leaf[idx],
            "n_valid_samples_leaf": ns_leaf[idx],
            "n_valid_studies_fruit": nv_fruit[idx],
            "n_valid_samples_fruit": ns_fruit[idx],
            "r_resid_proto_rrna": rres1[idx],
            "r_resid_plus_chloro": rres2[idx],
            "delta_r_proto_rrna": delta1[idx],
            "delta_r_plus_chloro": delta2[idx],
        })
        return df

    def top_cards(self, bait_id: str, top: int = 50) -> pd.DataFrame:
        """Evidence cards ranked for one bait.

        Rows with at least two valid studies, drop-1 sign stability and at least
        five valid studies form the preferred evidence tier; lower tiers are
        used only if fewer than ``top`` such rows exist.  Within a tier, ranking
        is by |r_within| (then |r_global|).  ``missing_reason`` and
        ``n_valid_studies`` are preserved so low-coverage rows can never be
        mistaken for supported within-study edges.
        """
        df = self.cards_for_bait(bait_id)
        ok = df["missing_reason"].eq("OK") & np.isfinite(df["r_within"])
        stable = df["sign_stable_drop1"].eq(True)
        n5 = df["n_valid_studies"].ge(5)
        tier = np.full(len(df), 3, dtype=np.int32)
        tier[ok.to_numpy()] = 2
        tier[(ok & stable).to_numpy()] = 1
        tier[(ok & stable & n5).to_numpy()] = 0
        df = df.copy()
        df["_tier"] = tier
        df["_within_abs"] = np.where(ok, np.abs(df["r_within"]), -np.inf)
        df["_global_abs"] = np.abs(df["r_global"]).fillna(-np.inf)
        df = df.sort_values(
            ["_tier", "_within_abs", "_global_abs", "candidate_id"],
            ascending=[True, False, False, True], kind="stable",
        ).head(int(top)).drop(columns=["_tier", "_within_abs", "_global_abs"])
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


def load_evidence_engine(
    extra_genes: list[str] | None = None,
    tpm_path: str | Path = TPM,
    qc_path: str | Path = QC,
    canonical_path: str | Path = CANON,
    manifest_path: str | Path = MANIFEST,
    min_tpm: float = 1.0,
    min_samples: int = 10,
    min_study_n: int = 4,
) -> EvidenceEngine:
    """Load the 260-sample AWS matrix + canonical metadata for evidence cards."""
    raw = load_expression(tpm_path)
    mat = filter_expressed(raw, min_tpm=min_tpm, min_samples=min_samples)
    wanted = [gene_of(str(g)) for g in (extra_genes or [])]
    missing = [g for g in wanted if g not in raw.index]
    if missing:
        raise ValueError(f"requested genes are not in the expression matrix: {missing}")
    extra = [g for g in wanted if g not in mat.index]
    if extra:
        mat = pd.concat([mat, raw.loc[extra]])
    meta = load_metadata(qc_path, canonical_path, list(mat.columns))
    meta = attach_canonical_studies(meta, canonical_path=canonical_path,
                                    manifest_path=manifest_path)
    return EvidenceEngine(mat, meta, min_study_n=min_study_n)


def export_evidence_cards(out_dir: str | Path = OUT, top: int = 50,
                          engine: EvidenceEngine | None = None) -> dict:
    """Export the two T19 module top-N evidence-card tables."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if engine is None:
        engine = load_evidence_engine(
            extra_genes=[g for baits in MODULES.values() for _, g in baits]
        )
    files = {}
    stats = {}
    for module, baits in MODULES.items():
        pieces = []
        for label, gid in baits:
            cards = engine.top_cards(gid, top=top)
            cards = _add_bait_columns(cards, label, gid, module)
            pieces.append(cards)
            stats[f"{module}:{label}"] = {
                "n_rows": int(len(cards)),
                "n_ok": int((cards["missing_reason"] == "OK").sum()),
                "n_valid_studies_max": int(cards["n_valid_studies"].max()) if len(cards) else 0,
            }
        combined = pd.concat(pieces, ignore_index=True)
        if module.startswith("carotenoid"):
            fname = "lcye_psy1_rin_evidence_cards.csv"
        else:
            fname = "asat_evidence_cards.csv"
        combined.to_csv(out_dir / fname, index=False, encoding="utf-8-sig")
        files[module] = str(out_dir / fname)
    (out_dir / "evidence_cards_summary.json").write_text(
        json.dumps({"top": int(top), "files": files, "bait_stats": stats},
                   indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8")
    return {"files": files, "bait_stats": stats}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", default=str(OUT))
    ap.add_argument("--top", type=int, default=50)
    args = ap.parse_args(argv)
    t0 = time.time()
    res = export_evidence_cards(args.out_dir, top=args.top)
    for k, v in res["files"].items():
        print(f"wrote {v}")
    print(f"bait stats: {json.dumps(res['bait_stats'], ensure_ascii=False)}")
    print(f"runtime: {time.time() - t0:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
