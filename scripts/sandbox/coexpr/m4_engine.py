"""M4 co-expression hybrids for T17: close the T15 sensitivity-specificity gap.

T15 established a tradeoff on the real 260-sample matrix:

* ``M3`` (within-study Fisher-z) cut technical-artifact edges 4.3x
  (36.5% -> 8.5%) but lost ~1.4% GO pathway AUROC versus global ``M2``;
* pure global estimators (``M1``/``M2``) keep cross-organ signal but let
  protocol/organelle/study artefacts into the top edges.

Three principled attacks on that tradeoff:

``M4a_tech_residual``
    Regress ONLY the measured technical covariates (library protocol,
    chloroplast read fraction, rRNA read fraction, salmon mapping rate, fastp
    GC content) out of ``log2(TPM+1)``, keeping every study's and organ's
    biological variance in the residual, then take global Spearman correlation.
``M4b_dual_consensus``
    Weighted Fisher-z consensus of global Spearman (``M2``) and within-study
    ``M3``:  ``z = w*z(M2) + (1-w)*z(M3)``.  ``w=0.5`` is the default; the grid
    w in {0.25, 0.5, 0.75} is exposed for Pareto inspection.
``M4c_organ_stratified_m3``
    ``M3`` computed strictly within a single organ's samples (``leaf`` or
    ``fruit``), with studies needing at least ``min_study_n`` samples of that
    organ.  Logs the exact study and sample counts used.

All functions are deterministic: no RNG, no dictionary-order effects beyond
pandas stable aggregation.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from scripts.sandbox.coexpr.coexpr_engine import (
    R_CLIP,
    fisher_aggregate,
    pair_corr,
    rank_rows,
    standardize_rows,
)

#: measured technical covariates named by T17 (protocol handled separately).
TECH_NUMERIC = (
    "chloroplast_read_frac",
    "rrna_read_frac",
    "salmon_percent_mapped",
    "fastp_gc_content",
)
PROTOCOL_COL = "inferred_protocol_task1"
ORGAN_COL = "tissue_v2"

# ---------------------------------------------------------------------------
# Candidate-default API (T18; v2 audit-revised wording)
# ---------------------------------------------------------------------------
#: T18: ``M4b w50`` is the candidate default primary co-expression mode.  It is
#: NOT proven optimal: T18 v2 evaluates it at matched K and against the
#: independent GSE151451 replicate, where external transfer is weak.
DEFAULT_COEXPR_MODE = "m4b_w50"
#: Kept for when strict low-artifact behaviour is preferred over sensitivity.
STRICT_LOW_ARTIFACT_MODE = "m4b_w25"
#: Weight on the global-Spearman (M2) component of the M4b consensus.
MODE_WEIGHTS = {"m4b_w25": 0.25, "m4b_w50": 0.50, "m4b_w75": 0.75}
#: Candidate study weighting from the v1 weighting experiment.  The T18 v2
#: audit reports all comparisons with ``linear_df`` (the T15/T17 default).
DEFAULT_STUDY_WEIGHTING = "sqrt_df"


def m4b_from_parts(r_m2, r_m3, mode: str = DEFAULT_COEXPR_MODE):
    """Combine M2 and M3 pair correlations under a named consensus mode."""
    if mode not in MODE_WEIGHTS:
        raise ValueError(f"unknown co-expression mode {mode!r}; "
                         f"expected one of {sorted(MODE_WEIGHTS)}")
    return combine_fisher(r_m2, r_m3, MODE_WEIGHTS[mode])


def _num(meta: pd.DataFrame, col: str) -> np.ndarray:
    """Numeric covariate with median fill and standardisation."""
    v = pd.to_numeric(meta[col], errors="coerce").to_numpy(dtype=np.float64)
    if not np.all(np.isfinite(v)):
        med = float(np.nanmedian(v)) if np.isfinite(v).any() else 0.0
        v = np.where(np.isfinite(v), v, med)
    mu, sd = float(v.mean()), float(v.std())
    return (v - mu) / (sd if sd > 0 else 1.0)


def tech_design(meta: pd.DataFrame) -> np.ndarray:
    """Design matrix: intercept + protocol dummies + four numeric covariates.

    Explicitly does NOT include study or organ -- those are biology we want to
    preserve.  (A study dummy design was deliberately rejected here; T15's
    ``residualize_technical(..., include_study=True)`` serves only as the
    independent partial-correlation reference for the artefact metric.)
    """
    cols = [np.ones(len(meta), dtype=np.float64)]
    proto = pd.get_dummies(meta[PROTOCOL_COL].astype(str), drop_first=True)
    if proto.shape[1]:
        cols.extend(np.asarray(proto, dtype=np.float64).T)
    for c in TECH_NUMERIC:
        cols.append(_num(meta, c))
    return np.column_stack(cols)


def residualize_tech(mat: pd.DataFrame, meta: pd.DataFrame) -> np.ndarray:
    """Remove only measured technical covariates from ``log2(TPM+1)``.

    Returns a samples x genes residual matrix.
    """
    if len(meta) != mat.shape[1]:
        raise ValueError("meta rows must align with mat columns")
    X = np.log2(mat.to_numpy(dtype=np.float64) + 1.0)      # genes x samples
    D = tech_design(meta)                                  # samples x k
    beta, *_ = np.linalg.lstsq(D, X.T, rcond=None)         # k x genes
    return X.T - D @ beta                                  # samples x genes


def m4a_standardized(mat: pd.DataFrame, meta: pd.DataFrame) -> np.ndarray:
    """Row-standardised ranks of the tech residualised log2 matrix.

    Dot products between rows of the returned (genes x samples) array are
    exactly the global Spearman correlations of the residualised expression.
    """
    res = residualize_tech(mat, meta)                      # samples x genes
    return standardize_rows(rank_rows(res.T))              # genes x samples


def combine_fisher(r_a: np.ndarray, r_b: np.ndarray, weight: float = 0.5) -> np.ndarray:
    """Weighted Fisher-z consensus ``tanh(w*z_a + (1-w)*z_b)``, clipped."""
    a = np.arctanh(np.clip(np.asarray(r_a, dtype=np.float64), -R_CLIP, R_CLIP))
    b = np.arctanh(np.clip(np.asarray(r_b, dtype=np.float64), -R_CLIP, R_CLIP))
    return np.tanh(weight * a + (1.0 - weight) * b)


def combine_rank_consensus(r_a: np.ndarray, r_b: np.ndarray) -> np.ndarray:
    """Min of the two percentile ranks (1 = strongest) -- a conservative vote.

    Both arguments are scores where larger = stronger edge.  Returned score is in
    (0, 1]; only its ordering is meaningful.
    """
    def pct(x: np.ndarray) -> np.ndarray:
        x = np.asarray(x, dtype=np.float64)
        out = np.full(len(x), np.nan)
        ok = np.isfinite(x)
        if ok.any():
            order = np.argsort(-x[ok], kind="stable")
            ranks = np.empty(ok.sum(), dtype=np.float64)
            ranks[order] = np.arange(1, ok.sum() + 1)
            out[ok] = 1.0 - (ranks - 1.0) / max(1, ok.sum() - 1)
        return out

    return np.minimum(pct(r_a), pct(r_b))


class WithinOrganM3:
    """Within-study Fisher-z computed on one organ's samples only.

    Each qualifying study contributes its within-study Spearman correlation,
    weighted by ``n - 3``.  Studies with fewer than ``min_study_n`` samples of
    the organ are skipped.
    """

    def __init__(self, mat: pd.DataFrame, meta: pd.DataFrame, organ: str,
                 min_study_n: int = 4) -> None:
        if ORGAN_COL not in meta.columns:
            raise ValueError(f"meta lacks {ORGAN_COL!r}; load_metadata provides it")
        if len(meta) != mat.shape[1]:
            raise ValueError("meta rows must align with mat columns")
        self.organ = str(organ)
        self.min_study_n = int(min_study_n)
        self.n_samples = 0
        self.n_studies = 0
        self.studies: list[str] = []
        self._z: list[np.ndarray] = []
        self._w: list[float] = []

        X = mat.to_numpy(dtype=np.float64)
        studies = meta["study"].astype(str).to_numpy()
        keep = meta[ORGAN_COL].astype(str).to_numpy() == self.organ
        for s in pd.unique(studies):
            idx = np.where((studies == s) & keep)[0]
            if len(idx) < self.min_study_n:
                continue
            Z = standardize_rows(rank_rows(X[:, idx]))     # genes x n_s
            self._z.append(Z)
            self._w.append(float(len(idx) - 3))
            self.studies.append(str(s))
            self.n_samples += len(idx)
            self.n_studies += 1

    def pair_corr(self, i_idx: np.ndarray, j_idx: np.ndarray) -> np.ndarray:
        if not self._z:
            return np.full(len(i_idx), np.nan, dtype=np.float64)
        rs = np.vstack([pair_corr(Z, i_idx, j_idx) for Z in self._z])
        return fisher_aggregate(rs, np.asarray(self._w, dtype=np.float64))

    def info(self) -> dict:
        return {"organ": self.organ, "n_studies": self.n_studies,
                "n_samples": self.n_samples, "studies": list(self.studies)}
