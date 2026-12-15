"""Batch-resistant cross-study co-expression engine (T15).

The question this module answers: given a matrix pooled from dozens of public
tomato studies, which way of estimating gene-gene correlation recovers real
biology instead of study / protocol / organelle artefacts?

Four estimators, all returning correlations for an *explicit* list of gene pairs
so that nothing ever materialises a full genes x genes matrix unless asked to:

``M0_naive_tpm_pearson``
    Pearson on raw TPM across all samples. This is what a legacy workflow does
    when it pastes every public column into one Excel sheet.
``M1_log2_pearson``
    Pearson on ``log2(TPM + 1)``.
``M2_global_spearman``
    Spearman across all samples (rank-transform each gene, then Pearson).
``M3_phytoanchor_within_study_meta``
    Spearman computed **strictly inside each study** with at least ``min_n``
    samples, then aggregated across studies by sample-size-weighted Fisher-z.
    A study-level mean shift or platform rescaling cannot enter the estimate,
    because no pair of samples from different studies is ever compared.
``M3b_protocol_clean``
    ``M3`` restricted to one library protocol (default ``polyA_likely``), which
    additionally removes polyA-vs-rRNA-depleted composition differences.

Everything here is deterministic: no RNG, no iteration order dependence.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]

#: ITAG4.0 gene ids look like ``Solyc12g006330``; transcripts add version
#: suffixes of arbitrary depth (``.4.1``, ``.5.1.1``), so anchor on the prefix.
GENE_RE = re.compile(r"^(Solyc\d{2}g\d{6})")

#: Fisher-z is undefined at |r| = 1; clip just inside.
R_CLIP = 0.9999

METHOD_NAMES = (
    "M0_naive_tpm_pearson",
    "M1_log2_pearson",
    "M2_global_spearman",
    "M3_phytoanchor_within_study_meta",
    "M3b_protocol_clean",
)


# ---------------------------------------------------------------------------
# identifiers and matrices
# ---------------------------------------------------------------------------
def gene_of(transcript_id: str) -> str:
    """``Solyc09g010800.5.1.1`` -> ``Solyc09g010800``."""
    m = GENE_RE.match(str(transcript_id))
    return m.group(1) if m else str(transcript_id)


def load_expression(path: str | Path) -> pd.DataFrame:
    """Load a genes x samples TPM matrix and collapse transcripts to genes.

    Multiple transcripts of one gene are summed, which is the standard
    gene-level aggregation for co-expression work.
    """
    df = pd.read_csv(path, sep="\t", index_col=0)
    genes = [gene_of(i) for i in df.index]
    out = df.groupby(genes).sum()
    out.index.name = "gene_id"
    return out


def filter_expressed(mat: pd.DataFrame, min_tpm: float = 1.0,
                     min_samples: int = 10) -> pd.DataFrame:
    """Keep genes with ``TPM >= min_tpm`` in at least ``min_samples`` samples.

    Co-expression on genes that are zero almost everywhere is dominated by
    detection-rate artefacts rather than shared regulation.
    """
    keep = (mat >= min_tpm).sum(axis=1) >= min_samples
    return mat.loc[keep]


def load_metadata(qc_path: str | Path, canonical_path: str | Path,
                  samples: list[str]) -> pd.DataFrame:
    """Per-sample technical + biological annotations, ordered as ``samples``.

    ``study`` and ``tissue`` come from the curated canonical table; protocol and
    organelle fractions come from the run's QC fingerprints.
    """
    qc = pd.read_csv(qc_path)
    canon = pd.read_csv(canonical_path, low_memory=False)
    canon["gsm"] = canon["gsm"].astype(str)
    canon = canon.drop_duplicates("gsm").set_index("gsm")

    meta = pd.DataFrame(index=pd.Index(samples, name="gsm"))
    meta["study"] = [canon["gse"].get(s, "NA") for s in samples]
    meta["tissue"] = [canon["tissue"].get(s, "other/unknown") for s in samples]
    # curated organ label (has fruit, where the coarse ``tissue`` column did not)
    if "tissue_v2" in canon.columns:
        meta["tissue_v2"] = [canon["tissue_v2"].get(s, "other/unknown") for s in samples]
    else:
        meta["tissue_v2"] = meta["tissue"]
    qci = qc.drop_duplicates("gsm").set_index(qc["gsm"].astype(str))
    for col in ("inferred_protocol_task1", "chloroplast_read_frac",
                "rrna_read_frac", "salmon_percent_mapped", "fastp_after_reads",
                "fastp_gc_content"):
        meta[col] = [qci[col].get(s, np.nan) for s in samples]
    return meta


# ---------------------------------------------------------------------------
# correlation primitives
# ---------------------------------------------------------------------------
def standardize_rows(A: np.ndarray) -> np.ndarray:
    """Centre each row and scale to unit L2 norm.

    Then ``Z[i] @ Z[j]`` *is* the Pearson correlation of rows i and j, which
    makes pair-wise lookups a dot product instead of a full matrix multiply.
    Zero-variance rows become all-zero and therefore correlate 0 with anything.
    """
    A = np.asarray(A, dtype=np.float64)
    A = A - A.mean(axis=1, keepdims=True)
    norm = np.sqrt((A * A).sum(axis=1, keepdims=True))
    norm[norm == 0.0] = np.inf
    return A / norm


def rank_rows(A: np.ndarray) -> np.ndarray:
    """Average-rank each row independently (Spearman's first step).

    Ties share their mid-rank: TPM matrices are 20-40 % exact zeros, and giving
    each zero a distinct ordinal rank would manufacture a correlation with
    library depth.
    """
    df = pd.DataFrame(np.asarray(A, dtype=np.float64))
    return df.rank(axis=1, method="average").to_numpy(dtype=np.float64)


def pair_corr(Z: np.ndarray, i_idx: np.ndarray, j_idx: np.ndarray) -> np.ndarray:
    """Correlation for each (i, j) pair, given row-standardised ``Z``."""
    if len(i_idx) == 0:
        return np.zeros(0, dtype=np.float64)
    return (Z[i_idx] * Z[j_idx]).sum(axis=1)


def fisher_aggregate(rs: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Weighted mean of ``atanh(r)`` back-transformed to r.

    ``rs`` is (n_studies, n_pairs); studies whose weight is 0 contribute
    nothing. Pairs with no contributing study come back as NaN.
    """
    if rs.size == 0:
        return np.full(rs.shape[1] if rs.ndim == 2 else 0, np.nan)
    w = weights[:, None]
    ok = np.isfinite(rs) & (w > 0)
    wsum = np.where(ok, w, 0.0).sum(axis=0)
    z = np.where(ok, np.arctanh(np.clip(rs, -R_CLIP, R_CLIP)) * w, 0.0).sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(wsum > 0, np.tanh(z / wsum), np.nan)
    return out


# ---------------------------------------------------------------------------
# the five estimators
# ---------------------------------------------------------------------------
@dataclass
class CoexprResult:
    """Correlation values for one method over one pair list."""

    method: str
    r: np.ndarray
    n_studies_used: int = 0
    extra: dict = field(default_factory=dict)


def corr_global(mat: pd.DataFrame, i_idx: np.ndarray, j_idx: np.ndarray,
                scale: str = "raw") -> np.ndarray:
    """Pearson on raw TPM, on log2(TPM+1), or Spearman (``scale='rank'``)."""
    X = mat.to_numpy(dtype=np.float64)
    if scale == "log2":
        X = np.log2(X + 1.0)
    elif scale == "rank":
        X = rank_rows(X)
    elif scale != "raw":
        raise ValueError(f"unknown scale {scale!r}")
    return pair_corr(standardize_rows(X), i_idx, j_idx)


def corr_within_study(mat: pd.DataFrame, meta: pd.DataFrame,
                      i_idx: np.ndarray, j_idx: np.ndarray,
                      min_n: int = 4, protocol: str | None = None,
                      rank_within: bool = True) -> tuple[np.ndarray, int]:
    """Per-study correlation, aggregated by sample-size-weighted Fisher-z.

    ``protocol`` restricts every study to samples of that library protocol.
    Returns ``(r, n_studies_used)``.
    """
    X_all = mat.to_numpy(dtype=np.float64)
    studies = meta["study"].to_numpy()
    keep_mask = np.ones(len(studies), dtype=bool)
    if protocol is not None:
        keep_mask = (meta["inferred_protocol_task1"].astype(str) == protocol).to_numpy()

    rs, ws, used = [], [], 0
    for s in pd.unique(studies):
        idx = np.where((studies == s) & keep_mask)[0]
        n = len(idx)
        if n < min_n:
            continue
        Xs = X_all[:, idx]
        if rank_within:
            Xs = rank_rows(Xs)
        r = pair_corr(standardize_rows(Xs), i_idx, j_idx)
        rs.append(r)
        ws.append(float(n - 3))          # Fisher-z variance weight
        used += 1
    if not rs:
        return np.full(len(i_idx), np.nan), 0
    return fisher_aggregate(np.vstack(rs), np.asarray(ws)), used


def compute_method(method: str, mat: pd.DataFrame, meta: pd.DataFrame,
                   i_idx: np.ndarray, j_idx: np.ndarray,
                   min_study_n: int = 4,
                   protocol: str = "polyA_likely") -> CoexprResult:
    """Dispatch one of :data:`METHOD_NAMES`."""
    if method == "M0_naive_tpm_pearson":
        return CoexprResult(method, corr_global(mat, i_idx, j_idx, "raw"))
    if method == "M1_log2_pearson":
        return CoexprResult(method, corr_global(mat, i_idx, j_idx, "log2"))
    if method == "M2_global_spearman":
        return CoexprResult(method, corr_global(mat, i_idx, j_idx, "rank"))
    if method == "M3_phytoanchor_within_study_meta":
        r, used = corr_within_study(mat, meta, i_idx, j_idx, min_study_n)
        return CoexprResult(method, r, n_studies_used=used)
    if method == "M3b_protocol_clean":
        r, used = corr_within_study(mat, meta, i_idx, j_idx, min_study_n,
                                    protocol=protocol)
        return CoexprResult(method, r, n_studies_used=used,
                            extra={"protocol": protocol})
    raise ValueError(f"unknown method {method!r}")


# ---------------------------------------------------------------------------
# metrics
# ---------------------------------------------------------------------------
def auroc(positive: np.ndarray, negative: np.ndarray) -> float:
    """P(score of a positive > score of a negative), ties counted as 0.5."""
    from scipy.stats import mannwhitneyu

    p = np.asarray(positive, dtype=float)
    n = np.asarray(negative, dtype=float)
    p = p[np.isfinite(p)]
    n = n[np.isfinite(n)]
    if p.size == 0 or n.size == 0:
        return float("nan")
    u = mannwhitneyu(p, n, alternative="greater").statistic
    return float(u / (p.size * n.size))


def rank_of(scores: np.ndarray, targets: list[int]) -> tuple[np.ndarray, np.ndarray]:
    """Descending ranks (1 = highest) of ``targets`` inside ``scores``.

    NaN scores are pushed to the bottom rather than dropped, so a gene with no
    estimate never looks like a top hit.
    """
    s = np.asarray(scores, dtype=float)
    order = np.argsort(-np.nan_to_num(s, nan=-np.inf), kind="stable")
    rank = np.empty(len(s), dtype=int)
    rank[order] = np.arange(1, len(s) + 1)
    t = np.asarray(targets, dtype=int)
    return rank[t], rank


def auroc_from_ranks(ranks: np.ndarray, n_total: int) -> float:
    """AUROC of a ranked retrieval with ``k = len(ranks)`` positives out of N."""
    k = len(ranks)
    if k == 0 or n_total <= k:
        return float("nan")
    mean_rank = float(np.mean(ranks))
    return float(1.0 - (mean_rank - (k + 1) / 2.0) / (n_total - k))


def mutual_rank(ranks: np.ndarray) -> float:
    """Mean rank of the module partners (lower is better)."""
    return float(np.mean(ranks)) if len(ranks) else float("nan")


def percentile_from_rank(rank: float, n_total: int) -> float:
    """Top-percentile position: 1.0 = rank 1 of N."""
    return float(1.0 - (rank - 1.0) / max(1, n_total - 1))


# ---------------------------------------------------------------------------
# technical-artefact attenuation
# ---------------------------------------------------------------------------
def residualize_technical(mat: pd.DataFrame, meta: pd.DataFrame,
                          include_study: bool = True) -> np.ndarray:
    """Regress out protocol, organelle fractions and (optionally) study.

    Returns a genes x samples matrix of residuals. Correlations computed on it
    are *partial* correlations given the technical covariates, so comparing a
    raw edge against its residual counterpart measures how much of that edge was
    technical.
    """
    X = mat.to_numpy(dtype=np.float64)
    X = np.log2(X + 1.0)
    cols = [np.ones(len(meta))]                      # intercept
    protocol = (meta["inferred_protocol_task1"].astype(str) == "polyA_likely")
    cols.append(protocol.to_numpy(dtype=float))
    for c in ("chloroplast_read_frac", "rrna_read_frac"):
        v = pd.to_numeric(meta[c], errors="coerce").to_numpy(dtype=float)
        v = np.where(np.isfinite(v), v, np.nanmedian(v) if np.isfinite(v).any() else 0.0)
        cols.append(v)
    if include_study:
        dummies = pd.get_dummies(meta["study"].astype(str), drop_first=True)
        cols.extend(dummies.to_numpy(dtype=float).T)
    D = np.column_stack(cols)
    # least squares via normal equations with a tiny ridge for rank deficiency
    G = D.T @ D
    G = G + np.eye(G.shape[0]) * 1e-8 * max(1.0, float(np.trace(G)) / G.shape[0])
    beta = np.linalg.solve(G, D.T @ X.T)             # (p, genes)
    return (X.T - D @ beta).T


def edge_attenuation(r_raw: np.ndarray, r_partial: np.ndarray) -> np.ndarray:
    """``1 - |partial| / |raw|``; 1.0 means the edge vanished, 0 means intact."""
    raw = np.abs(np.asarray(r_raw, dtype=float))
    part = np.abs(np.asarray(r_partial, dtype=float))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(raw > 0, 1.0 - part / raw, np.nan)


def top_edge_pairs(r_matrix: np.ndarray, top_k: int = 1000) -> tuple[np.ndarray, np.ndarray]:
    """Indices of the ``top_k`` strongest |r| pairs above the diagonal."""
    n = r_matrix.shape[0]
    iu = np.triu_indices(n, k=1)
    vals = np.abs(r_matrix[iu])
    vals = np.where(np.isfinite(vals), vals, -np.inf)
    if top_k >= vals.size:
        sel = np.argsort(-vals, kind="stable")
    else:
        part = np.argpartition(-vals, top_k)[:top_k]
        sel = part[np.argsort(-vals[part], kind="stable")]
    return iu[0][sel], iu[1][sel]


def full_pair_matrix(mat: pd.DataFrame, method: str, meta: pd.DataFrame,
                     min_study_n: int = 4,
                     protocol: str = "polyA_likely") -> np.ndarray:
    """Complete genes x genes correlation matrix for a method (small subsets only).

    Used solely for the top-edge artefact analysis on a few thousand genes;
    the pair-list API above is what the benchmarks use.
    """
    X = mat.to_numpy(dtype=np.float64)
    if method == "M0_naive_tpm_pearson":
        Z = standardize_rows(X)
        return Z @ Z.T
    if method == "M1_log2_pearson":
        Z = standardize_rows(np.log2(X + 1.0))
        return Z @ Z.T
    if method == "M2_global_spearman":
        Z = standardize_rows(rank_rows(X))
        return Z @ Z.T
    if method in ("M3_phytoanchor_within_study_meta", "M3b_protocol_clean"):
        studies = meta["study"].to_numpy()
        mask = np.ones(len(studies), dtype=bool)
        if method == "M3b_protocol_clean":
            mask = (meta["inferred_protocol_task1"].astype(str) == protocol).to_numpy()
        acc = np.zeros((X.shape[0], X.shape[0]), dtype=np.float64)
        wsum = np.zeros((X.shape[0], X.shape[0]), dtype=np.float64)
        for s in pd.unique(studies):
            idx = np.where((studies == s) & mask)[0]
            if len(idx) < min_study_n:
                continue
            Z = standardize_rows(rank_rows(X[:, idx]))
            r = Z @ Z.T
            w = float(len(idx) - 3)
            acc += np.arctanh(np.clip(r, -R_CLIP, R_CLIP)) * w
            wsum += w
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(wsum > 0, np.tanh(acc / wsum), np.nan)
    raise ValueError(f"unknown method {method!r}")
