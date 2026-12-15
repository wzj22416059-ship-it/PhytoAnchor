"""AWS-260 / GSE151451 input helpers: ID mapping, CPM, and study weighting.

**T18 v2 note**: the red-team audit superseded the v1 plan of merging AWS-260
TPM and GSE151451-507 CPM into one global M2 matrix.  These helpers are retained
for I/O (loading the GSE counts and converting them to CPM) and for the v1
weighting bookkeeping; the T18 v2 analysis never builds or scores the merged
"Joint-767" M2 matrix.  GSE151451 is used only as an independent replication
set, with its ~4% dual-parent shared-read / breaker skin-tissue caveat.

The two matrices use different ID generations and different normalisation:

* AWS: ITAG4.0 transcripts (``Solyc04g012020.4.1``) reported as **TPM**;
* GSE151451: ITAG3.x genes (``Solyc04g012020.3``) reported as raw **ind-count**
  in 523 samples, of which 507 have >= 50,000 total reads.

We map both to the base ``Solyc\\d{2}g\\d{6}`` gene id, intersect (26,766 base
genes), convert GSE151451 counts to **CPM**, and never mix raw counts with TPM.
TPM and CPM are not interchangeable: TPM divides by transcript length, CPM does
not, so ranks across genes are *not* identical between cohorts.  Rank-based
methods (global Spearman, within-study Spearman) are invariant to per-gene
monotone rescaling inside one cohort, but joint rank comparisons still carry
this ITAG3.x-vs-ITAG4.0 / TPM-vs-CPM boundary and the report says so.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from scripts.sandbox.coexpr.coexpr_engine import (
    fisher_aggregate,
    pair_corr,
    rank_rows,
    standardize_rows,
    study_weight,
)

BASE_GENE_RE = re.compile(r"^(Solyc\d{2}g\d{6})")


def base_gene_id(value) -> str:
    """Strip any transcript/gene version suffix: ``Solyc04g012020.4.1`` -> base."""
    m = BASE_GENE_RE.match(str(value))
    return m.group(1) if m else str(value)


def _to_base_index(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    ids = [base_gene_id(i) for i in out.index]
    if len(set(ids)) != len(ids):
        raise ValueError("duplicate base gene ids after version stripping")
    out.index = pd.Index(ids, name="base_gene")
    return out


def load_aws_tpm(path: str | Path) -> pd.DataFrame:
    """AWS 260-sample TPM matrix keyed by base Solyc gene id."""
    df = pd.read_csv(path, sep="\t", index_col=0)
    return _to_base_index(df)


def load_gse151451_counts(path: str | Path, min_total_reads: float = 50_000,
                          ) -> tuple[pd.DataFrame, dict]:
    """GSE151451 raw counts filtered to high-depth samples, base-gene keyed.

    Returns ``(counts, depth_summary)`` where ``counts`` only holds the samples
    with total counts >= ``min_total_reads``.
    """
    df = pd.read_csv(path, sep="\t", index_col=0)
    totals = df.sum(axis=0).astype(float)
    keep = totals[totals >= float(min_total_reads)].index
    kept = df.loc[:, keep]
    depth = {
        "n_samples_total": int(df.shape[1]),
        "n_samples_kept": int(kept.shape[1]),
        "min_total_reads": float(min_total_reads),
        "kept_min": int(totals[keep].min()),
        "kept_median": float(totals[keep].median()),
        "kept_max": int(totals[keep].max()),
        "n_kept_ge_500k": int((totals[keep] >= 500_000).sum()),
        "n_kept_ge_1m": int((totals[keep] >= 1_000_000).sum()),
        "n_dropped_below_min": int((totals < float(min_total_reads)).sum()),
    }
    return _to_base_index(kept), depth


def counts_to_cpm(counts: pd.DataFrame) -> pd.DataFrame:
    """Per-sample counts per million (CPM). Columns must have positive totals."""
    totals = counts.sum(axis=0).astype(float)
    if (totals <= 0).any():
        raise ValueError("cannot CPM-normalise a sample with non-positive total")
    return counts.div(totals, axis=1) * 1e6


def harmonize_aws_gse(aws_tpm_path: str | Path, gse_counts_path: str | Path,
                      min_total_reads: float = 50_000) -> dict:
    """Load both cohorts, CPM-normalise GSE151451, intersect on base gene ids.

    Returns a dict with:
      aws   -- expressed gene-indexed TPM frames,
      gse   -- CPM frames,
      joint -- ``pd.concat([aws, gse], axis=1)``,
      depth -- GSE151451 read-depth summary,
      summary -- intersection sizes and NaN counts.
    """
    aws_all = load_aws_tpm(aws_tpm_path)
    gse_raw, depth = load_gse151451_counts(gse_counts_path, min_total_reads)
    gse_cpm = counts_to_cpm(gse_raw)
    inter = sorted(set(aws_all.index) & set(gse_cpm.index))
    if not inter:
        raise ValueError("AWS and GSE151451 have no base genes in common")
    aws = aws_all.loc[inter]
    gse = gse_cpm.loc[inter]
    joint = pd.concat([aws, gse], axis=1)
    summary = {
        "aws_genes_total": int(aws_all.shape[0]),
        "gse_genes_total": int(gse_cpm.shape[0]),
        "genes_intersection": int(len(inter)),
        "aws_samples": int(aws.shape[1]),
        "gse_samples": int(gse.shape[1]),
        "joint_samples": int(joint.shape[1]),
        "joint_cells": int(joint.size),
        "joint_nan_cells": int(np.isnan(joint.to_numpy(dtype=float)).sum()),
        "gse_cpm_column_sums": {
            "min": float(gse.sum(axis=0).min()),
            "max": float(gse.sum(axis=0).max()),
        },
        "gse_depth": depth,
    }
    return {"aws": aws, "gse": gse, "joint": joint, "depth": depth,
            "summary": summary}


def load_joint_metadata(aws_samples: list[str], gse_samples: list[str],
                        canonical_path: str | Path) -> pd.DataFrame:
    """Per-sample cohort/study/tissue labels for the 767-sample joint cohort.

    GSE151451 is one homogeneous breaker-pericarp BIL/IL study (all samples
    tissue=fruit, study='GSE151451'); organ labels for the 260 AWS samples come
    from the curated canonical table.
    """
    canon = pd.read_csv(canonical_path, low_memory=False)
    canon["gsm"] = canon["gsm"].astype(str)
    canon = canon.drop_duplicates("gsm").set_index("gsm")
    rows = []
    for s in aws_samples:
        s = str(s)
        rows.append({
            "sample_id": s, "cohort": "aws",
            "study": str(canon["gse"].get(s, "NA")),
            "tissue_v2": str(canon["tissue_v2"].get(s, "other/unknown")),
        })
    for s in gse_samples:
        rows.append({"sample_id": str(s), "cohort": "gse151451",
                     "study": "GSE151451", "tissue_v2": "fruit"})
    return pd.DataFrame(rows)


class WithinStudyModel:
    """Cached per-study rank-standardised matrices for Fisher-z aggregation.

    Precomputing each study's ``standardize_rows(rank_rows(X))`` once makes it
    cheap to reuse the same within-study Spearman correlations under several
    weighting schemes (linear_df / sqrt_df / capped_df) and for many bait genes.
    """

    def __init__(self, mat: pd.DataFrame, meta: pd.DataFrame,
                 min_n: int = 4, zero_var_mode: str = "nan_mask") -> None:
        if len(meta) != mat.shape[1]:
            raise ValueError("meta rows must align with mat columns")
        if zero_var_mode not in ("nan_mask", "legacy_zero_fill"):
            raise ValueError(f"unknown zero_var_mode {zero_var_mode!r}")
        X = mat.to_numpy(dtype=np.float64)
        studies = meta["study"].astype(str).to_numpy()
        self.zero_var_mode = zero_var_mode
        self.study_names: list[str] = []
        self.n_samples: list[int] = []
        self.Z: list[np.ndarray] = []
        self.valid: list[np.ndarray] = []
        for s in pd.unique(studies):
            idx = np.where(studies == s)[0]
            if len(idx) < min_n:
                continue
            Xs = X[:, idx]
            self.study_names.append(str(s))
            self.n_samples.append(int(len(idx)))
            self.Z.append(standardize_rows(rank_rows(Xs)))
            self.valid.append(np.ptp(Xs, axis=1) > 0)
        self.n_genes = int(X.shape[0])
        self.n_samples_used = int(sum(self.n_samples))
        self._min_studies = 2 if zero_var_mode == "nan_mask" else 1

    def info(self) -> dict:
        return {"n_studies": len(self.study_names),
                "n_samples_used": self.n_samples_used,
                "studies": self.study_names,
                "samples_per_study": self.n_samples}

    def study_weights(self, weighting: str = "linear_df") -> np.ndarray:
        return np.asarray([study_weight(n, weighting) for n in self.n_samples],
                          dtype=np.float64)

    def pair_rs(self, i_idx: np.ndarray, j_idx: np.ndarray) -> np.ndarray:
        """Per-study correlations, shape (n_studies, n_pairs)."""
        if not self.Z:
            return np.zeros((0, len(i_idx)), dtype=np.float64)
        out = []
        for Z, valid in zip(self.Z, self.valid):
            r = pair_corr(Z, i_idx, j_idx)
            if self.zero_var_mode == "nan_mask":
                r = np.where(valid[i_idx] & valid[j_idx], r, np.nan)
            out.append(r)
        return np.vstack(out)

    def aggregate(self, rs: np.ndarray, weighting: str = "linear_df") -> np.ndarray:
        return fisher_aggregate(rs, self.study_weights(weighting),
                                min_studies=self._min_studies)

    def pair_r(self, i_idx: np.ndarray, j_idx: np.ndarray,
               weighting: str = "linear_df") -> np.ndarray:
        return self.aggregate(self.pair_rs(i_idx, j_idx), weighting)

    def pair_r_multi(self, i_idx: np.ndarray, j_idx: np.ndarray,
                     schemes: tuple[str, ...] = ("linear_df", "sqrt_df",
                                                 "capped_df")) -> dict:
        rs = self.pair_rs(i_idx, j_idx)
        return {w: self.aggregate(rs, w) for w in schemes}

    def bait_corr_multi(self, bait_idx: np.ndarray,
                        schemes: tuple[str, ...] = ("linear_df", "sqrt_df",
                                                    "capped_df")) -> dict:
        """Correlation of each bait gene with every gene, per weighting scheme.

        Returns ``{scheme: (n_baits, n_genes)}``.
        """
        if not self.Z:
            return {w: np.full((len(bait_idx), self.n_genes), np.nan)
                    for w in schemes}
        # (S, n_baits, n_genes), with zero-variance masks where requested
        stacked = []
        for Z, valid in zip(self.Z, self.valid):
            r = Z[bait_idx] @ Z.T
            if self.zero_var_mode == "nan_mask":
                r = np.where(valid[bait_idx][:, None] & valid[None, :], r, np.nan)
            stacked.append(r)
        stacked = np.stack(stacked)
        flat = stacked.reshape(len(self.Z), -1)
        out = {}
        for w in schemes:
            agg = fisher_aggregate(flat, self.study_weights(w),
                                   min_studies=self._min_studies)
            out[w] = agg.reshape(len(bait_idx), self.n_genes)
        return out

    def bait_corr(self, bait_idx: np.ndarray,
                  weighting: str = "linear_df") -> np.ndarray:
        return self.bait_corr_multi(bait_idx, (weighting,))[weighting]


def weight_share_summary(model: WithinStudyModel,
                         schemes: tuple[str, ...] = ("linear_df", "sqrt_df",
                                                     "capped_df"),
                         mega_study: str = "GSE151451") -> dict:
    """How much of the total Fisher-z weight each study and scheme carries."""
    out = {}
    for w in schemes:
        ws = model.study_weights(w)
        total = float(ws.sum())
        if total <= 0:
            continue
        mega = [i for i, s in enumerate(model.study_names) if s == mega_study]
        mega_share = float(ws[mega[0]] / total) if mega else None
        out[w] = {
            "total_weight": round(total, 3),
            "mega_study": mega_study,
            "mega_study_n": (model.n_samples[mega[0]] if mega else None),
            "mega_study_weight": round(float(ws[mega[0]]), 3) if mega else None,
            "mega_study_share": round(mega_share, 4) if mega_share is not None else None,
            "n_studies": len(model.study_names),
            "max_study_share": round(float(ws.max() / total), 4),
        }
    return out
