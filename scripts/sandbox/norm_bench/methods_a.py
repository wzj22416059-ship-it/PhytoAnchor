"""Group A -- mathematically leakage-free, strictly single-sample methods.

Every method here transforms each sample using *only that sample's own genes*.
No cross-sample statistic is ever estimated, at fit time or transform time, so
``transform(X_test[:1]) == transform(X_test)[:1]`` must hold to machine
precision. These are the main-line candidates in ``PROJECT_STATE.md``.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import rankdata

from .base import CrossStudyNormalizer, IdentityMixin


class RawLog2TPM(IdentityMixin, CrossStudyNormalizer):
    """``log2(TPM + 1)`` -- the unnormalised baseline.

    Van et al. (2024) showed this frequently beats elaborate batch correction
    on highly heterogeneous multi-study collections.
    """

    name = "raw_log2_tpm"
    requires_test_batch = False
    requires_pairing = False

    def transform(self, X_test, meta_test=None):
        return np.log2(self._as_float(X_test) + 1.0)


class YuGene(IdentityMixin, CrossStudyNormalizer):
    """YuGene (2014): single-sample cumulative-expression proportion in [0, 1].

    Within one sample, genes are ordered by expression and the cumulative share
    of total expression is assigned back to the gene at that rank. This removes
    library-size and dynamic-range differences without ever looking at another
    sample.
    """

    name = "yugene"
    requires_test_batch = False
    requires_pairing = False

    def transform(self, X_test, meta_test=None):
        X = self._as_float(X_test)
        if np.any(X < 0):
            raise ValueError("YuGene expects non-negative expression values")
        out = np.empty_like(X)
        total = X.sum(axis=1, keepdims=True)
        total[total == 0] = 1.0
        for i in range(X.shape[0]):
            row = X[i]
            order = np.argsort(row, kind="stable")          # ascending
            cum = np.cumsum(row[order]) / total[i]
            out[i, order] = cum
        return out


class TSPRank(IdentityMixin, CrossStudyNormalizer):
    """Within-sample percentile rank -- the single-sample core of TSP.

    Top-Scoring Pairs compare relative ordering of gene *pairs*. A per-sample
    percentile rank is the per-gene, composable form of the same invariant: it
    keeps only the ordering inside the sample, which is invariant to any
    monotone library-wide rescaling.
    """

    name = "tsp_rank"
    requires_test_batch = False
    requires_pairing = False

    def transform(self, X_test, meta_test=None):
        X = self._as_float(X_test)
        n = X.shape[1]
        if n == 1:
            return np.full_like(X, 0.5)
        out = np.empty_like(X)
        denom = float(n - 1)
        for i in range(X.shape[0]):
            # Ties MUST share a rank. Real TPM matrices are 30-50 % exact zeros,
            # and a stable argsort would hand every zero a distinct, increasing
            # rank ordered by gene column index -- a purely artificial feature.
            # "average" is the standard mid-rank convention (as in scipy/rankdata).
            ranks = rankdata(X[i], method="average") - 1.0
            out[i] = ranks / denom
        return out


class UPCApprox(IdentityMixin, CrossStudyNormalizer):
    """Approximation to UPC / SCAN's single-sample activation probability.

    The real ``SCAN.UPC`` models probe-level GC content and length with a
    two-component (background vs. activated) mixture and needs probe annotation.
    Public gene-level matrices have no probe GC, so this class implements the
    *rank-scale* behaviour that UPC is used for: a per-sample monotone squash of
    centred log-expression into (0, 1).

    This is explicitly an APPROXIMATION -- see REPORT_NORM_SANDBOX.md. It is
    never presented as the published UPC.
    """

    name = "upc_approx"
    requires_test_batch = False
    requires_pairing = False

    def __init__(self, sharpness: float = 1.5) -> None:
        super().__init__(sharpness=sharpness)
        self.sharpness = sharpness

    def transform(self, X_test, meta_test=None):
        X = np.log2(self._as_float(X_test) + 1.0)
        med = np.median(X, axis=1, keepdims=True)
        mad = np.median(np.abs(X - med), axis=1, keepdims=True)
        mad[mad == 0] = 1.0
        z = (X - med) / (1.4826 * mad)
        return 1.0 / (1.0 + np.exp(-self.sharpness * z))


GROUP_A = {
    "raw_log2_tpm": RawLog2TPM,
    "yugene": YuGene,
    "tsp_rank": TSPRank,
    "upc_approx": UPCApprox,
}
