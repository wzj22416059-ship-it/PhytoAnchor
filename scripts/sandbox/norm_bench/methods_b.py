"""Group B -- cross-study alignment baselines used as degradation stress tests.

These are the methods that ``PROJECT_STATE.md`` demotes to pressure tests: they
either need the whole test batch (so ``n = 1`` inference is impossible) or they
assume the test distribution should resemble the training distribution, which
under a study x genotype confound means erasing the biology we want to keep.

``pxn_paired`` / ``pxn_nopair`` are declared here for interface completeness but
raise :class:`MethodUnavailable`: PXN needs samples measured in more than one
study, and this benchmark cohort has zero shared samples. Part A established
that; faking a run would produce a meaningless number.

**Scale convention (v2):** every group B method converts its input with
``log2(X + 1)`` before fitting or transforming. TPM is heavy-tailed -- a handful
of very highly expressed genes otherwise dominate mean/variance estimates and the
RUVg SVD, which would make the comparison against the log-space group A methods
unfair. Group A already works in log space (``raw_log2_tpm``, ``upc_approx``) or
in a rank space (``yugene``, ``tsp_rank``).
"""

from __future__ import annotations

import numpy as np

from .base import CrossStudyNormalizer


class MethodUnavailable(RuntimeError):
    """Raised when a method's structural preconditions are not met by the data."""


# --------------------------------------------------------------------- QN
class QNTarget(CrossStudyNormalizer):
    """Quantile-normalise every sample onto the *frozen* training distribution.

    Target quantiles come from training only; each sample is then mapped onto
    them independently, so this method is single-sample invariant.
    """

    name = "qn_target"
    requires_test_batch = False
    requires_pairing = False

    def __init__(self, n_quantiles: int = 1001) -> None:
        super().__init__(n_quantiles=n_quantiles)
        self.n_quantiles = n_quantiles

    def fit(self, X_train, meta_train):
        X = self._log2p1(X_train)
        self.n_genes_ = X.shape[1]
        self.target_ = np.quantile(X.ravel(), np.linspace(0, 1, self.n_quantiles))
        self.params_ = {"target_quantiles": self.target_.copy()}
        return self

    def transform(self, X_test, meta_test=None):
        X = self._log2p1(X_test)
        self._check_genes(X, self.n_genes_)
        out = np.empty_like(X)
        n = X.shape[1]
        positions = np.linspace(0, 1, n)
        mapped = np.interp(positions, np.linspace(0, 1, self.n_quantiles), self.target_)
        for i in range(X.shape[0]):
            order = np.argsort(X[i], kind="stable")
            out[i, order] = mapped
        return out


# -------------------------------------------------------------------- TDM
class TDM(CrossStudyNormalizer):
    """Training Distribution Matching (2016): rescale the whole test queue.

    Maps the test queue's ``(min, Q1, Q3, max)`` anchors onto the training
    queue's anchors with a **piecewise-linear monotone** transform. Using an
    interpolation rather than a clip keeps the transform strictly monotone, so
    it cannot collapse distinct expression values into ties.

    Requires the full test batch -- a single sample carries no IQR.
    """

    name = "tdm"
    requires_test_batch = True
    requires_pairing = False

    def fit(self, X_train, meta_train):
        X = self._log2p1(X_train)
        self.n_genes_ = X.shape[1]
        q1, q3 = np.quantile(X, [0.25, 0.75])
        self.train_anchors_ = np.array([X.min(), q1, q3, X.max()], dtype=float)
        # guard against a degenerate training range
        for i in range(1, 4):
            if self.train_anchors_[i] <= self.train_anchors_[i - 1]:
                self.train_anchors_[i] = self.train_anchors_[i - 1] + 1e-6
        self.params_ = {"train_anchors": self.train_anchors_.copy()}
        return self

    def transform(self, X_test, meta_test=None):
        X = self._log2p1(X_test)
        self._check_genes(X, self.n_genes_)
        q1, q3 = np.quantile(X, [0.25, 0.75])
        test_anchors = np.array([X.min(), q1, q3, X.max()], dtype=float)
        for i in range(1, 4):
            if test_anchors[i] <= test_anchors[i - 1]:
                test_anchors[i] = test_anchors[i - 1] + 1e-6
        return np.interp(X, test_anchors, self.train_anchors_)


# ------------------------------------------------------------------- FSQN
class FSQN(CrossStudyNormalizer):
    """Frozen per-feature quantile matching (2018).

    Each gene's test-batch distribution is warped onto that gene's training
    distribution. Needs the test batch, and by construction forces the test set
    to look like the training set.
    """

    name = "fsqn"
    requires_test_batch = True
    requires_pairing = False

    def __init__(self, n_quantiles: int = 101) -> None:
        super().__init__(n_quantiles=n_quantiles)
        self.n_quantiles = n_quantiles

    def fit(self, X_train, meta_train):
        X = self._log2p1(X_train)
        self.n_genes_ = X.shape[1]
        qs = np.linspace(0, 1, self.n_quantiles)
        self.gene_quantiles_ = np.quantile(X, qs, axis=0)      # (nq, p)
        self.params_ = {"n_quantiles": self.n_quantiles}
        return self

    def transform(self, X_test, meta_test=None):
        X = self._log2p1(X_test)
        self._check_genes(X, self.n_genes_)
        n, p = X.shape
        out = np.empty_like(X)
        qs = np.linspace(0, 1, self.n_quantiles)
        for g in range(p):
            col = X[:, g]
            order = np.argsort(col, kind="stable")
            pos = (np.arange(n) + 0.5) / n                    # empirical CDF of test
            mapped = np.interp(pos, qs, self.gene_quantiles_[:, g])
            out[order, g] = mapped
        return out


# ------------------------------------------------------------ ComBat addon
class ComBatAddon(CrossStudyNormalizer):
    """Frozen empirical-Bayes 'addon' standardisation with no biological ``mod``.

    With no ``mod`` this reduces to matching each gene's test-batch mean and SD
    to the training mean and SD. That is precisely the mechanism the literature
    warns about: under a study x genotype confound the batch offset *is* part of
    the biological signal, so removing it erases genotype differences.
    """

    name = "combat_addon"
    requires_test_batch = True
    requires_pairing = False

    def fit(self, X_train, meta_train):
        X = self._log2p1(X_train)
        self.n_genes_ = X.shape[1]
        self.mean_ = X.mean(axis=0)
        sd = X.std(axis=0, ddof=1)
        sd[sd == 0] = 1.0
        self.sd_ = sd
        self.params_ = {"mean": self.mean_.copy(), "sd": self.sd_.copy()}
        return self

    def transform(self, X_test, meta_test=None):
        X = self._log2p1(X_test)
        self._check_genes(X, self.n_genes_)
        mu = X.mean(axis=0)
        sd = X.std(axis=0, ddof=1) if X.shape[0] > 1 else np.ones_like(mu)
        sd[sd == 0] = 1.0
        z = (X - mu) / sd
        return z * self.sd_ + self.mean_


# ------------------------------------------------------------------ RUVg
class RUVgSEG(CrossStudyNormalizer):
    """Frozen-projection RUVg on a stable-gene (SEG-style) control set.

    ``fit`` picks the most study-stable genes from training, takes the leading
    singular vectors of their centred matrix as gene loadings, and regresses all
    genes on the resulting sample scores. ``transform`` estimates one sample's
    factor scores from its *own* control genes and subtracts the projected
    unwanted variation -- so it is single-sample invariant, and it never needs
    the target labels.

    Implemented in numpy (SVD of the control genes), which is RUVg's core step;
    an R cross-check is available via ``scripts/sandbox/norm_bench/ruvg_crosscheck.R``.
    """

    name = "ruvg_seg"
    requires_test_batch = False
    requires_pairing = False

    def __init__(self, k: int = 2, control_frac: float = 0.20) -> None:
        super().__init__(k=k, control_frac=control_frac)
        self.k = k
        self.control_frac = control_frac

    def fit(self, X_train, meta_train):
        X = self._log2p1(X_train)
        n, p = X.shape
        self.n_genes_ = p

        # --- pick study-stable genes: low variance of study means relative to
        #     overall mean, among reasonably expressed genes
        studies = np.asarray(meta_train["study"].astype(str))
        overall = X.mean(axis=0)
        keep_expr = overall >= np.quantile(overall, 0.25)
        study_means = np.vstack([X[studies == s].mean(axis=0) for s in np.unique(studies)])
        stability = study_means.std(axis=0) / (np.abs(overall) + 1e-9)
        stability[~keep_expr] = np.inf
        n_ctrl = max(self.k + 1, int(round(self.control_frac * p)))
        self.control_idx_ = np.argsort(stability, kind="stable")[:n_ctrl]

        # --- SVD of centred control genes
        C = X[:, self.control_idx_]
        self.ctrl_mean_ = C.mean(axis=0)
        Cc = C - self.ctrl_mean_
        U, S, Vt = np.linalg.svd(Cc, full_matrices=False)
        k = min(self.k, Vt.shape[0])
        self.gamma_ctrl_ = Vt[:k].T                      # (n_ctrl, k)
        scores = U[:, :k] * S[:k]                        # (n, k)

        # --- full-gene loadings by regressing each gene on the sample scores
        Xc = X - X.mean(axis=0)
        self.gamma_full_, *_ = np.linalg.lstsq(scores, Xc, rcond=None)  # (k, p)
        self.params_ = {"k": k, "n_control": n_ctrl}
        return self

    def transform(self, X_test, meta_test=None):
        X = self._log2p1(X_test)
        self._check_genes(X, self.n_genes_)
        C = X[:, self.control_idx_] - self.ctrl_mean_
        w, *_ = np.linalg.lstsq(self.gamma_ctrl_, C.T, rcond=None)   # (k, n)
        return X - (self.gamma_full_.T @ w).T


# ------------------------------------------------------------------- PXN
class PXNPaired(CrossStudyNormalizer):
    """PXN direct/bridged model -- structurally unavailable under zero overlap."""

    name = "pxn_paired"
    requires_test_batch = False
    requires_pairing = True

    def fit(self, X_train, meta_train):
        raise MethodUnavailable(
            "PXN needs paired samples measured in >=2 platforms/studies "
            "(direct [AB] or a connected bridge [AB, BC]). The benchmark cohort "
            "has zero shared samples, so no pairing constraint exists and "
            "b0/b1 are not identifiable. See Part A REPORT_PXN.md section 2."
        )

    def transform(self, X_test, meta_test=None):
        raise MethodUnavailable("pxn_paired was never fitted")


class PXNNoPair(CrossStudyNormalizer):
    """PXN's 'No pairing' control -- also unavailable without a pairing graph."""

    name = "pxn_nopair"
    requires_test_batch = False
    requires_pairing = True

    def fit(self, X_train, meta_train):
        raise MethodUnavailable(
            "PXN 'No pairing' still requires a pairing structure to describe "
            "which studies bridge to which; with zero shared samples there is no "
            "graph to bridge. Part A measured the degradation instead "
            "(MSE 0.1622 paired -> 0.3161/0.3565 unpaired)."
        )

    def transform(self, X_test, meta_test=None):
        raise MethodUnavailable("pxn_nopair was never fitted")


GROUP_B = {
    "qn_target": QNTarget,
    "tdm": TDM,
    "fsqn": FSQN,
    "combat_addon": ComBatAddon,
    "ruvg_seg": RUVgSEG,
    "pxn_paired": PXNPaired,
    "pxn_nopair": PXNNoPair,
}
