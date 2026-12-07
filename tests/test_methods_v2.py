"""Regression tests for the v2 hardening items raised by the T03 Part B audit.

These lock in three fixes that only matter once we move from synthetic
continuous data to real tomato TPM matrices:

1. ``TSPRank`` must give tied values (in particular the 30-50 % exact zeros in
   real RNA-seq) the **same** rank. A stable argsort used to hand every zero a
   distinct rank ordered by gene column index -- a fake feature.
2. Group B methods must operate on the ``log2(TPM + 1)`` scale, so that a few
   very highly expressed genes cannot dominate mean/variance and SVD.
3. ``evaluate_method`` must probe availability on a training fold, not on the
   whole cohort.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from scripts.sandbox.norm_bench import GROUP_B, ComBatAddon, TSPRank, simulate_cohort
from scripts.sandbox.norm_bench.base import CrossStudyNormalizer


# ---------------------------------------------------------------------------
# 1. TSPRank: ties must share a rank
# ---------------------------------------------------------------------------
class TestTSPRankTies:
    def test_exact_zeros_share_one_rank(self):
        X = np.array([[0.0, 0.0, 0.0, 5.0, 10.0]])
        out = TSPRank().transform(X)[0]
        assert out[0] == out[1] == out[2], (
            f"tied zeros got different ranks: {out[:3]}"
        )
        assert out[3] < out[4]

    def test_ties_are_not_ordered_by_column_index(self):
        """The bug: ranks must depend on values, never on column position."""
        rng = np.random.default_rng(0)
        row = np.r_[np.zeros(60), rng.random(40) * 100]
        X = np.tile(row, (2, 1))

        base = TSPRank().transform(X)[0]
        perm = rng.permutation(X.shape[1])
        permuted = TSPRank().transform(X[:, perm])[0]

        # permuting the genes must simply permute the output
        assert np.allclose(base[perm], permuted, atol=1e-12), (
            "TSPRank output depends on column order -- tied values are being "
            "ranked by gene index instead of by value"
        )

    def test_output_stays_in_unit_interval_with_ties(self):
        rng = np.random.default_rng(1)
        X = np.where(rng.random((5, 200)) < 0.4, 0.0, rng.random((5, 200)) * 50)
        out = TSPRank().transform(X)
        assert out.min() >= -1e-12
        assert out.max() <= 1 + 1e-12

    def test_still_single_sample_invariant_with_ties(self):
        rng = np.random.default_rng(2)
        X = np.where(rng.random((6, 120)) < 0.5, 0.0, rng.random((6, 120)) * 9)
        m = TSPRank()
        batch = m.transform(X)
        for i in range(X.shape[0]):
            single = m.transform(X[i : i + 1])
            assert np.array_equal(single[0], batch[i])


# ---------------------------------------------------------------------------
# 2. group B runs on log2(TPM + 1)
# ---------------------------------------------------------------------------
class TestGroupBLogScale:
    @pytest.mark.parametrize("name", sorted(GROUP_B))
    def test_b_group_fits_on_log_scale(self, name):
        factory = GROUP_B[name]
        if name.startswith("pxn_"):
            pytest.skip(f"{name} is unavailable by construction")
        rng = np.random.default_rng(0)
        # lognormal, heavy-tailed, TPM-like: a few genes are 10 000x the median
        X = np.exp(rng.normal(5.0, 1.0, size=(40, 30)))
        X[:, 0] *= 500.0
        meta = pd.DataFrame(
            {"study": ["S1"] * 20 + ["S2"] * 20,
             "label": ["genoA"] * 40,
             "sample_id": [f"s{i:02d}" for i in range(40)]}
        )
        m = factory().fit(X, meta)
        if name == "combat_addon":
            expected = np.log2(X + 1.0).mean(axis=0)
            assert np.allclose(m.params_["mean"], expected, rtol=1e-10), (
                "ComBatAddon fitted on the linear TPM scale"
            )
        if name == "qn_target":
            assert np.allclose(
                m.params_["target_quantiles"].max(),
                np.quantile(np.log2(X + 1.0).ravel(), 1.0),
            )
        if name == "tdm":
            assert np.isclose(
                m.params_["train_anchors"][0], np.log2(X + 1.0).min(), rtol=1e-10
            )

    def test_heavy_tail_gene_does_not_dominate_the_fit(self):
        """A 500x outlier must not drag the fitted mean on the log scale."""
        rng = np.random.default_rng(3)
        X = np.exp(rng.normal(5.0, 0.5, size=(30, 10)))
        X2 = X.copy()
        X2[:, 0] *= 1000.0
        m1 = ComBatAddon().fit(X, None).params_["mean"]
        m2 = ComBatAddon().fit(X2, None).params_["mean"]
        # the other nine genes must be essentially untouched
        assert np.allclose(m1[1:], m2[1:], atol=1e-9)


# ---------------------------------------------------------------------------
# 3. availability probe must not fit on the whole cohort
# ---------------------------------------------------------------------------
def test_availability_probe_uses_a_training_fold():
    """`evaluate_method` must not hand held-out rows to fit() while probing."""
    from scripts.sandbox.norm_bench import evaluate

    class Spy(CrossStudyNormalizer):
        name = "spy"
        requires_test_batch = False
        requires_pairing = False
        n_rows_seen: list[int] = []

        def fit(self, X_train, meta_train):
            type(self).n_rows_seen.append(len(X_train))
            self.n_genes_ = np.asarray(X_train).shape[1]
            self.params_ = {}
            return self

        def transform(self, X_test, meta_test=None):
            return self._as_float(X_test)

    cohort = simulate_cohort(n_genes=150, n_studies=5, seed=11)
    Spy.n_rows_seen = []
    evaluate.evaluate_method(Spy, cohort, "A_single_sample", n_splits=3)

    assert Spy.n_rows_seen, "fit was never called"
    n_total = len(cohort.meta)
    assert all(n < n_total for n in Spy.n_rows_seen), (
        f"fit() saw the full cohort ({n_total} rows) -- availability probe is leaking"
    )
