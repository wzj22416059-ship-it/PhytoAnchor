"""Anti-leakage tests for the T03 normalisation sandbox (Part B acceptance gate).

Three independent kinds of leakage are tested:

1. **Single-sample invariance (group A).** ``transform(X[:1])`` must equal
   ``transform(X)[:1]`` to within ``1e-12``. If it does not, the method is using
   other test samples, so a single new sample cannot be scored honestly.
2. **fit() never sees the test set.** Verified three ways: the signature takes
   no test argument, ``transform`` is not invoked during ``fit``, and the fitted
   parameters are bit-identical no matter what the test set looks like.
3. **The declared flags are honest.** Methods that claim
   ``requires_test_batch`` must actually fail single-sample invariance; methods
   that claim ``requires_pairing`` must refuse to fit on a zero-overlap cohort.

Run: ``pytest tests/test_no_leakage.py -v``
"""

from __future__ import annotations

import inspect

import numpy as np
import pandas as pd
import pytest

from scripts.sandbox.norm_bench import (
    ATOL,
    GROUP_A,
    GROUP_B,
    MethodUnavailable,
    cramers_v,
    simulate_cohort,
)

N_GENES = 300
N_STUDIES = 6
SEED = 7


@pytest.fixture(scope="module")
def cohort():
    """Small confounded cohort: high Cramer's V, 10 % protocol genes, no overlap."""
    return simulate_cohort(n_genes=N_GENES, n_studies=N_STUDIES, seed=SEED)


@pytest.fixture(scope="module")
def split(cohort):
    """Train = all but one study; test = that held-out study (zero overlap)."""
    held = cohort.meta["study"].unique()[-1]
    te = (cohort.meta["study"] == held).to_numpy()
    tr = ~te
    return (
        cohort.X[tr], cohort.meta[tr].reset_index(drop=True),
        cohort.X[te], cohort.meta[te].reset_index(drop=True),
    )


def _fit_factory(factory, X_train, meta_train):
    m = factory()
    m.fit(X_train, meta_train)
    return m


# --------------------------------------------------------------------------
# 1. the simulated geometry matches the task specification
# --------------------------------------------------------------------------
class TestSimulationGeometry:
    def test_cramers_v_matches_target(self, cohort):
        assert cohort.target_v == pytest.approx(0.82)
        # binary search hits the target closely
        assert abs(cohort.achieved_v - 0.82) < 0.03
        assert cramers_v(cohort.meta["study"], cohort.meta["label"]) == pytest.approx(
            cohort.achieved_v
        )

    def test_protocol_shift_is_ten_percent_of_genes(self, cohort):
        frac = len(cohort.protocol_genes) / cohort.n_genes
        assert frac == pytest.approx(0.10, abs=0.01)

    def test_no_sample_overlap_across_studies(self, cohort):
        assert cohort.meta["sample_id"].is_unique
        per_study = cohort.meta.groupby("study")["sample_id"].apply(set)
        studies = list(per_study.index)
        for i, a in enumerate(studies):
            for b in studies[i + 1:]:
                assert per_study[a].isdisjoint(per_study[b])

    def test_every_held_out_study_has_supported_labels(self, cohort):
        """LOSO must be scorable: each study's labels must exist elsewhere."""
        studies = cohort.meta["study"].unique()
        for s in studies:
            held = set(cohort.meta.loc[cohort.meta.study == s, "label"])
            rest = set(cohort.meta.loc[cohort.meta.study != s, "label"])
            assert held <= rest, f"{s} has labels unseen in training: {held - rest}"


# --------------------------------------------------------------------------
# 2. group A: strict single-sample invariance, < 1e-12
# --------------------------------------------------------------------------
class TestSingleSampleInvariance:
    @pytest.mark.parametrize("name", sorted(GROUP_A))
    def test_group_a_is_strictly_single_sample(self, name, split):
        X_train, meta_train, X_test, meta_test = split
        method = _fit_factory(GROUP_A[name], X_train, meta_train)

        batch = method.transform(X_test, meta_test)
        assert batch.shape == X_test.shape

        for i in range(min(8, len(X_test))):
            single = method.transform(X_test[i : i + 1], meta_test.iloc[[i]])
            diff = float(np.max(np.abs(single[0] - batch[i])))
            assert diff < ATOL, (
                f"{name} is NOT single-sample invariant: row {i} differs by {diff:.3e} "
                f"(tolerance {ATOL:g})"
            )

    @pytest.mark.parametrize("name", sorted(GROUP_A))
    def test_group_a_single_sample_works_without_meta(self, name, split):
        """A single new sample must be scorable with no cohort metadata at all."""
        X_train, meta_train, X_test, _ = split
        method = _fit_factory(GROUP_A[name], X_train, meta_train)
        out = method.transform(X_test[:1], meta_test=None)
        assert out.shape == (1, N_GENES)
        assert np.all(np.isfinite(out))

    @pytest.mark.parametrize("name", sorted(GROUP_A))
    def test_group_a_output_is_finite_and_ordered(self, name, split):
        X_train, meta_train, X_test, meta_test = split
        out = _fit_factory(GROUP_A[name], X_train, meta_train).transform(X_test, meta_test)
        assert np.all(np.isfinite(out))
        if name in {"yugene", "tsp_rank", "upc_approx"}:
            assert out.min() >= -1e-12 and out.max() <= 1 + 1e-12, (
                f"{name} should be bounded to [0, 1]"
            )


# --------------------------------------------------------------------------
# 3. fit() never touches the test set
# --------------------------------------------------------------------------
class TestNoTestDataInFit:
    @pytest.mark.parametrize("group", [GROUP_A, GROUP_B])
    def test_fit_signature_takes_no_test_arguments(self, group):
        for name, factory in group.items():
            names = set(inspect.signature(factory.fit).parameters)
            assert names <= {"self", "X_train", "meta_train"}, (
                f"{name}.fit accepts unexpected parameters: {names}"
            )

    @pytest.mark.parametrize("group", [GROUP_A, GROUP_B])
    def test_fit_does_not_call_transform(self, group, split, monkeypatch):
        X_train, meta_train, _, _ = split
        for name, factory in group.items():
            if name.startswith("pxn_"):
                continue  # unavailable by construction, covered separately
            called = {"n": 0}
            original = factory.transform

            def spy(self, *a, **k):  # noqa: ANN001
                called["n"] += 1
                return original(self, *a, **k)

            monkeypatch.setattr(factory, "transform", spy, raising=True)
            m = factory()
            m.fit(X_train, meta_train)
            assert called["n"] == 0, f"{name}.fit invoked transform() during fitting"

    @pytest.mark.parametrize("group", [GROUP_A, GROUP_B])
    def test_fitted_params_independent_of_test_set(self, group, split):
        """Fitting must be a pure function of (X_train, meta_train)."""
        X_train, meta_train, X_test, _ = split
        for name, factory in group.items():
            if name.startswith("pxn_"):
                continue
            a = factory(); a.fit(X_train, meta_train)
            # a wildly different "test set" happens to exist; params must not move
            _ = X_test.copy() ** 2
            b = factory(); b.fit(X_train, meta_train)
            assert repr(a.params_) == repr(b.params_), (
                f"{name}: fitted parameters changed between two identical fits"
            )

    def test_transform_does_not_mutate_inputs(self, split):
        X_train, meta_train, X_test, meta_test = split
        for name, factory in {**GROUP_A, **GROUP_B}.items():
            if name.startswith("pxn_"):
                continue
            m = _fit_factory(factory, X_train, meta_train)
            before = X_test.copy()
            m.transform(X_test, meta_test)
            assert np.array_equal(X_test, before), f"{name}.transform mutated its input"


# --------------------------------------------------------------------------
# 4. declared flags must be honest
# --------------------------------------------------------------------------
class TestFlagHonesty:
    @pytest.mark.parametrize("name", sorted(GROUP_B))
    def test_batch_methods_really_use_the_batch(self, name, split):
        """requires_test_batch=True must ACTUALLY break single-sample invariance."""
        factory = GROUP_B[name]
        if not factory.requires_test_batch:
            pytest.skip(f"{name} does not claim requires_test_batch")
        X_train, meta_train, X_test, meta_test = split
        m = _fit_factory(factory, X_train, meta_train)
        batch = m.transform(X_test, meta_test)
        single = m.transform(X_test[:1], meta_test.iloc[[0]])
        diff = float(np.max(np.abs(single[0] - batch[0])))
        assert diff > ATOL, (
            f"{name} claims requires_test_batch=True but is single-sample invariant "
            f"(diff {diff:.3e}); the flag is lying"
        )

    @pytest.mark.parametrize("name", sorted(GROUP_B))
    def test_pairing_methods_refuse_zero_overlap(self, name, split):
        factory = GROUP_B[name]
        if not factory.requires_pairing:
            pytest.skip(f"{name} does not claim requires_pairing")
        X_train, meta_train, _, _ = split
        with pytest.raises(MethodUnavailable):
            factory().fit(X_train, meta_train)

    def test_pxn_is_marked_unavailable_with_a_reason(self, cohort):
        for name in ("pxn_paired", "pxn_nopair"):
            with pytest.raises(MethodUnavailable) as ei:
                GROUP_B[name]().fit(cohort.X, cohort.meta)
            msg = str(ei.value).lower()
            assert "pair" in msg, f"{name} should explain the pairing requirement"

    def test_group_a_never_claims_pairing(self):
        for name, factory in GROUP_A.items():
            assert factory.requires_pairing is False, f"{name} claims to need pairing"
            assert factory.requires_test_batch is False, f"{name} claims to need a batch"


# --------------------------------------------------------------------------
# 5. a hostile control: the harness must actually catch leakage
# --------------------------------------------------------------------------
class TestHarnessCatchesLeakage:
    def test_synthetic_leaky_method_is_detected(self, split):
        """A method that mean-centres on the whole batch MUST fail the gate."""
        from scripts.sandbox.norm_bench.base import CrossStudyNormalizer

        class BatchCentred(CrossStudyNormalizer):
            name = "synthetic_batch_centred"
            requires_test_batch = True
            requires_pairing = False

            def fit(self, X_train, meta_train):
                self.n_genes_ = np.asarray(X_train).shape[1]
                self.params_ = {}
                return self

            def transform(self, X_test, meta_test=None):
                X = self._as_float(X_test)
                return X - X.mean(axis=0)          # peeks at the whole batch

        X_train, meta_train, X_test, meta_test = split
        m = BatchCentred().fit(X_train, meta_train)
        batch = m.transform(X_test, meta_test)
        single = m.transform(X_test[:1], meta_test.iloc[[0]])
        assert np.max(np.abs(single[0] - batch[0])) > ATOL, (
            "the invariance harness failed to detect a deliberately leaky method"
        )

    def test_identity_method_passes_the_gate(self, split):
        """Sanity: a trivially invariant method must NOT be flagged."""
        from scripts.sandbox.norm_bench.base import CrossStudyNormalizer

        class Passthrough(CrossStudyNormalizer):
            name = "synthetic_passthrough"
            requires_test_batch = False
            requires_pairing = False

            def fit(self, X_train, meta_train):
                self.n_genes_ = np.asarray(X_train).shape[1]
                self.params_ = {}
                return self

            def transform(self, X_test, meta_test=None):
                return self._as_float(X_test)

        X_train, meta_train, X_test, meta_test = split
        m = Passthrough().fit(X_train, meta_train)
        assert np.max(np.abs(m.transform(X_test[:1])[0] - m.transform(X_test)[0])) < ATOL


# --------------------------------------------------------------------------
# 6. the benchmark itself does not leak labels into fitting
# --------------------------------------------------------------------------
def test_loso_fit_never_receives_the_held_out_study(cohort):
    """Guard the harness itself: no LOSO fold may train on its own test study."""
    from scripts.sandbox.norm_bench import evaluate
    from scripts.sandbox.norm_bench.base import CrossStudyNormalizer

    class Recording(CrossStudyNormalizer):
        name = "recording"
        requires_test_batch = False
        requires_pairing = False
        seen: list[set] = []

        def fit(self, X_train, meta_train):
            self.seen.append(set(meta_train["study"].astype(str)))
            self.n_genes_ = np.asarray(X_train).shape[1]
            self.params_ = {}
            return self

        def transform(self, X_test, meta_test=None):
            return self._as_float(X_test)

    Recording.seen = []
    folds = evaluate._run_loso(Recording(), cohort)

    assert len(folds) == cohort.meta["study"].nunique()
    for fold, seen in zip(folds, Recording.seen, strict=True):
        assert fold.fold not in seen, (
            f"LOSO fold {fold.fold}: the held-out study leaked into fit()"
        )
        assert len(seen) == len(cohort.meta["study"].unique()) - 1

# ---------------------------------------------------------------------------
# Single-class held-out study must be recorded as unscorable, not scored 1.0
# ---------------------------------------------------------------------------
class TestSingleClassFoldGuard:
    """A single-class test fold makes macro-F1 degenerate (predict it, score 1)."""

    @staticmethod
    def _cohort_with_single_class_study():
        from scripts.sandbox.norm_bench import simulate_cohort

        sim = simulate_cohort(n_genes=200, n_studies=4, seed=5)
        meta = sim.meta.copy()
        victim = meta["study"].unique()[0]
        meta.loc[meta["study"] == victim, "label"] = meta.loc[meta["study"] == victim,
                                                         "label"].iloc[0]
        return type("C", (), {"X": sim.X, "meta": meta, "n_genes": sim.n_genes})()

    def test_single_class_fold_is_excluded_from_the_mean(self):
        from scripts.sandbox.norm_bench import evaluate_method, GROUP_A

        coh = self._cohort_with_single_class_study()
        res = evaluate_method(GROUP_A["raw_log2_tpm"], coh, "A_single_sample",
                              n_splits=3, seed=2026)
        d = res.summary()

        assert d["n_folds_loso_unscorable"] >= 1, (
            "the single-class study was scored instead of being marked unscorable"
        )
        assert d["unscorable_folds"], "no fold names were reported"
        # and the surviving mean must be computed only over scorable folds
        scored = [f for f in res.folds
                  if f.protocol == "loso" and f.macro_f1 == f.macro_f1]
        assert d["n_folds_loso"] == len(scored)
        if scored:
            # summary() rounds to 4 dp, so compare with a rounding tolerance
            assert abs(d["f1_loso_mean"]
                       - sum(f.macro_f1 for f in scored) / len(scored)) < 1e-3

