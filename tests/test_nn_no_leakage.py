"""T10 hard gates: the four no-leakage red lines for the neural prototypes.

1. ``assert_no_batchnorm`` passes for all three models, and a deliberately
   injected ``nn.BatchNorm1d`` makes the guard raise ``ValueError``.
2. Strict single-sample invariance: ``transform(X[:1])`` equals
   ``transform(X)[:1]`` (and the same for ``predict_proba``) to < 1e-12 in
   float64. This is the mathematical guarantee that inference never depends on
   the test batch.
3. Pathway sparsity is *physical*: after training, every masked-out weight of
   the first layer is exactly 0.0 (not merely small).
4. ``fit`` is deterministic for a fixed seed and never touches the test set.

These are deliberately small networks (a few hundred genes, 2 epochs) so the
whole file runs in seconds on CPU.
"""

from __future__ import annotations

import numpy as np
import pytest

torch = pytest.importorskip("torch")

from scripts.sandbox.nn_models.interface import (  # noqa: E402
    PathwaySparseConfig,
    RankDANNConfig,
    assert_no_batchnorm,
)
from scripts.sandbox.nn_models.pathway_sparse import (  # noqa: E402
    PathwaySparseDANN,
    PathwaySparseNet,
)
from scripts.sandbox.nn_models.rank_dann import RankDANN  # noqa: E402

N_GENES = 120
N_PER_STUDY = 6


def _cohort(seed: int = 0, shift: float = 1.0):
    """Two studies x three classes, with a study-level additive shift."""
    rng = np.random.default_rng(seed)
    studies, labels, blocks = [], [], []
    for s, study in enumerate(["STUDY_A", "STUDY_B"]):
        for c, label in enumerate(["leaf", "root", "fruit"]):
            x = rng.normal(5.0, 1.0, size=(N_PER_STUDY, N_GENES))
            x[:, : 10 * (c + 1)] += 3.0                      # class signal
            x += shift * s                                    # study shift
            blocks.append(np.clip(x, 0.0, None))
            studies += [study] * N_PER_STUDY
            labels += [label] * N_PER_STUDY
    X = np.vstack(blocks)
    meta = {"study": studies, "label": labels}
    return X, meta


def _mk_rank_dann(**kw):
    base = dict(hidden_dim=32, latent_dim=16, epochs=2, batch_size=8,
                dtype="float64", seed=7, dropout=0.0, gene_dropout=0.0)
    base.update(kw)
    return RankDANN(RankDANNConfig(**base))


def _mk_pathway(**kw):
    base = dict(latent_dim=16, epochs=2, batch_size=8, dtype="float64",
                seed=7, dropout=0.0, gene_dropout=0.0, n_sink_nodes=4)
    base.update(kw)
    return PathwaySparseNet(PathwaySparseConfig(**base))


# ---------------------------------------------------------------------------
# Gate 1 -- no BatchNorm anywhere, and the guard actually bites
# ---------------------------------------------------------------------------
class TestNoBatchNorm:
    def test_rank_dann_has_no_batchnorm(self):
        m = _mk_rank_dann()
        X, meta = _cohort()
        m.fit(X, meta)
        assert_no_batchnorm(m.model_)       # must not raise

    def test_pathway_net_has_no_batchnorm(self):
        m = _mk_pathway()
        X, meta = _cohort()
        m.fit(X, meta)
        assert_no_batchnorm(m.model_)

    def test_pathway_dann_has_no_batchnorm(self):
        m = PathwaySparseDANN(PathwaySparseConfig(
            latent_dim=16, epochs=2, batch_size=8, dtype="float64", seed=7,
            dropout=0.0, gene_dropout=0.0, n_sink_nodes=4, lambda_adv_max=0.20))
        X, meta = _cohort()
        m.fit(X, meta)
        assert_no_batchnorm(m.model_)

    def test_guard_rejects_injected_batchnorm(self):
        """Negative control: a single BatchNorm1d must be caught."""
        net = torch.nn.Sequential(
            torch.nn.Linear(10, 10),
            torch.nn.BatchNorm1d(10),
            torch.nn.ReLU(),
        )
        with pytest.raises(ValueError, match="BatchNorm"):
            assert_no_batchnorm(net)


# ---------------------------------------------------------------------------
# Gate 2 -- strict n = 1 invariance
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("builder", [_mk_rank_dann, _mk_pathway])
class TestSingleSampleInvariance:
    def test_transform_single_equals_batch(self, builder):
        X, meta = _cohort()
        model = builder()
        model.fit(X, meta)

        z_all = model.transform(X)
        z_one = model.transform(X[:1])
        err = float(np.abs(z_one - z_all[:1]).max())
        assert err < 1e-12, f"transform n=1 differs by {err:.3e}"

    def test_predict_proba_single_equals_batch(self, builder):
        X, meta = _cohort()
        model = builder()
        model.fit(X, meta)

        p_all = model.predict_proba(X)
        p_one = model.predict_proba(X[:1])
        err = float(np.abs(p_one - p_all[:1]).max())
        assert err < 1e-12, f"predict_proba n=1 differs by {err:.3e}"

    def test_batch_composition_does_not_matter(self, builder):
        """Same sample, different companions -> identical embedding."""
        X, meta = _cohort()
        model = builder()
        model.fit(X, meta)

        solo = model.transform(X[3:4])
        in_small = model.transform(X[[3, 5, 9]])
        in_big = model.transform(X)
        assert float(np.abs(solo - in_small[:1]).max()) < 1e-12
        assert float(np.abs(solo - in_big[3:4]).max()) < 1e-12


# ---------------------------------------------------------------------------
# Gate 3 -- physical zero weights in the masked layer
# ---------------------------------------------------------------------------
class TestPathwaySparsity:
    def test_masked_weights_are_exactly_zero_after_training(self):
        m = _mk_pathway(epochs=20)
        X, meta = _cohort()
        m.fit(X, meta)

        masked = m.model_.masked
        mask = masked.mask.detach().cpu().numpy()
        w = masked.weight.detach().cpu().numpy()
        off = w[mask == 0]
        assert off.size > 0, "mask should have masked-out entries"
        worst = float(np.abs(off).max())
        assert worst == 0.0, f"masked weight leaked: |w| = {worst:.3e}"

    def test_dann_variant_keeps_sparsity(self):
        m = PathwaySparseDANN(PathwaySparseConfig(
            latent_dim=16, epochs=20, batch_size=8, dtype="float64", seed=7,
            dropout=0.0, gene_dropout=0.0, n_sink_nodes=4, lambda_adv_max=0.20))
        X, meta = _cohort()
        m.fit(X, meta)
        masked = m.model_.masked
        mask = masked.mask.detach().cpu().numpy()
        w = masked.weight.detach().cpu().numpy()
        assert float(np.abs(w[mask == 0]).max()) == 0.0


# ---------------------------------------------------------------------------
# Gate 4 -- determinism and absence of test-set contact
# ---------------------------------------------------------------------------
class TestNoLeakageAndDeterminism:
    def test_same_seed_gives_identical_embeddings(self):
        X, meta = _cohort()
        Xtr, mtr = X[:24], {k: list(np.asarray(v)[:24]) for k, v in meta.items()}
        Xte = X[24:]

        a = _mk_rank_dann().fit(Xtr, mtr)
        b = _mk_rank_dann().fit(Xtr, mtr)
        za, zb = a.transform(Xte), b.transform(Xte)
        err = float(np.abs(za - zb).max())
        assert err < 1e-12, f"seeded runs diverged by {err:.3e}"

    def test_fit_does_not_touch_the_test_set(self):
        """Fitting on a subset then transforming is unaffected by extra rows."""
        X, meta = _cohort()
        Xtr, mtr = X[:24], {k: list(np.asarray(v)[:24]) for k, v in meta.items()}
        model = _mk_rank_dann().fit(Xtr, mtr)

        probe = X[24:30]
        z_a = model.transform(probe)
        _ = model.transform(np.vstack([probe, X[30:]]))   # extra unrelated rows
        z_b = model.transform(probe)
        assert float(np.abs(z_a - z_b).max()) < 1e-12

    def test_transform_before_fit_raises(self):
        with pytest.raises(RuntimeError):
            _mk_rank_dann().transform(np.zeros((2, N_GENES), dtype=np.float64))

    def test_gene_count_mismatch_raises(self):
        X, meta = _cohort()
        m = _mk_rank_dann().fit(X, meta)
        with pytest.raises(ValueError):
            m.transform(np.zeros((2, N_GENES + 5), dtype=np.float64))


# ---------------------------------------------------------------------------
# Interpretability hook
# ---------------------------------------------------------------------------
class TestPathwayImportances:
    def test_importances_cover_every_pathway(self):
        m = _mk_pathway()
        X, meta = _cohort()
        m.fit(X, meta)
        imp = m.get_pathway_importances()
        assert imp is not None
        names = set(m.mask_spec_.pathway_names)
        assert names.issubset(set(imp))
        assert all(v >= 0.0 for v in imp.values())
