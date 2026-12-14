"""Tests for the T15 co-expression engine.

The engine's job is to produce gene-gene correlations that are *correct* (they
must match scipy exactly for the global methods) and *batch-resistant* (M3 must
be invariant to a study-wide scale/offset). Those two properties are what the
whole benchmark rests on, so they are tested directly rather than via the
downstream AUROC numbers.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy.stats import pearsonr, spearmanr

from scripts.sandbox.coexpr.coexpr_engine import (
    METHOD_NAMES,
    auroc,
    auroc_from_ranks,
    compute_method,
    corr_global,
    corr_within_study,
    edge_attenuation,
    filter_expressed,
    fisher_aggregate,
    full_pair_matrix,
    gene_of,
    mutual_rank,
    pair_corr,
    percentile_from_rank,
    rank_of,
    rank_rows,
    residualize_technical,
    standardize_rows,
    top_edge_pairs,
)


# ---------------------------------------------------------------------------
class TestGeneIds:
    @pytest.mark.parametrize("tid,expected", [
        ("Solyc09g010800.5.1.1", "Solyc09g010800"),
        ("Solyc04g012020.4.1", "Solyc04g012020"),
        ("Solyc00g500001.1.1", "Solyc00g500001"),
        ("Solyc12g006330", "Solyc12g006330"),
        ("Solyc01g105580.2", "Solyc01g105580"),
    ])
    def test_strips_version_suffixes(self, tid, expected):
        assert gene_of(tid) == expected

    def test_unknown_id_passes_through(self):
        assert gene_of("ENSG000001") == "ENSG000001"


# ---------------------------------------------------------------------------
class TestRanking:
    def test_ties_share_midrank(self):
        """TPM matrices are full of exact zeros; ordinal ranks would invent signal."""
        r = rank_rows(np.array([[0.0, 0.0, 1.0, 2.0, 2.0]]))
        assert np.allclose(r, [[1.5, 1.5, 3.0, 4.5, 4.5]])

    def test_ranks_are_per_row(self):
        A = np.array([[3.0, 1.0, 2.0], [1.0, 2.0, 3.0]])
        r = rank_rows(A)
        assert np.allclose(r[0], [3, 1, 2])
        assert np.allclose(r[1], [1, 2, 3])


class TestStandardize:
    def test_dot_product_is_pearson(self):
        rng = np.random.default_rng(1)
        A = rng.random((5, 20)) * 10
        Z = standardize_rows(A)
        assert np.allclose(Z @ Z.T, np.corrcoef(A), atol=1e-12)

    def test_zero_variance_row_gives_zero(self):
        A = np.array([[1.0, 1.0, 1.0], [1.0, 2.0, 3.0]])
        Z = standardize_rows(A)
        assert np.allclose(Z[0], 0.0)
        assert abs(float(Z[0] @ Z[1])) < 1e-12


# ---------------------------------------------------------------------------
class TestGlobalMethods:
    def test_m0_matches_pearsonr(self):
        rng = np.random.default_rng(2)
        X = rng.random((40, 12)) * 50
        i = np.array([0, 1, 2, 3, 5])
        j = np.array([4, 6, 7, 8, 9])
        got = corr_global(pd.DataFrame(X), i, j, "raw")
        for a, b, g in zip(i, j, got):
            assert abs(g - pearsonr(X[a], X[b]).statistic) < 1e-10

    def test_m1_matches_pearson_on_log(self):
        rng = np.random.default_rng(3)
        X = rng.random((30, 10)) * 100
        i, j = np.array([0, 2, 4]), np.array([1, 3, 5])
        got = corr_global(pd.DataFrame(X), i, j, "log2")
        L = np.log2(X + 1)
        for a, b, g in zip(i, j, got):
            assert abs(g - pearsonr(L[a], L[b]).statistic) < 1e-10

    def test_m2_matches_spearmanr_with_ties(self):
        rng = np.random.default_rng(4)
        X = rng.random((30, 10)) * 100
        X[X < 20] = 0.0
        i, j = np.array([0, 2, 4]), np.array([1, 3, 5])
        got = corr_global(pd.DataFrame(X), i, j, "rank")
        for a, b, g in zip(i, j, got):
            assert abs(g - spearmanr(X[a], X[b]).statistic) < 1e-9

    def test_unknown_scale_raises(self):
        with pytest.raises(ValueError):
            corr_global(pd.DataFrame(np.ones((2, 3))), np.array([0]),
                        np.array([1]), "sqrt")


# ---------------------------------------------------------------------------
class TestFisherAggregation:
    def test_equal_weights_reproduce_constant_r(self):
        r = np.array([[0.5, -0.5], [0.5, -0.5]])
        assert np.allclose(fisher_aggregate(r, np.array([1.0, 1.0])), [0.5, -0.5])

    def test_single_study_passthrough(self):
        got = fisher_aggregate(np.array([[0.3, 0.7]]), np.array([5.0]))
        assert np.allclose(got, [0.3, 0.7])

    def test_zero_weight_means_nan(self):
        assert np.isnan(fisher_aggregate(np.array([[np.nan]]), np.array([0.0]))).all()

    def test_clipping_extreme_r(self):
        got = fisher_aggregate(np.array([[1.0, -1.0]]), np.array([3.0]))
        assert np.all(np.isfinite(got))
        assert abs(got[0]) < 1.0


# ---------------------------------------------------------------------------
class TestWithinStudy:
    def test_invariant_to_study_scale_and_offset(self):
        """The whole point of M3: a study-wide rescaling must change nothing."""
        rng = np.random.default_rng(5)
        base = rng.random((8, 10)) * 100
        meta = pd.DataFrame({"study": ["S1"] * 5 + ["S2"] * 5,
                             "inferred_protocol_task1": ["polyA_likely"] * 10})
        i, j = np.array([0, 1, 2]), np.array([3, 4, 5])
        a, used_a = corr_within_study(pd.DataFrame(base), meta, i, j, min_n=4)

        shifted = base.copy()
        shifted[:, 5:] = shifted[:, 5:] * 1000.0 + 5000.0
        b, used_b = corr_within_study(pd.DataFrame(shifted), meta, i, j, min_n=4)

        assert used_a == used_b == 2
        assert np.allclose(a, b, atol=1e-8)

    def test_min_n_gate_excludes_small_studies(self):
        rng = np.random.default_rng(6)
        base = rng.random((6, 9)) * 50
        meta = pd.DataFrame({"study": ["A"] * 3 + ["B"] * 3 + ["C"] * 3,
                             "inferred_protocol_task1": ["polyA_likely"] * 9})
        _, used = corr_within_study(pd.DataFrame(base), meta, np.array([0]),
                                    np.array([1]), min_n=4)
        assert used == 0
        _, used3 = corr_within_study(pd.DataFrame(base), meta, np.array([0]),
                                     np.array([1]), min_n=3)
        assert used3 == 3

    def test_protocol_stratification(self):
        rng = np.random.default_rng(7)
        base = rng.random((6, 10)) * 50
        meta = pd.DataFrame({
            "study": ["A"] * 5 + ["B"] * 5,
            "inferred_protocol_task1": (["polyA_likely"] * 5
                                        + ["rRNA_depleted_likely"] * 5),
        })
        _, used = corr_within_study(pd.DataFrame(base), meta, np.array([0]),
                                    np.array([1]), min_n=4, protocol="polyA_likely")
        assert used == 1

    def test_no_qualifying_study_returns_nan(self):
        base = np.random.default_rng(8).random((4, 6))
        meta = pd.DataFrame({"study": ["A"] * 3 + ["B"] * 3,
                             "inferred_protocol_task1": ["polyA_likely"] * 6})
        r, used = corr_within_study(pd.DataFrame(base), meta, np.array([0]),
                                    np.array([1]), min_n=10)
        assert used == 0 and np.isnan(r).all()


# ---------------------------------------------------------------------------
class TestDispatch:
    @pytest.fixture()
    def fixture(self):
        rng = np.random.default_rng(9)
        base = rng.random((10, 12)) * 60
        meta = pd.DataFrame({
            "study": ["A"] * 6 + ["B"] * 6,
            "inferred_protocol_task1": ["polyA_likely"] * 12,
            "chloroplast_read_frac": rng.random(12),
            "rrna_read_frac": rng.random(12),
        })
        return pd.DataFrame(base), meta, np.array([0, 1]), np.array([2, 3])

    @pytest.mark.parametrize("method", METHOD_NAMES)
    def test_every_method_returns_finite_pairs(self, fixture, method):
        mat, meta, i, j = fixture
        res = compute_method(method, mat, meta, i, j, min_study_n=4)
        assert res.method == method
        assert res.r.shape == (2,)
        assert np.all(np.isfinite(res.r))

    def test_unknown_method_raises(self, fixture):
        mat, meta, i, j = fixture
        with pytest.raises(ValueError):
            compute_method("M9_nope", mat, meta, i, j)

    def test_m3_reports_study_count(self, fixture):
        mat, meta, i, j = fixture
        res = compute_method("M3_phytoanchor_within_study_meta", mat, meta, i, j,
                             min_study_n=4)
        assert res.n_studies_used == 2


# ---------------------------------------------------------------------------
class TestFullMatrixAgreesWithPairApi:
    @pytest.mark.parametrize("method", ["M0_naive_tpm_pearson", "M1_log2_pearson",
                                        "M2_global_spearman",
                                        "M3_phytoanchor_within_study_meta"])
    def test_diagonal_paths_match(self, method):
        rng = np.random.default_rng(10)
        base = rng.random((6, 10)) * 40
        meta = pd.DataFrame({"study": ["A"] * 5 + ["B"] * 5,
                             "inferred_protocol_task1": ["polyA_likely"] * 10})
        mat = pd.DataFrame(base)
        i = np.array([0, 1, 2])
        j = np.array([3, 4, 5])
        via_pairs = compute_method(method, mat, meta, i, j, min_study_n=4).r
        full = full_pair_matrix(mat, method, meta, min_study_n=4)
        assert np.allclose(via_pairs, full[i, j], atol=1e-10)


# ---------------------------------------------------------------------------
class TestMetrics:
    def test_auroc_perfect_and_inverted(self):
        assert abs(auroc(np.array([0.9, 0.8]), np.array([0.1, 0.2])) - 1.0) < 1e-12
        assert abs(auroc(np.array([0.1, 0.2]), np.array([0.9, 0.8])) - 0.0) < 1e-12

    def test_auroc_ignores_nan(self):
        got = auroc(np.array([0.9, np.nan]), np.array([0.1, np.nan]))
        assert abs(got - 1.0) < 1e-12

    def test_auroc_from_ranks_bounds(self):
        assert abs(auroc_from_ranks(np.array([1, 2]), 100) - 1.0) < 1e-12
        assert abs(auroc_from_ranks(np.array([99, 100]), 100) - 0.0) < 1e-12

    def test_rank_of_is_descending(self):
        ranks, _ = rank_of(np.array([0.5, 0.9, 0.1]), [1, 2])
        assert list(ranks) == [1, 3]

    def test_nan_scores_rank_last(self):
        ranks, _ = rank_of(np.array([0.5, np.nan, 0.9]), [1])
        assert ranks[0] == 3

    def test_mutual_rank_and_percentile(self):
        assert mutual_rank(np.array([2, 4])) == 3.0
        assert abs(percentile_from_rank(1, 101) - 1.0) < 1e-12
        assert abs(percentile_from_rank(101, 101) - 0.0) < 1e-12


# ---------------------------------------------------------------------------
class TestTechnicalResidualisation:
    def test_removes_a_pure_technical_driver(self):
        """Genes driven only by protocol must lose that correlation."""
        rng = np.random.default_rng(11)
        n = 60
        protocol = np.array([1.0] * 30 + [0.0] * 30)
        genes = np.vstack([
            protocol * 5.0 + rng.normal(0, 0.1, n),      # technical only
            protocol * 5.0 + rng.normal(0, 0.1, n),      # technical only
            rng.normal(0, 1, n),                         # noise
        ])
        mat = pd.DataFrame(np.expm1(np.clip(genes, 0, None)))   # keep non-negative
        meta = pd.DataFrame({
            "study": ["S"] * n,
            "inferred_protocol_task1": np.where(protocol == 1, "polyA_likely",
                                                "rRNA_depleted_likely"),
            "chloroplast_read_frac": np.zeros(n),
            "rrna_read_frac": np.zeros(n),
        })
        raw = corr_global(mat, np.array([0]), np.array([1]), "log2")[0]
        resid = residualize_technical(mat, meta, include_study=False)
        Z = standardize_rows(resid)
        part = float(Z[0] @ Z[1])
        assert abs(raw) > 0.8, raw
        assert abs(part) < 0.5, part

    def test_edge_attenuation_definition(self):
        assert abs(edge_attenuation(np.array([0.8]), np.array([0.4]))[0] - 0.5) < 1e-12
        assert abs(edge_attenuation(np.array([0.8]), np.array([0.0]))[0] - 1.0) < 1e-12
        assert abs(edge_attenuation(np.array([0.8]), np.array([0.8]))[0] - 0.0) < 1e-12


# ---------------------------------------------------------------------------
class TestTopEdges:
    def test_finds_the_strongest_pairs(self):
        R = np.array([[1.0, 0.9, 0.1],
                      [0.9, 1.0, 0.2],
                      [0.1, 0.2, 1.0]])
        ii, jj = top_edge_pairs(R, 1)
        assert list(zip(ii, jj)) == [(0, 1)]

    def test_returns_all_when_asked_for_more(self):
        R = np.eye(3) + 0.1
        ii, jj = top_edge_pairs(R, 100)
        assert len(ii) == 3


# ---------------------------------------------------------------------------
class TestExpressionFilter:
    def test_keeps_only_genes_above_threshold(self):
        mat = pd.DataFrame(
            [[5.0] * 12,          # always expressed
             [0.0] * 9 + [5.0] * 3,   # expressed in only 3 samples
             [2.0] * 10 + [0.0] * 2],
            index=["g1", "g2", "g3"])
        kept = filter_expressed(mat, min_tpm=1.0, min_samples=10)
        assert list(kept.index) == ["g1", "g3"]

    def test_boundary_is_inclusive(self):
        mat = pd.DataFrame([[1.0] * 10 + [0.0] * 2], index=["g"])
        assert len(filter_expressed(mat, 1.0, 10)) == 1


# ---------------------------------------------------------------------------
class TestPairCorr:
    def test_empty_pair_list(self):
        Z = standardize_rows(np.random.default_rng(12).random((3, 5)))
        out = pair_corr(Z, np.array([], dtype=int), np.array([], dtype=int))
        assert out.shape == (0,)
