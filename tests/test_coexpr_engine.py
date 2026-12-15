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


# ===========================================================================
# T17 M4 hybrids
# ===========================================================================
from scripts.sandbox.coexpr.m4_engine import (  # noqa: E402
    TECH_NUMERIC,
    WithinOrganM3,
    combine_fisher,
    combine_rank_consensus,
    m4a_standardized,
    residualize_tech,
    tech_design,
)


def _m4_meta(n: int = 24, seed: int = 21) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    return pd.DataFrame({
        "study": ["A"] * (n // 2) + ["B"] * (n - n // 2),
        "tissue_v2": (["leaf"] * (n // 3) + ["fruit"] * (n // 3)
                      + ["root"] * (n - 2 * (n // 3))),
        "inferred_protocol_task1": (["polyA_likely"] * (n // 2)
                                    + ["rRNA_depleted_likely"] * (n - n // 2)),
        "chloroplast_read_frac": rng.random(n),
        "rrna_read_frac": rng.random(n),
        "salmon_percent_mapped": rng.random(n) * 100,
        "fastp_gc_content": rng.random(n),
    })


class TestM4aTechResidual:
    def test_design_has_no_study_or_organ_columns(self):
        """M4a must preserve study/organ biology, only remove measured tech."""
        meta = _m4_meta()
        D = tech_design(meta)
        assert D.shape[0] == len(meta)
        # intercept + 1 protocol dummy + len(TECH_NUMERIC) covariates
        assert D.shape[1] == 1 + 1 + len(TECH_NUMERIC)

    def test_removes_protocol_effect_but_keeps_biology(self):
        rng = np.random.default_rng(22)
        n = 200
        protocol = np.array([1.0] * 100 + [0.0] * 100)
        biology = rng.random(n) * 3.0
        genes = np.vstack([
            biology + protocol * 10.0 + rng.normal(0, 0.01, n),
            biology + protocol * 10.0 + rng.normal(0, 0.01, n),
        ])
        mat = pd.DataFrame(np.expm1(genes))
        meta = _m4_meta(n)
        meta["inferred_protocol_task1"] = np.where(
            protocol == 1, "polyA_likely", "rRNA_depleted_likely")
        meta["chloroplast_read_frac"] = 0.0
        meta["rrna_read_frac"] = 0.0
        meta["salmon_percent_mapped"] = 80.0
        meta["fastp_gc_content"] = 0.4
        Z = m4a_standardized(mat, meta)
        # the two genes share the biology term, so after residualising the
        # protocol the correlation should stay near 1
        assert Z.shape[0] == 2
        assert float(Z[0] @ Z[1]) > 0.999

    def test_removes_pure_protocol_confounding(self):
        """Two genes driven only by library protocol must lose their correlation."""
        rng = np.random.default_rng(28)
        n = 200
        protocol = np.array([1.0] * 100 + [0.0] * 100)
        genes = np.vstack([
            protocol * 10.0 + rng.normal(0, 0.05, n),
            protocol * 10.0 + rng.normal(0, 0.05, n),
        ])
        mat = pd.DataFrame(np.expm1(genes))
        meta = _m4_meta(n)
        meta["inferred_protocol_task1"] = np.where(
            protocol == 1, "polyA_likely", "rRNA_depleted_likely")
        meta["chloroplast_read_frac"] = 0.0
        meta["rrna_read_frac"] = 0.0
        meta["salmon_percent_mapped"] = 80.0
        meta["fastp_gc_content"] = 0.4
        raw_r = float(corr_global(mat, np.array([0]), np.array([1]), "log2")[0])
        Z = m4a_standardized(mat, meta)
        resid_r = float(Z[0] @ Z[1])
        assert abs(raw_r) > 0.9
        assert abs(resid_r) < 0.3

    def test_no_protocol_confounding_leaves_correlation_unchanged(self):
        rng = np.random.default_rng(23)
        n = 150
        X = rng.random((4, n)) * 50
        mat = pd.DataFrame(X)
        meta = _m4_meta(n)
        meta["chloroplast_read_frac"] = 0.0
        meta["rrna_read_frac"] = 0.0
        meta["salmon_percent_mapped"] = 80.0
        meta["fastp_gc_content"] = 0.4
        Z = m4a_standardized(mat, meta)
        assert np.allclose(np.diag(Z @ Z.T), 1.0, atol=1e-9)

    def test_residualize_shape_and_finite(self):
        rng = np.random.default_rng(24)
        mat = pd.DataFrame(rng.random((5, 24)) * 100)
        meta = _m4_meta()
        R = residualize_tech(mat, meta)
        assert R.shape == (24, 5)
        assert np.all(np.isfinite(R))

    def test_meta_length_mismatch_raises(self):
        mat = pd.DataFrame(np.ones((2, 5)))
        meta = _m4_meta(24)
        with pytest.raises(ValueError):
            residualize_tech(mat, meta)


class TestM4bConsensus:
    def test_weight_one_returns_clipped_first(self):
        r = np.array([0.2, -0.4, 0.7])
        assert np.allclose(combine_fisher(r, np.zeros(3), 1.0), r, atol=1e-12)
        assert np.allclose(combine_fisher(np.zeros(3), r, 0.0), r, atol=1e-12)

    def test_weight_half_is_between(self):
        r = combine_fisher(np.array([0.2, -0.4]), np.array([0.6, 0.2]), 0.5)
        assert 0.2 < r[0] < 0.6
        assert -0.4 < r[1] < 0.2

    def test_extreme_values_are_clipped_and_finite(self):
        out = combine_fisher(np.array([1.0, -1.0]), np.array([1.0, -1.0]), 0.5)
        assert np.all(np.isfinite(out))
        assert np.all(np.abs(out) <= 0.9999)

    def test_rank_consensus_is_min_of_percentiles(self):
        out = combine_rank_consensus(np.array([1.0, 2.0, 3.0]),
                                     np.array([3.0, 2.0, 1.0]))
        assert np.all(out >= 0) and np.all(out <= 1)
        # the middle item is top in neither ranking, so its min percentile is 0.5
        assert abs(out[1] - 0.5) < 1e-12

    def test_rank_consensus_preserves_order_when_agreeing(self):
        out = combine_rank_consensus(np.array([3.0, 2.0, 1.0]),
                                     np.array([3.0, 2.0, 1.0]))
        assert out[0] >= out[1] >= out[2]


class TestM4cWithinOrgan:
    def test_uses_only_qualifying_organ_studies(self):
        rng = np.random.default_rng(25)
        n = 20
        meta = pd.DataFrame({
            "study": ["A"] * 10 + ["B"] * 10,
            "tissue_v2": ["leaf"] * 7 + ["fruit"] * 3 + ["fruit"] * 9 + ["root"] * 1,
        })
        mat = pd.DataFrame(rng.random((4, n)) * 50)
        leaf = WithinOrganM3(mat, meta, "leaf", min_study_n=4)
        assert leaf.n_studies == 1          # A has 7 leaf; B has 0 leaf
        assert leaf.n_samples == 7
        fruit = WithinOrganM3(mat, meta, "fruit", min_study_n=4)
        assert fruit.n_studies == 1         # B has 9 fruit; A has 3 (<4)
        assert fruit.n_samples == 9

    def test_no_qualifying_study_gives_nan(self):
        rng = np.random.default_rng(26)
        meta = pd.DataFrame({"study": ["A"] * 3 + ["B"] * 3,
                             "tissue_v2": ["leaf"] * 3 + ["root"] * 3})
        mat = pd.DataFrame(rng.random((3, 6)) * 10)
        leaf = WithinOrganM3(mat, meta, "leaf", min_study_n=4)
        assert leaf.n_studies == 0
        r = leaf.pair_corr(np.array([0]), np.array([1]))
        assert np.isnan(r).all()

    def test_organ_correlation_matches_manual_within_study(self):
        rng = np.random.default_rng(27)
        meta = pd.DataFrame({"study": ["A"] * 5 + ["B"] * 5,
                             "tissue_v2": ["leaf"] * 10})
        mat = pd.DataFrame(rng.random((4, 10)) * 100)
        om = WithinOrganM3(mat, meta, "leaf", min_study_n=4)
        got = om.pair_corr(np.array([0]), np.array([1]))[0]
        X = mat.to_numpy()
        rs = []
        for idx in ([0, 1, 2, 3, 4], [5, 6, 7, 8, 9]):
            Z = standardize_rows(rank_rows(X[:, idx]))
            rs.append(float(Z[0] @ Z[1]))
        want = float(np.tanh(np.mean(np.arctanh(np.clip(rs, -0.9999, 0.9999)))))
        assert abs(got - want) < 1e-10

    def test_missing_tissue_v2_raises(self):
        mat = pd.DataFrame(np.ones((2, 6)))
        meta = pd.DataFrame({"study": ["A"] * 6})
        with pytest.raises(ValueError):
            WithinOrganM3(mat, meta, "leaf")
