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


# ===========================================================================
# T18: locked default mode, study weighting, joint-767 harmonisation
# ===========================================================================
from scripts.sandbox.coexpr.coexpr_engine import (  # noqa: E402
    WEIGHTING_SCHEMES,
    study_weight,
)
from scripts.sandbox.coexpr.m4_engine import (  # noqa: E402
    DEFAULT_COEXPR_MODE,
    DEFAULT_STUDY_WEIGHTING,
    MODE_WEIGHTS,
    STRICT_LOW_ARTIFACT_MODE,
    m4b_from_parts,
)
from scripts.sandbox.coexpr.joint_engine import (  # noqa: E402
    WithinStudyModel,
    base_gene_id,
    counts_to_cpm,
    harmonize_aws_gse,
    load_joint_metadata,
    weight_share_summary,
)


class TestLockedDefaultMode:
    def test_default_is_m4b_w50(self):
        assert DEFAULT_COEXPR_MODE == "m4b_w50"
        assert STRICT_LOW_ARTIFACT_MODE == "m4b_w25"
        assert MODE_WEIGHTS[DEFAULT_COEXPR_MODE] == 0.5
        assert MODE_WEIGHTS[STRICT_LOW_ARTIFACT_MODE] == 0.25
        assert DEFAULT_STUDY_WEIGHTING in WEIGHTING_SCHEMES

    def test_m4b_from_parts_uses_mode_weight(self):
        r2 = np.array([0.2, -0.4, 0.7])
        r3 = np.array([0.5, 0.1, -0.2])
        assert np.allclose(m4b_from_parts(r2, r3),
                           combine_fisher(r2, r3, 0.5), atol=1e-12)
        assert np.allclose(m4b_from_parts(r2, r3, "m4b_w25"),
                           combine_fisher(r2, r3, 0.25), atol=1e-12)

    def test_unknown_mode_raises(self):
        with pytest.raises(ValueError):
            m4b_from_parts(np.array([0.1]), np.array([0.2]), "m9")


class TestStudyWeight:
    def test_linear_sqrt_capped(self):
        assert study_weight(10, "linear_df") == 7.0
        assert abs(study_weight(10, "sqrt_df") - np.sqrt(7.0)) < 1e-12
        assert study_weight(10, "capped_df") == 7.0
        assert study_weight(100, "linear_df") == 97.0
        assert abs(study_weight(100, "sqrt_df") - np.sqrt(97.0)) < 1e-12
        assert study_weight(100, "capped_df") == 25.0

    def test_n_le_three_gets_zero(self):
        for n in (0, 2, 3):
            for scheme in WEIGHTING_SCHEMES:
                assert study_weight(n, scheme) == 0.0

    def test_unknown_scheme_raises(self):
        with pytest.raises(ValueError):
            study_weight(10, "bogus")

    def test_capped_never_exceeds_linear(self):
        for n in (5, 20, 100, 507):
            assert study_weight(n, "capped_df") <= study_weight(n, "linear_df")
            assert study_weight(n, "sqrt_df") <= study_weight(n, "linear_df")


class TestWeightingInvariance:
    def test_study_scale_offset_invariance_all_schemes(self):
        """A study-wide positive scale/offset must not change M3 for any scheme."""
        rng = np.random.default_rng(31)
        meta = pd.DataFrame({"study": ["A"] * 6 + ["B"] * 25})
        X = rng.random((5, 31)) * 100
        Y = X.copy()
        Y[:, 6:] = Y[:, 6:] * 37.0 + 500.0
        i = np.array([0, 1, 2])
        j = np.array([3, 4, 0])
        for scheme in WEIGHTING_SCHEMES:
            a, used_a = corr_within_study(pd.DataFrame(X), meta, i, j,
                                          min_n=4, weighting=scheme)
            b, used_b = corr_within_study(pd.DataFrame(Y), meta, i, j,
                                          min_n=4, weighting=scheme)
            assert used_a == used_b == 2
            assert np.allclose(a, b, atol=1e-9)

    def test_weights_matter_when_studies_disagree(self):
        rng = np.random.default_rng(32)
        n_a, n_b = 5, 40
        t_a = np.linspace(0, 1, n_a)
        t_b = np.linspace(0, 1, n_b)
        x_a0 = t_a + rng.normal(0, 0.01, n_a)
        x_a1 = t_a + rng.normal(0, 0.01, n_a)
        x_b0 = t_b + rng.normal(0, 0.01, n_b)
        x_b1 = (1 - t_b) + rng.normal(0, 0.01, n_b)
        X = np.vstack([np.concatenate([x_a0, x_b0]),
                       np.concatenate([x_a1, x_b1])])
        meta = pd.DataFrame({"study": ["A"] * n_a + ["B"] * n_b})
        i, j = np.array([0]), np.array([1])
        vals = {}
        for scheme in WEIGHTING_SCHEMES:
            r, _ = corr_within_study(pd.DataFrame(X), meta, i, j,
                                     min_n=4, weighting=scheme)
            vals[scheme] = float(r[0])
        # linear lets the large study (r ~ -1) dominate; sqrt and capped are
        # pulled back toward the small positive study.
        assert vals["sqrt_df"] > vals["linear_df"]
        assert vals["capped_df"] > vals["linear_df"]
        assert not np.isclose(vals["sqrt_df"], vals["linear_df"])

    def test_within_study_model_matches_corr_within_study(self):
        rng = np.random.default_rng(33)
        meta = pd.DataFrame({"study": ["A"] * 6 + ["B"] * 10})
        X = pd.DataFrame(rng.random((8, 16)) * 50)
        model = WithinStudyModel(X, meta)
        i, j = np.array([0, 1]), np.array([2, 3])
        for scheme in WEIGHTING_SCHEMES:
            got = model.pair_r(i, j, scheme)
            want, _ = corr_within_study(X, meta, i, j, min_n=4,
                                        weighting=scheme)
            assert np.allclose(got, want, atol=1e-12)

    def test_mega_study_weight_share_is_compressed(self):
        rng = np.random.default_rng(34)
        meta = pd.DataFrame({"study": ["MEGA"] * 30 + ["s1"] * 4 + ["s2"] * 4
                             + ["s3"] * 4 + ["s4"] * 4 + ["s5"] * 4})
        model = WithinStudyModel(pd.DataFrame(rng.random((3, len(meta))) * 10),
                                 meta)
        shares = weight_share_summary(model, mega_study="MEGA")
        assert np.isclose(shares["linear_df"]["mega_study_share"], 27 / 32,
                          atol=1e-3)
        assert np.isclose(shares["capped_df"]["mega_study_share"], 25 / 30,
                          atol=1e-3)
        assert shares["sqrt_df"]["mega_study_share"] < shares["linear_df"]["mega_study_share"]


class TestScaleInvarianceGuard:
    def test_m2_invariant_to_common_monotone_transform(self):
        rng = np.random.default_rng(35)
        X = pd.DataFrame(rng.random((5, 20)) * 10)
        i, j = np.array([0, 1, 2]), np.array([3, 4, 0])
        a = corr_global(X, i, j, "rank")
        b = corr_global(X ** 2, i, j, "rank")
        assert np.allclose(a, b, atol=1e-12)


class TestJointHarmonisation:
    def _write_fixtures(self, tmp_path):
        aws = pd.DataFrame({
            "GSM1": [10.0, 2.0, 5.0],
            "GSM2": [8.0, 1.0, 4.0],
        }, index=["Solyc01g000010.1.1", "Solyc02g000020.2.1",
                  "Solyc03g000030.3.1"])
        aws.index.name = "transcript_id"
        aws.to_csv(tmp_path / "aws.tsv.gz", sep="\t", compression="gzip")

        gse = pd.DataFrame({
            "s1": [100, 200, 300],
            "s2": [50, 60, 70],
            "s3": [10, 20, 30],       # total 60 < 100 -> must be filtered out
        }, index=["Solyc01g000010.4", "Solyc02g000020.1", "Solyc09g000090.1"])
        gse.index.name = "gene"
        gse.to_csv(tmp_path / "gse.tsv.gz", sep="\t", compression="gzip")
        return tmp_path / "aws.tsv.gz", tmp_path / "gse.tsv.gz"

    def test_base_gene_id(self):
        assert base_gene_id("Solyc04g012020.4.1") == "Solyc04g012020"
        assert base_gene_id("Solyc04g012020.3") == "Solyc04g012020"
        assert base_gene_id("Solyc04g012020") == "Solyc04g012020"

    def test_cpm_columns_sum_to_1e6(self):
        counts = pd.DataFrame({"a": [10.0, 30.0], "b": [5.0, 5.0]},
                              index=["g1", "g2"])
        cpm = counts_to_cpm(counts)
        assert np.allclose(cpm.sum(axis=0).to_numpy(), 1e6)
        with pytest.raises(ValueError):
            counts_to_cpm(pd.DataFrame({"a": [0.0, 0.0]}))

    def test_harmonise_intersection_cpm_and_zero_nan(self, tmp_path):
        aws_path, gse_path = self._write_fixtures(tmp_path)
        harm = harmonize_aws_gse(aws_path, gse_path, min_total_reads=100)
        s = harm["summary"]
        assert s["genes_intersection"] == 2
        assert s["aws_samples"] == 2 and s["gse_samples"] == 2
        assert s["joint_samples"] == 4
        assert s["joint_nan_cells"] == 0
        assert s["gse_depth"]["n_samples_kept"] == 2
        assert s["gse_depth"]["n_dropped_below_min"] == 1
        # CPM was computed on the full GSE151451 matrix, then subset to the
        # gene intersection, so the subset column sums are proportional to the
        # intersection's share of each sample's total counts.
        assert np.allclose(harm["gse"].sum(axis=0).to_numpy(),
                           [300 / 600 * 1e6, 110 / 180 * 1e6], atol=1e-3)
        assert harm["joint"].shape == (2, 4)
        assert harm["depth"]["n_samples_kept"] == 2

    def test_joint_metadata_labels(self, tmp_path):
        canon = pd.DataFrame({
            "gsm": ["GSM1", "GSM2"], "gse": ["GSE1", "GSE2"],
            "tissue_v2": ["leaf", "root"],
        })
        cpath = tmp_path / "canon.csv"
        canon.to_csv(cpath, index=False)
        meta = load_joint_metadata(["GSM1", "GSM2"], ["s1", "s2"], cpath)
        assert list(meta["sample_id"]) == ["GSM1", "GSM2", "s1", "s2"]
        assert list(meta["cohort"]) == ["aws", "aws", "gse151451", "gse151451"]
        assert list(meta["study"]) == ["GSE1", "GSE2", "GSE151451", "GSE151451"]
        assert list(meta["tissue_v2"]) == ["leaf", "root", "fruit", "fruit"]


# ===========================================================================
# T18 v2 (audit-revised): M3 zero-variance nan_mask, matched-K, in-fold LOSO
# ===========================================================================
from scripts.sandbox.coexpr.run_t18_audit import (  # noqa: E402
    matched_k_metrics,
    replication_metrics,
    top_k_indices,
)
from scripts.sandbox.coexpr.run_real260_loso import (  # noqa: E402
    select_fold_features,
)


class TestM3ZeroVarianceNaNMask:
    @staticmethod
    def _fixture():
        rng = np.random.default_rng(42)
        n_per = 5
        X = rng.normal(size=(4, 3 * n_per))
        X[0, 0:n_per] = 7.0            # gene 0 zero-variance in study A
        X[2, 0:2 * n_per] = 3.0        # gene 2 zero-variance in studies A and B
        mat = pd.DataFrame(X, index=["g0", "g1", "g2", "g3"])
        meta = pd.DataFrame({"study": ["A"] * n_per + ["B"] * n_per + ["C"] * n_per})
        return mat, meta

    @staticmethod
    def _study_r(mat, meta, study, i, j):
        idx = np.where(meta["study"].to_numpy() == study)[0]
        Z = standardize_rows(rank_rows(mat.to_numpy(float)[:, idx]))
        return float(pair_corr(Z, np.array([i]), np.array([j]))[0])

    def test_pair_supported_by_2_valid_studies_is_renormalised(self):
        mat, meta = self._fixture()
        i, j = np.array([0]), np.array([1])
        r_legacy, used_l = corr_within_study(
            mat, meta, i, j, min_n=4, zero_var_mode="legacy_zero_fill")
        r_fix, used_f = corr_within_study(
            mat, meta, i, j, min_n=4, zero_var_mode="nan_mask")
        assert used_l == used_f == 3
        r_b = self._study_r(mat, meta, "B", 0, 1)
        r_c = self._study_r(mat, meta, "C", 0, 1)
        w2 = np.array([float(study_weight(5, "linear_df")),
                       float(study_weight(5, "linear_df"))])
        want_fix = fisher_aggregate(np.array([[r_b], [r_c]]), w2,
                                    min_studies=2)[0]
        want_legacy = fisher_aggregate(
            np.array([[0.0], [r_b], [r_c]]),
            np.array([2.0, 2.0, 2.0]))[0]
        assert np.allclose(r_fix[0], want_fix, atol=1e-12)
        assert np.allclose(r_legacy[0], want_legacy, atol=1e-12)
        assert not np.isclose(r_fix[0], r_legacy[0])

    def test_pair_with_one_valid_study_is_nan(self):
        mat, meta = self._fixture()
        i, j = np.array([0]), np.array([2])
        r_fix, _ = corr_within_study(mat, meta, i, j, min_n=4,
                                     zero_var_mode="nan_mask")
        r_legacy, _ = corr_within_study(mat, meta, i, j, min_n=4,
                                        zero_var_mode="legacy_zero_fill")
        assert np.isnan(r_fix[0])
        assert np.isfinite(r_legacy[0])

    def test_invalid_zero_var_mode_raises(self):
        mat, meta = self._fixture()
        with pytest.raises(ValueError):
            corr_within_study(mat, meta, np.array([0]), np.array([1]),
                              zero_var_mode="bogus")

    def test_full_pair_matrix_matches_pair_api(self):
        mat, meta = self._fixture()
        full_fix = full_pair_matrix(
            mat, "M3_phytoanchor_within_study_meta", meta,
            zero_var_mode="nan_mask")
        full_leg = full_pair_matrix(
            mat, "M3_phytoanchor_within_study_meta", meta,
            zero_var_mode="legacy_zero_fill")
        pair_fix, _ = corr_within_study(
            mat, meta, np.array([0]), np.array([1]), min_n=4,
            zero_var_mode="nan_mask")
        pair_leg, _ = corr_within_study(
            mat, meta, np.array([0]), np.array([1]), min_n=4,
            zero_var_mode="legacy_zero_fill")
        assert np.allclose(full_fix[0, 1], pair_fix[0], atol=1e-12)
        assert np.allclose(full_leg[0, 1], pair_leg[0], atol=1e-12)
        assert np.isnan(full_fix[0, 2])

    def test_fisher_aggregate_min_studies(self):
        rs = np.array([[0.5], [np.nan], [0.2]])
        w = np.array([1.0, 1.0, 1.0])
        two = fisher_aggregate(rs, w, min_studies=2)
        three = fisher_aggregate(rs, w, min_studies=3)
        assert np.isfinite(two[0])
        assert np.isnan(three[0])


class TestMatchedKEvaluation:
    def test_top_k_ignores_nan_and_takes_abs(self):
        r = np.array([0.99, -0.95, 0.1, np.nan, 0.5, -0.2])
        assert list(top_k_indices(r, 3)) == [0, 1, 4]
        assert len(top_k_indices(r, 100)) == 5
        assert len(top_k_indices(np.array([np.nan, np.nan]), 1)) == 0

    def test_matched_k_metrics_axes(self):
        r = np.linspace(1.0, 0.1, 10)
        r[7] = np.nan
        r_part_a = 0.2 * r       # attenuation 0.8 (technical-only axis)
        r_part_b = 0.6 * r       # attenuation 0.4 (inter-study axis)
        m = matched_k_metrics(r, r_part_a, r_part_b, k=5)
        assert m["n_edges"] == 5
        assert m["axisA_frac_technical_only_gt0.5"] == 1.0
        assert m["axisB_frac_interstudy_gt0.5"] == 0.0
        assert abs(m["axisA_median_attenuation"] - 0.8) < 1e-9
        assert abs(m["axisB_median_attenuation"] - 0.4) < 1e-9

    def test_same_k_gives_equal_edge_count(self):
        rng = np.random.default_rng(1)
        ra, rb = rng.normal(size=100), rng.normal(size=100)
        ma = matched_k_metrics(ra, 0.5 * ra, 0.7 * ra, k=20)
        mb = matched_k_metrics(rb, 0.5 * rb, 0.7 * rb, k=20)
        assert ma["n_edges"] == mb["n_edges"] == 20

    def test_replication_metrics(self):
        r_aws = np.array([0.8, 0.6, -0.5, 0.4])
        r_ext = np.array([0.5, -0.4, 0.2, -0.35])
        m = replication_metrics(r_aws, r_ext)
        assert m["n_tested"] == 4
        assert m["sign_concordance_rate"] == 0.25
        assert m["replication_rate"] == 0.25
        assert abs(m["median_external_abs_r_replicated"] - 0.5) < 1e-9


class TestInFoldLOSOZeroLeakage:
    def test_feature_selection_ignores_held_out_study(self):
        # 10 genes x 20 samples; samples 0..11 are training, 12..19 held-out.
        X = np.ones((10, 20))
        X[0, :12] = np.linspace(1.0, 100.0, 12)     # top variance in training
        X[1, :12] = np.linspace(1.0, 2.0, 12)       # low variance in training
        X[1, 12:] = np.linspace(500.0, 1000.0, 8)   # huge variance only in test
        sel_train = select_fold_features(X[:, :12], 1, min_tpm=1.0,
                                         min_samples=10)
        assert sel_train[0] == 0
        # Mutating held-out samples must not change the training-only selection.
        X2 = X.copy()
        X2[:, 12:] = 0.0
        sel_train2 = select_fold_features(X2[:, :12], 1, min_tpm=1.0,
                                          min_samples=10)
        assert np.array_equal(sel_train, sel_train2)
        # Deliberately leaking held-out samples would pick gene 1 instead.
        sel_leaky = select_fold_features(X, 1, min_tpm=1.0, min_samples=10)
        assert sel_leaky[0] == 1

    def test_expression_filter_uses_training_samples(self):
        X = np.ones((5, 20))
        X[2, :12] = 0.5        # below TPM 1 in all training samples
        X[2, 12:] = 1000.0     # high in held-out samples only
        sel = select_fold_features(X[:, :12], 5, min_tpm=1.0,
                                   min_samples=10)
        assert 2 not in sel
