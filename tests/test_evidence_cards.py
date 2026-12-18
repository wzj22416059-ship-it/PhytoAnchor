"""T19 tests: canonical study dedup + structured evidence-card statistics."""

from __future__ import annotations

import numpy as np
import pandas as pd

from scripts.sandbox.coexpr import evidence_cards as ec
from scripts.sandbox.coexpr import study_dedup as sd
from scripts.sandbox.qc.preflight_selfaudit import (
    check_report_text,
    check_retraction_guard,
)


class TestCanonicalStudyDedup:
    def test_super_and_subseries_merge_into_one_study(self):
        sets = {
            "g1": ["GSE1", "GSE2"],
            "g2": ["GSE1", "GSE2"],
            "g3": ["GSE2"],
            "g4": ["GSE3"],
            "g5": [],
        }
        mapping = sd.canonical_study_assignment(sets)
        # GSE2 contains all three overlapping GSMs -> canonical broad series.
        assert mapping["g1"] == mapping["g2"] == mapping["g3"] == "GSE2"
        assert mapping["g4"] == "GSE3"
        assert mapping["g5"].startswith("UNASSIGNED_")
        # Dict insertion order cannot change the assignment.
        rev = {k: sets[k] for k in reversed(list(sets))}
        assert sd.canonical_study_assignment(rev) == mapping

    def test_actual_260_audit_and_ten_shuffles(self):
        audit = sd.audit_multi_gse_260()
        assert len(audit) == 35
        assert (audit["n_gse"] > 1).all()
        # Every GSM's full GSE set is inside its canonical component's GSE set.
        for row in audit.itertuples(index=False):
            members = set(str(row.gse_memberships).split(";"))
            component = set(str(row.canonical_study_gses).split(";"))
            assert members.issubset(component)
        # There are six multi-GSE components among the 35 audited GSMs.
        assert audit["canonical_study"].nunique() == 6

        check = sd.row_shuffle_invariance(n_shuffles=10, seed=20261216)
        assert check["n_samples"] == 260
        assert check["n_canonical_studies"] == 64
        assert check["identical_mapping"] is True
        assert check["identical_study_count"] is True
        assert check["identical_partition"] is True
        assert len(check["per_shuffle"]) == 10
        assert all(x["mapping_equal"] for x in check["per_shuffle"])

    def test_full_map_has_64_studies(self):
        full = sd.canonical_study_table_260()
        assert len(full) == 260
        assert full["canonical_study"].nunique() == 64
        assert set(full["n_gse"].unique()) == {1, 2}

    def test_single_gsm_bridge_and_unassigned_warnings_are_exposed(self):
        sets = {
            "g1": ["GSE1", "GSE2"],
            "g2": ["GSE1"],
            "g3": ["GSE2"],
            "g4": [],
        }
        comps = sd.canonical_study_gse_map(sets)
        # IDs are unchanged: the broad component is still named GSE1 by
        # lexicographic tie-break / broad-series rule.
        assert set(comps) == {"GSE1"}
        comp = comps["GSE1"]
        assert comp["bridge_gsm_count"] == 1
        assert any("single bridge GSM" in w for w in comp["warnings"])
        report = sd.study_boundary_report(sets)
        assert any("UNASSIGNED_g4" in w for w in report["warnings"])
        assert report["unassigned_gsms"] == ["g4"]

    def test_multi_gsm_bridge_does_not_get_single_bridge_warning(self):
        sets = {"g1": ["GSE1", "GSE2"], "g2": ["GSE1", "GSE2"], "g3": ["GSE1"]}
        comps = sd.canonical_study_gse_map(sets)
        comp = next(iter(comps.values()))
        assert comp["bridge_gsm_count"] == 2
        assert comp["warnings"] == []


class TestEffectiveStudyCount:
    def test_specified_example_is_approximately_1_23(self):
        weights = np.array([0.90] + [0.01] * 10, dtype=float)
        got = ec.effective_study_count(weights)
        assert np.isclose(got, 1.0 / 0.811, atol=1e-12)
        assert round(got, 2) == 1.23
        # alias used in the task text
        assert np.isclose(ec.neff(weights), got, atol=1e-15)
        assert np.isclose(ec.N_eff(weights), got, atol=1e-15)

    def test_single_study_has_neff_one(self):
        assert np.isclose(ec.effective_study_count([3.0]), 1.0)
        assert np.isnan(ec.effective_study_count([]))


class TestSimpsonConflict:
    def test_opposite_signs_flag_conflict(self):
        assert ec.simpson_conflict(0.8, -0.8) is True
        assert ec.simpson_conflict(-0.8, 0.8) is True

    def test_same_or_weak_sign_does_not_flag(self):
        assert ec.simpson_conflict(0.8, 0.8) is False
        assert ec.simpson_conflict(-0.8, -0.8) is False
        # min(|r_global|, |r_within|) below 0.25 -> no conflict flag
        assert ec.simpson_conflict(0.2, -0.8) is False
        assert ec.simpson_conflict(-0.2, 0.8) is False


class TestDerSimonianLaird:
    def test_known_tau2_and_i2(self):
        # z = [0, 2, 4], equal weights: zbar=2, Q=8, df=2, C=2 -> tau2=3, I2=0.75
        res = ec.dl_heterogeneity([0.0, 2.0, 4.0], [1.0, 1.0, 1.0])
        assert np.isclose(res["tau2"], 3.0)
        assert np.isclose(res["Q"], 8.0)
        assert np.isclose(res["df"], 2.0)
        assert np.isclose(res["I2"], 0.75)
        assert np.isclose(res["I2_percent"], 75.0)
        assert res["k"] == 3

    def test_homogeneous_z_has_zero_heterogeneity(self):
        res = ec.dl_heterogeneity([1.0, 1.0, 1.0], [1.0, 1.0, 1.0])
        assert np.isclose(res["tau2"], 0.0)
        assert np.isclose(res["I2"], 0.0)

    def test_alias(self):
        assert ec.dersimonian_laird is ec.dl_heterogeneity


class TestDrop1Stability:
    def test_drop1_detects_sign_flip(self):
        rs = [0.8, 0.7, -0.9]
        res = ec.drop1_stability(rs, [1.0, 1.0, 1.0])
        assert res["n_drop1_valid"] == 3
        assert res["sign_stable_drop1"] is False
        assert res["r_within_min_drop1"] < 0.0
        assert res["r_within_max_drop1"] > 0.0

    def test_drop1_all_positive_is_sign_stable(self):
        rs = [0.8, 0.7, 0.6]
        res = ec.drop1_stability(rs, [1.0, 1.0, 1.0])
        assert res["sign_stable_drop1"] is True
        assert res["r_within_min_drop1"] > 0.0
        assert res["r_within_max_drop1"] > 0.0

    def test_invalid_studies_are_not_counted_as_drops(self):
        rs = [0.8, np.nan, -0.9, 0.7]
        res = ec.drop1_stability(rs, [1.0, 1.0, 1.0, 1.0])
        # Only the three finite studies are valid; the NaN row must not create
        # an extra "drop" equal to the full estimate.
        assert res["n_drop1_valid"] == 3
        assert res["sign_stable_drop1"] is False

    def test_no_valid_drop_is_unknown_not_stable(self):
        # Two studies give a finite full estimate, but asking for two
        # remaining studies after deletion leaves zero valid drops.  The old
        # code called this sign-stable (True); it must now be unknown (None).
        res = ec.drop1_stability([0.8, 0.7], [1.0, 1.0],
                                 min_remaining_studies=2)
        assert np.isfinite(ec._drop1_matrix(np.array([[0.8], [0.7]]),
                                            [1.0, 1.0], 2)["full"][0])
        assert res["n_drop1_valid"] == 0
        assert res["sign_stable_drop1"] is None
        assert np.isnan(res["r_within_min_drop1"])
        assert np.isnan(res["r_within_max_drop1"])


class TestMultiManifestMembership:
    def test_manifest_list_is_unioned(self):
        canon = pd.DataFrame({"gsm": ["g1"], "gse": ["GSE1"],
                              "tissue_v2": ["leaf"]})
        m1 = pd.DataFrame({"gsm": ["g1", "g2"], "gse": ["GSE2", "GSE2"]})
        m2 = pd.DataFrame({"gsm": ["g2"], "gse": ["GSE3"]})
        sets = sd.collect_gsm_gse_sets(canon, [m1, m2])
        assert set(sets["g1"]) == {"GSE1", "GSE2"}
        assert set(sets["g2"]) == {"GSE2", "GSE3"}


class TestT20SupportAwareScores:
    def test_shrunk_score_formula_and_sign(self):
        expected = 0.8 * np.sqrt(10.0 / 15.0)
        assert np.isclose(ec.shrunk_score(0.8, 10.0, 5.0), expected)
        assert np.isclose(ec.shrunk_score(-0.8, 10.0, 5.0), -expected)
        assert np.isclose(ec.shrunk_score(0.8, 10.0), expected)
        assert ec.shrunk_score(0.8, 0.0, 5.0) == 0.0
        assert np.isnan(ec.shrunk_score(np.nan, 10.0, 5.0))

    def test_lcb90_is_conservative_magnitude_bound(self):
        r, sw, ne, t2 = 0.6, 20.0, 15.0, 0.04
        se = np.sqrt(1.0 / sw + t2 / ne)
        expected = np.tanh(abs(np.arctanh(r)) - ec.Z90 * se)
        got = ec.within_study_lcb90(r, sw, ne, t2)
        assert np.isclose(got, expected)
        assert got < abs(r)
        # Negative r has the same non-negative magnitude lower bound.
        assert np.isclose(ec.within_study_lcb90(-r, sw, ne, t2), got)
        # Interval crossing zero clamps to zero.
        assert ec.within_study_lcb90(0.05, 4.0, 3.0, 0.5) == 0.0


class TestT20EvidenceTiers:
    @staticmethod
    def _frame(rows):
        return pd.DataFrame(rows)

    def test_tiers_and_conflict_override(self):
        base = {
            "simpson_conflict": False,
            "missing_reason": "OK",
            "sign_stable_drop1": True,
            "N_eff": 20.0,
            "r_within": 0.5,
            "r_within_lcb90": 0.4,
            "n_valid_studies": 10,
        }
        df = self._frame([
            base,
            dict(base, r_within=-0.5),
            dict(base, N_eff=6.0, r_within=0.4, n_valid_studies=8),
            dict(base, N_eff=4.0, r_within=0.3, n_valid_studies=5),
            dict(base, N_eff=3.0, r_within=0.3, n_valid_studies=4),
            dict(base, simpson_conflict=True),
            dict(base, missing_reason="too_few_studies"),
        ])
        got = ec.assign_evidence_tier(df).tolist()
        assert got == ["GOLD", "GOLD", "SILVER", "BRONZE",
                       "LOW_SUPPORT", "CONFLICT", "LOW_SUPPORT"]


class TestT20Annotations:
    def test_go_loader(self, tmp_path):
        p = tmp_path / "toy.gmt"
        p.write_text(
            "GO:0000001\tterm one\tSolycA\tSolycB\n"
            "GO:0000002\tterm two\tSolycB\n",
            encoding="utf-8")
        got = ec.load_go_gene_terms(p)
        assert got["SolycB"] == ["GO:0000001|term one",
                                 "GO:0000002|term two"]

    def test_gse151451_is_loaded_as_external(self, tmp_path):
        counts = pd.DataFrame({
            "s1": [20_000, 20_000, 20_000],
            "s2": [10_000, 20_000, 30_000],
            "s3": [30_000, 10_000, 20_000],
            "low": [100, 100, 100],
        }, index=["SolycA", "SolycB", "SolycC"])
        p = tmp_path / "gse.tsv.gz"
        counts.to_csv(p, sep="\t", compression="gzip")
        got = ec.load_gse151451_ranked(p, genes=["SolycA", "SolycB", "SolycC"])
        assert got["genes"] == ["SolycA", "SolycB", "SolycC"]
        assert got["depth"]["n_samples_total"] == 4
        assert got["depth"]["n_samples_kept"] == 3
        assert got["Z"].shape == (3, 3)


class TestRetractionGuard:
    def test_false_slasat1_claim_is_flagged(self):
        res = check_retraction_guard("Solyc12g006820 is a SlASAT1 candidate.")
        assert not res["ok"]
        assert res["problems"][0]["line"] == 1

    def test_negated_statements_pass(self):
        for text in [
            "Solyc12g006820 is NOT SlASAT1.",
            "Solyc12g006820 != SlASAT1.",
            "Solyc12g006820 was retracted as a SlASAT1 candidate.",
            "Solyc12g006820 不是 SlASAT1 候选。",
        ]:
            assert check_retraction_guard(text)["ok"], text

    def test_report_scan_integrates_guard(self):
        assert not check_report_text(
            "Solyc12g006820 is a SlASAT1 candidate.")["ok"]
