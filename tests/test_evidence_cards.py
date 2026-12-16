"""T19 tests: canonical study dedup + structured evidence-card statistics."""

from __future__ import annotations

import numpy as np
import pandas as pd

from scripts.sandbox.coexpr import evidence_cards as ec
from scripts.sandbox.coexpr import study_dedup as sd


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
