"""T24: exact study-level permutation receipt for the T09b primary p-value."""

from __future__ import annotations

import pandas as pd

from scripts.verify import recompute_t09b_study_permutation as perm


def test_t09b_exact_study_permutation_reproduces_812_of_864_and_12_of_630(tmp_path):
    summary = perm.run(out_dir=tmp_path)

    assert summary["clean"]["n_samples"] == 14
    assert summary["clean"]["n_studies"] == 7
    assert summary["cross_study_pairs"] == {
        "n_total": 84, "n_same_cultivar": 12, "n_different_cultivar": 72,
    }
    assert summary["statistic"]["observed_u_good"] == 812
    assert summary["statistic"]["denominator"] == 864
    assert summary["statistic"]["observed_auroc"] == 812 / 864
    assert summary["permutation"]["n_assignments"] == 630
    assert summary["permutation"]["n_tail_ge_observed"] == 12
    assert summary["permutation"]["one_sided_exact_p"] == 12 / 630
    assert summary["permutation"]["rng_used"] is False
    assert summary["one_nn_metadata"]["metadata_consistent"] is True
    assert summary["one_nn_metadata"]["n_evaluable_clean"] == 12
    assert summary["one_nn_metadata"]["n_correct_evaluable"] == 8

    table = pd.read_csv(tmp_path / "t09b_exact_permutation_630.csv")
    assert len(table) == 630
    assert table["assignment_id"].nunique() == 630
    assert table["is_observed"].sum() == 1
    assert int(table["tail_ge_observed"].sum()) == 12
    assert int(table["U_good"].max()) == 817
    assert set(table["U_good"].loc[table["tail_ge_observed"]]) == {812, 817}
