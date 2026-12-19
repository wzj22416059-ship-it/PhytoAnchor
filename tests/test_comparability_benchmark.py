"""Synthetic unit tests for the T25a M2 comparability evaluator."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

from scripts.sandbox.il_pan import evaluate_comparability_benchmark as ev
from scripts.sandbox.il_pan import parse_il_pan_quant as quant


GENES = [f"g{i}" for i in range(1, 9)]
COUNTS = {
    "S1": [1000, 500, 200, 100, 50, 20, 10, 5],
    "S2": [800, 400, 200, 100, 80, 40, 20, 10],
}
CDS = [100, 200, 300, 400, 500, 600, 700, 800]
STARTS = [1000, 50_000, 120_000, 250_000, 1_000, 80_000, 200_000, 100]
CHROMS = ["chr1", "chr1", "chr1", "chr1", "chr2", "chr2", "chr2", "chr3"]
STRATA = ["M1", "M2", "M3", "M4", "M1", "M2", "M3", "NONE"]
FACTORS = [1.0, 1.0, 3.0, 1.0, 0.25, 1.0, 4.0, 1.0]


def make_fixture():
    truth = []
    for sid in ("S1", "S2"):
        for i, gid in enumerate(GENES):
            truth.append({
                "sample_id": sid, "gene_id": gid,
                "orthogroup_id": "OG_MM" if gid in {"g5", "g6"} else f"OG_{i + 1}",
                "E_count": COUNTS[sid][i], "CDS_length_bp": CDS[i],
                "chrom": CHROMS[i], "start": STARTS[i], "end": STARTS[i] + 500,
                "homology_class": "ONE_TO_ONE", "genotype_state": "AB",
                "mismatch_stratum": STRATA[i],
                "is_true_deg": gid in {"g1", "g5"},
                "is_true_zero": False, "pav_parent": "",
            })
    arms = []
    for sid in ("S1", "S2"):
        for i, gid in enumerate(GENES):
            pred = COUNTS[sid][i] * FACTORS[i]
            good = FACTORS[i] == 1.0
            for arm in ("Two-Pass-b", "Single-Parent A"):
                row = {
                    "arm": arm, "sample_id": sid, "gene_id": gid,
                    "NumReads": pred if arm == "Two-Pass-b" else max(pred - 10.0, 0.0),
                    "TPM": 10.0 + i, "availability_status": "MEASURED",
                }
                if arm == "Two-Pass-b":
                    row.update({
                        "q_direct": 0.95 if good else 0.05,
                        "InfRV_mean": 100.0, "InfRV_var": 50.0 if good else 2000.0,
                        "p_hat": 0.99 if good else 0.01,
                    })
                arms.append(row)
    return pd.DataFrame(truth), pd.DataFrame(arms)


def test_cgcpm_exact_formula_uses_common_U_ref_expr_universe():
    truth = pd.DataFrame([
        {"sample_id": "S1", "gene_id": "g1", "E_count": 100, "CDS_length_bp": 100,
         "chrom": "chr1", "start": 1, "end": 2},
        {"sample_id": "S1", "gene_id": "g2", "E_count": 50, "CDS_length_bp": 200,
         "chrom": "chr1", "start": 300_000, "end": 300_001},
        {"sample_id": "S1", "gene_id": "g3", "E_count": 5, "CDS_length_bp": 300,
         "chrom": "chr1", "start": 600_000, "end": 600_001},
        {"sample_id": "S1", "gene_id": "g4", "E_count": 0, "CDS_length_bp": 400,
         "chrom": "chr1", "start": 900_000, "end": 900_001},
    ])
    arms = pd.DataFrame([
        {"arm": "Two-Pass-b", "sample_id": "S1", "gene_id": "g1", "NumReads": 100, "TPM": 10},
        {"arm": "Two-Pass-b", "sample_id": "S1", "gene_id": "g2", "NumReads": 0, "TPM": 0},
        {"arm": "Two-Pass-b", "sample_id": "S1", "gene_id": "g3", "NumReads": 10, "TPM": 1},
        {"arm": "Two-Pass-b", "sample_id": "S1", "gene_id": "g4", "NumReads": 0, "TPM": 0},
    ])
    df = ev.prepare_arm_frame(truth, arms, "Two-Pass-b")
    df = df.set_index("gene_id")
    # U_ref_expr = g1,g2 (E>=10): g3 (E=5) and g4 (E=0) are not in the denominator.
    assert df.loc["g1", "in_U_ref_expr"]
    assert df.loc["g2", "in_U_ref_expr"]
    assert not df.loc["g3", "in_U_ref_expr"]
    assert df.loc["g1", "cgCPM_true"] == pytest.approx(1e6 * 100 / 150)
    assert df.loc["g2", "cgCPM_true"] == pytest.approx(1e6 * 50 / 150)
    assert df.loc["g3", "cgCPM_true"] == pytest.approx(1e6 * 5 / 150)
    assert df.loc["g1", "cgCPM_hat"] == pytest.approx(1e6 * 100 / 100)
    assert df.loc["g2", "cgCPM_hat"] == pytest.approx(0.0)
    assert df.loc["g3", "cgCPM_hat"] == pytest.approx(1e6 * 10 / 100)
    assert df.loc["g1", "log2_cgcpm_true_p1"] == pytest.approx(np.log2(1e6 * 100 / 150 + 1))


def test_paralog_count_swap_is_detected_per_gene_even_when_orthogroup_sum_matches():
    truth = pd.DataFrame([
        {"sample_id": "S1", "gene_id": "p1", "orthogroup_id": "OG_P",
         "E_count": 150, "CDS_length_bp": 300, "chrom": "chr1", "start": 1, "end": 2},
        {"sample_id": "S1", "gene_id": "p2", "orthogroup_id": "OG_P",
         "E_count": 50, "CDS_length_bp": 300, "chrom": "chr1", "start": 3, "end": 4},
        {"sample_id": "S1", "gene_id": "g3", "orthogroup_id": "OG_OTHER",
         "E_count": 100, "CDS_length_bp": 300, "chrom": "chr1", "start": 600_000, "end": 600_001},
    ])
    arms = pd.DataFrame([
        {"arm": "Two-Pass-b", "sample_id": "S1", "gene_id": "p1", "NumReads": 50, "TPM": 1,
         "q_direct": 0.9},
        {"arm": "Two-Pass-b", "sample_id": "S1", "gene_id": "p2", "NumReads": 150, "TPM": 1,
         "q_direct": 0.9},
        {"arm": "Two-Pass-b", "sample_id": "S1", "gene_id": "g3", "NumReads": 100, "TPM": 1,
         "q_direct": 0.9},
    ])
    df = ev.prepare_arm_frame(truth, arms, "Two-Pass-b").set_index("gene_id")
    # Orthogroup sum is unchanged (150+50 == 50+150), but both individual genes
    # are >2x wrong and must be counted as losses for q_direct evaluation.
    assert df.loc["p1", "NumReads"] + df.loc["p2", "NumReads"] == 200
    assert df.loc["p1", "loss_cat_2x"] == 1.0
    assert df.loc["p2", "loss_cat_2x"] == 1.0
    assert df.loc["g3", "loss_cat_2x"] == 0.0
    assert df.loc["p1", "loss_cat_2x"] + df.loc["p2", "loss_cat_2x"] == 2.0


def test_b0_b3_directionality_and_loss_order():
    losses = [0.0, 0.0, 0.0, 1.0]
    good = [4.0, 3.0, 2.0, 1.0]   # high score = reliable
    bad = [1.0, 2.0, 3.0, 4.0]
    assert ev.aurc(losses, good) < ev.aurc(losses, bad)
    assert ev.baseline_aurc(losses, None, "B0") == pytest.approx(0.25)
    assert ev.baseline_aurc(losses, good, "B1") < ev.baseline_aurc(losses, bad, "B1")
    assert ev.baseline_aurc(losses, good, "B3") < ev.baseline_aurc(losses, bad, "B3")
    assert ev.oracle_aurc(losses) == pytest.approx(0.0625)
    truth, arms = make_fixture()
    df = ev.prepare_arm_frame(truth, arms, "Two-Pass-b")
    # B1 is higher predicted cgCPM; B2 is longer CDS; B3 is -InfRV.
    good_row = df[(df["sample_id"] == "S1") & (df["gene_id"] == "g1")].iloc[0]
    bad_row = df[(df["sample_id"] == "S1") & (df["gene_id"] == "g3")].iloc[0]
    assert good_row["B1"] > bad_row["B1"]
    assert good_row["B3"] > bad_row["B3"]
    assert good_row["InfRV_value"] == pytest.approx(0.01)
    assert bad_row["InfRV_value"] > good_row["InfRV_value"]
    assert good_row["B2"] < bad_row["B2"]  # longer CDS is higher B2 on this fixture


def test_gene_blocks_chain_cross_chrom_orthogroup_and_fixed_bins():
    meta = pd.DataFrame([
        {"gene_id": "g1", "orthogroup_id": "OG1", "chrom": "chr1", "start": 1000, "homolog_link": ""},
        {"gene_id": "g2", "orthogroup_id": "OG2", "chrom": "chr1", "start": 90_000, "homolog_link": ""},
        {"gene_id": "g3", "orthogroup_id": "OG_JOIN", "chrom": "chr1", "start": 180_000, "homolog_link": ""},
        {"gene_id": "g4", "orthogroup_id": "OG4", "chrom": "chr1", "start": 500_000, "homolog_link": ""},
        {"gene_id": "g5", "orthogroup_id": "OG_JOIN", "chrom": "chr2", "start": 100, "homolog_link": ""},
        {"gene_id": "g6", "orthogroup_id": "OG6", "chrom": "chr2", "start": 90_100, "homolog_link": ""},
    ])
    blocks = ev.build_gene_blocks(meta, 100_000)
    assert blocks["g1"] == blocks["g2"] == blocks["g3"] == blocks["g5"]
    assert blocks["g4"] != blocks["g1"]
    assert blocks["g6"] == blocks["g5"]
    dist = ev.block_size_distribution(blocks)
    assert dist["n_genes"] == 6 and dist["max"] >= 4
    bins = ev.fixed_gene_bins(meta, 100_000)
    # g1 (1000) and g2 (90,000) share the first fixed bin; g3 (180,000)
    # crosses into the next bin even though the chained block joins them.
    assert bins["g1"] == bins["g2"] != bins["g3"]
    assert str(bins["g2"]).startswith("BIN::chr1::")


def test_block_bootstrap_g3_is_deterministic_and_has_required_statistics():
    truth, arms = make_fixture()
    df = ev.prepare_arm_frame(truth, arms, "Two-Pass-b")
    blocks = ev.build_gene_blocks(
        truth[["gene_id", "orthogroup_id", "chrom", "start"]].drop_duplicates("gene_id"), 100_000)
    scored = df[df["in_U_ref_expr"] & df["q_direct"].notna()
                   & df["B1"].notna() & df["B2"].notna() & df["B3"].notna()].copy()
    a = ev.block_bootstrap_g3(scored, blocks, B=24, seed=20261218)
    b = ev.block_bootstrap_g3(scored, blocks, B=24, seed=20261218)
    assert a["n_replicates"] == 24
    assert a["point"] == b["point"]
    assert a["ci95"] == b["ci95"]
    for name in ("B0", "B1", "B2", "B3", "B4"):
        assert np.array_equal(a["draws"][name], b["draws"][name], equal_nan=True)
        assert np.isfinite(a["point"][name])
    c = ev.block_bootstrap_g3(scored, blocks, B=24, seed=7)
    assert not np.array_equal(a["draws"]["B1"], c["draws"]["B1"], equal_nan=True)
    g3 = ev.evaluate_g3(scored, truth.drop_duplicates("gene_id"), blocks,
                         ev.fixed_gene_bins(truth.drop_duplicates("gene_id"), 100_000), B=8)
    assert g3["primary_statistic"] == "median_of_per_sample_paired_delta_eaurc"
    assert g3["n_bootstrap"] == 8 and g3["seed"] == 20261218
    assert g3["non_overlapping_fixed_100kb_sensitivity"] is not None
    assert "max" in g3["block_size_distribution"]
    assert set(g3["strata"]) >= {"M1", "M2", "M3", "M4"}


def test_evaluate_gates_outputs_and_m5_off_are_machine_readable(tmp_path):
    truth, arms = make_fixture()
    result = ev.evaluate(truth, arms, expected_arms=["Two-Pass-b", "Single-Parent A"],
                         m5_off_arms=arms, B=8, seed=20261218,
                         zero_look_attested=True, breakpoint_iou=0.99,
                         pav_recall=0.9, false_pav_rate=0.0)
    gates = result["gates"]
    assert set(gates) == {"G1", "G2", "G3", "G4", "G5", "G6"}
    assert gates["G1"]["pass"] is True
    assert gates["G5"]["status"] == "NOT_EVALUABLE"
    assert result["m5_off"] is not None and "g3" in result["m5_off"]
    assert result["m5_off"]["g3"]["primary_statistic"] == "median_of_per_sample_paired_delta_eaurc"
    assert "block_sizes" in result and result["n_scored_individual_gene_rows"] > 0
    assert result["arm_metrics"]
    assert {"B0", "B1", "B2", "B3", "B4"} <= set(result["g3_secondary_pooled"]["pooled_delta_eaurc"])

    truth_path, arms_path, out_dir = tmp_path / "truth.tsv", tmp_path / "arms.tsv", tmp_path / "out"
    truth.to_csv(truth_path, sep="\t", index=False)
    arms.to_csv(arms_path, sep="\t", index=False)
    rc = ev.main(["--truth", str(truth_path), "--arms", str(arms_path),
                  "--out-dir", str(out_dir), "--expected-arms", "Two-Pass-b,Single-Parent A",
                  "--bootstrap-B", "8", "--zero-look-attested",
                  "--breakpoint-iou", "0.99", "--pav-recall", "0.9", "--false-pav-rate", "0.0",
                  "--m5-off-arms", str(arms_path)])
    assert rc == 0
    payload = json.loads((out_dir / "benchmark_gates.json").read_text(encoding="utf-8"))
    assert {"gates", "metadata"} <= set(payload)
    assert set(payload["gates"]) == {"G1", "G2", "G3", "G4", "G5", "G6"}
    summary = pd.read_csv(out_dir / "summary_table.tsv", sep="\t")
    assert set(summary["gate"]) == {"G1", "G2", "G3", "G4", "G5", "G6"}
    for name in ("arm_metrics.tsv", "structural_absence_views.tsv", "per_sample_eaurc.tsv",
                 "block_sizes.json", "evaluator_metadata.json"):
        assert (out_dir / name).is_file(), name


def test_parent_names_and_two_pass_b_pav_preservation_without_build():
    rows = [
        {"transcript_id": "OG1|Nipponbare|a", "orthogroup_id": "OG1",
         "parent": "Nipponbare", "is_pav": 0, "m82_chr": "chr12",
         "m82_start": "100", "m82_end": "300"},
        {"transcript_id": "OG1|93-11|b", "orthogroup_id": "OG1",
         "parent": "93-11", "is_pav": 0, "m82_chr": "chr12",
         "m82_start": "100", "m82_end": "300"},
        {"transcript_id": "PAV_Nipponbare_0001", "orthogroup_id": "PAV_A",
         "parent": "Nipponbare", "is_pav": 1, "m82_chr": "chr12",
         "m82_start": "500", "m82_end": "700"},
    ]
    segments = [{"sample_id": "R1", "state": "BB", "m82_chr": "chr12",
                 "m82_start": "1", "m82_end": "1000"}]
    selected = quant.select_transcripts_for_two_pass(
        rows, segments, "R1", parent_a="Nipponbare", parent_b="93-11")
    assert "OG1|93-11|b" in selected
    assert "OG1|Nipponbare|a" not in selected
    assert "PAV_Nipponbare_0001" in selected  # Two-Pass-b anti-zeroing PAV rule
    strict = quant.select_transcripts_for_two_pass(
        rows, segments, "R1", mode="strict_pass2", parent_a="Nipponbare", parent_b="93-11")
    assert "PAV_Nipponbare_0001" not in strict


def test_structural_absence_and_baseline_metric_views():
    truth, arms = make_fixture()
    # One explicit structural absence in U_ref_expr for S1/g3.
    arms.loc[(arms["arm"] == "Two-Pass-b") & (arms["sample_id"] == "S1")
             & (arms["gene_id"] == "g3"), "availability_status"] = "STRUCTURAL_ABSENCE"
    table = ev.summarise_arms(truth, arms)
    row = table[table["arm"] == "Two-Pass-b"].iloc[0]
    assert row["status_STRUCTURAL_ABSENCE"] >= 1
    views = ev.structural_absence_views(table)
    assert "end_to_end_pct_gt_2x" in views.columns
    assert "native_measurable_pct_gt_2x" in views.columns


def test_group_only_is_evaluated_separately_from_q_direct():
    truth, _ = make_fixture()
    rows = []
    for sid in ("S1", "S2"):
        for og in sorted(truth.loc[truth["sample_id"] == sid, "orthogroup_id"].unique()):
            sub = truth[(truth["sample_id"] == sid) & (truth["orthogroup_id"] == og)]
            rows.append({"arm": "Terminus", "sample_id": sid, "orthogroup_id": og,
                         "gene_id": sub["gene_id"].iloc[0], "TPM": 10.0,
                         "NumReads": float(sub["E_count"].sum()),
                         "q_group": 0.9, "prediction_scope": "GROUP_ONLY"})
    group_arms = pd.DataFrame(rows)
    result = ev.evaluate_group_only(truth, group_arms)
    assert result["status"] == "EVALUATED"
    assert result["n_groups"] == 13
    assert result["pct_gt_2x"] == pytest.approx(0.0)
    assert all("eaurc_q_group" in row for row in result["per_sample"])
    # A direct targeted frame must ignore GROUP_ONLY rows.
    with pytest.raises(ValueError, match="GROUP_ONLY"):
        ev.prepare_arm_frame(truth, group_arms, "Terminus")
