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


# ---------------------------------------------------------------------------
# T28a P0/P1 regressions
# ---------------------------------------------------------------------------
def test_aurc_tie_prefix_risk_is_order_invariant():
    # all-tied, partially-tied and untied score patterns
    cases = [
        ([0.0, 0.0, 0.0, 1.0], [2.0, 2.0, 2.0, 2.0]),
        ([1.0, 0.0, 1.0, 0.0, 1.0], [3.0, 2.0, 2.0, 1.0, 1.0]),
        ([0.0, 1.0, 0.0, 1.0, 0.0], [4.0, 3.0, 2.0, 1.0, 0.0]),
    ]
    rng = np.random.default_rng(7)
    for losses, scores in cases:
        base = ev.aurc(losses, scores)
        for _ in range(8):
            p = rng.permutation(len(losses))
            assert ev.aurc(np.asarray(losses)[p], np.asarray(scores)[p]) == pytest.approx(
                base, rel=0.0, abs=1e-15)
    # All tied scores: expected risk is the constant mean loss at every prefix.
    assert ev.aurc([0.0, 1.0, 0.0, 1.0], [1.0, 1.0, 1.0, 1.0]) == pytest.approx(0.5)
    # One leading loss-0 row then a tie of size m=2 with total loss k=1:
    # prefixes risk 0, (0+1*0.5)/2=0.25, (0+2*0.5)/3=1/3 -> mean 0.194444...
    assert ev.aurc([0.0, 1.0, 0.0], [2.0, 1.0, 1.0]) == pytest.approx((0.0 + 0.25 + 1.0 / 3.0) / 3.0)


def _tie_scored_frame(pattern: str) -> tuple[pd.DataFrame, pd.Series, pd.DataFrame]:
    genes = [f"g{i}" for i in range(1, 9)]
    if pattern == "all_tied":
        q_values = [0.5] * 8
        b1_values = [0.2] * 8
        b2_values = [300.0] * 8
        b3_values = [-0.5] * 8
    elif pattern == "partial_tied":
        q_values = [0.9, 0.9, 0.5, 0.5, 0.5, 0.1, 0.1, 0.9]
        b1_values = [3.0, 3.0, 3.0, 2.0, 2.0, 2.0, 1.0, 1.0]
        b2_values = [600.0, 600.0, 400.0, 400.0, 400.0, 300.0, 300.0, 600.0]
        b3_values = [-0.1, -0.1, -0.5, -0.5, -0.5, -1.0, -1.0, -0.1]
    else:
        q_values = [0.95, 0.91, 0.88, 0.83, 0.71, 0.67, 0.52, 0.13]
        b1_values = [7.0, 6.0, 5.0, 4.0, 3.0, 2.0, 1.0, 0.5]
        b2_values = [800.0, 700.0, 650.0, 600.0, 550.0, 450.0, 400.0, 300.0]
        b3_values = [-0.05, -0.08, -0.1, -0.2, -0.4, -0.6, -0.8, -1.2]
    rows = []
    for s_index, sid in enumerate(("S1", "S2")):
        for i, gid in enumerate(genes):
            loss = 1.0 if (i + s_index) % 3 == 0 else 0.0
            rows.append({
                "sample_id": sid, "gene_id": gid, "in_U_ref_expr": True,
                "loss_cat_2x": loss, "loss_abs": loss, "q_direct": q_values[i],
                "B1": b1_values[i], "B2": b2_values[i], "B3": b3_values[i],
                "B4": -loss,
            })
    scored = pd.DataFrame(rows)
    clusters = pd.Series({"g1": "BLK1", "g2": "BLK1", "g3": "BLK2", "g4": "BLK3",
                          "g5": "BLK3", "g6": "BLK4", "g7": "BLK5", "g8": "BLK6"})
    genes_df = pd.DataFrame({
        "gene_id": genes, "orthogroup_id": [f"OG{i}" for i in range(1, 9)],
        "chrom": ["chr1"] * 8, "start": [1000 + 150_000 * i for i in range(8)],
        "homolog_link": "",
    })
    return scored, clusters, genes_df


@pytest.mark.parametrize("pattern", ["all_tied", "partial_tied", "untied"])
def test_g3_block_bootstrap_and_gate_are_permutation_invariant(pattern):
    scored, clusters, genes_df = _tie_scored_frame(pattern)
    fixed_bins = ev.fixed_gene_bins(genes_df, 100_000)
    base = ev.block_bootstrap_g3(scored, clusters, B=12, seed=20261218)
    base_gate = ev.evaluate_g3(scored, genes_df, clusters, fixed_bins, B=12, seed=20261218)
    rng = np.random.default_rng(31)
    for _ in range(4):
        perm = scored.iloc[rng.permutation(len(scored))].reset_index(drop=True)
        got = ev.block_bootstrap_g3(perm, clusters, B=12, seed=20261218)
        assert got["point"] == pytest.approx(base["point"], rel=0.0, abs=1e-15)
        for b in ("B0", "B1", "B2", "B3", "B4"):
            assert got["ci95"][b] == pytest.approx(base["ci95"][b], rel=0.0, abs=1e-15)
            np.testing.assert_allclose(got["draws"][b], base["draws"][b],
                                       rtol=0.0, atol=1e-15, equal_nan=True)
        gate = ev.evaluate_g3(perm, genes_df, clusters, fixed_bins, B=12, seed=20261218)
        assert gate["point_delta_eaurc"] == pytest.approx(base_gate["point_delta_eaurc"],
                                                         rel=0.0, abs=1e-15)
        for b in ("B0", "B1", "B2", "B3", "B4"):
            assert gate["ci95"][b] == pytest.approx(base_gate["ci95"][b], rel=0.0, abs=1e-15)
            assert gate["non_overlapping_fixed_100kb_sensitivity"]["point"][b] == pytest.approx(
                base_gate["non_overlapping_fixed_100kb_sensitivity"]["point"][b],
                rel=0.0, abs=1e-15)
        assert gate["pass"] == base_gate["pass"] and gate["status"] == base_gate["status"]


def _ce_features_and_scores():
    from scripts.sandbox.il_pan import score_comparability as sc

    base = {
        "sample_id": "S1", "orthogroup_id": "OG", "homology_class": "ONE_TO_ONE",
        "a_multiplicity": 1, "b_multiplicity": 1,
        "cds_length_a_bp": 600.0, "cds_length_b_bp": 600.0,
        "parent_sequence_identity": 0.995, "cross_chromosome": False,
        "paralog_max_identity": 0.0, "paralog_max_kmer_overlap": 0.0,
        "high_identity_competitors": 0,
        "NumReads": 500.0, "TPM": 100.0, "InfRV": 0.02,
        "genotype_state": "AA", "genotype_posterior": 0.99,
    }
    variants = [
        dict(base, gene_id="clean", orthogroup_id="OG_CLEAN"),
        # CE5: 1.5x cross-parent CDS length difference (exact log2 = 0.585).
        dict(base, gene_id="ce5", orthogroup_id="OG_CE5",
             cds_length_a_bp=600.0, cds_length_b_bp=900.0),
        # CE8: tandem multi-copy family, GROUP_ONLY.
        dict(base, gene_id="tandem", orthogroup_id="OG_TANDEM",
             homology_class="MANY_TO_MANY", a_multiplicity=3, b_multiplicity=3,
             paralog_max_identity=0.97, paralog_max_kmer_overlap=0.92,
             high_identity_competitors=2),
    ]
    frames = []
    for sid in ("S1", "S2"):
        for variant in variants:
            row = dict(variant)
            row["sample_id"] = sid
            row["orthogroup_id"] = variant["orthogroup_id"] + "_" + sid
            frames.append(row)
    features = pd.DataFrame(frames)
    scores = sc.score_features(features)
    return features, scores


def test_action_scope_contract_ce5_ce8_qdirect_vs_arms_identical():
    features, scores = _ce_features_and_scores()
    scored = scores[scores["sample_id"] == "S1"].set_index("gene_id")
    # CE5: 1.5x CDS asymmetry gives q_direct >= 0.5 (old evaluator threshold would
    # call DIRECT) but the scorer's authoritative action is ABSTAIN.
    assert scored.loc["ce5", "q_direct"] >= 0.5
    assert scored.loc["ce5", "comparison_action"] == "ABSTAIN"
    assert "ANNOTATION_ASYMMETRY" in scored.loc["ce5", "reason_tags"]
    assert scored.loc["clean", "comparison_action"] == "DIRECT"
    assert scored.loc["tandem", "comparison_action"] == "GROUP_ONLY"
    truth = features[["sample_id", "gene_id", "orthogroup_id", "homology_class"]].copy()
    truth["E_count"] = 500.0
    truth["CDS_length_bp"] = 600.0
    truth["chrom"] = "chr1"
    truth["start"] = [1000, 150_000, 300_000] * 2
    truth["end"] = truth["start"] + 500
    truth["is_true_deg"] = truth["gene_id"].eq("clean")
    arms_plain = truth[["sample_id", "gene_id", "orthogroup_id"]].merge(
        features[["sample_id", "gene_id", "NumReads", "InfRV"]],
        on=["sample_id", "gene_id"], how="left")
    arms_plain["TPM"] = 100.0
    arms_plain["arm"] = "Two-Pass-b"
    arms_with_scores = arms_plain.merge(
        scores[["sample_id", "gene_id", "q_direct", "comparison_action",
                "prediction_scope", "reason_tags"]],
        on=["sample_id", "gene_id"], how="left")
    # Path A: authoritative action/scope arrive in --arms; Path B: they arrive
    # via the external --q-direct full-score table.
    res_arms = ev.evaluate(truth, arms_with_scores, target_arm="Two-Pass-b",
                           expected_arms=["Two-Pass-b"], B=8)
    res_q = ev.evaluate(truth, arms_plain, target_arm="Two-Pass-b", q_direct=scores,
                        expected_arms=["Two-Pass-b"], B=8)
    assert res_arms["n_scored_individual_gene_rows"] == res_q["n_scored_individual_gene_rows"] == 4
    assert res_arms["denominators"]["primary"] == res_q["denominators"]["primary"]
    assert res_arms["denominators"]["primary"]["n_group_only_excluded_rows"] == 2
    for key in ("n_direct", "n_abstain", "n_other_action", "action_source",
                "abstain_threshold_fallback", "n_threshold_fallback_rows"):
        assert res_arms["gates"]["G2"]["overall"][key] == res_q["gates"]["G2"]["overall"][key]
        assert res_arms["gates"]["G4"][key] == res_q["gates"]["G4"][key]
    ov = res_q["gates"]["G2"]["overall"]
    assert ov["action_source"] == "comparison_action"
    assert ov["abstain_threshold_fallback"] is False
    assert ov["n_direct"] == 2 and ov["n_abstain"] == 2 and ov["n_other_action"] == 0
    assert res_q["gates"]["G4"]["n_direct"] == 2 and res_q["gates"]["G4"]["n_abstain"] == 2
    # Threshold fallback only when comparison_action is absent, and logged.
    plain = arms_plain.merge(scores[["sample_id", "gene_id", "q_direct"]],
                             on=["sample_id", "gene_id"], how="left")
    res_fallback = ev.evaluate(truth, plain, target_arm="Two-Pass-b",
                               expected_arms=["Two-Pass-b"], B=8)
    ovf = res_fallback["gates"]["G2"]["overall"]
    assert ovf["action_source"] == "abstain_threshold_fallback"
    assert ovf["abstain_threshold_fallback"] is True
    assert ovf["n_threshold_fallback_rows"] == res_fallback["gates"]["G2"]["overall"]["n_total"] > 0
    assert res_fallback["gates"]["G4"]["action_source"] == "abstain_threshold_fallback"


def test_missingness_accounting_duplicates_all_zero_library_and_m5_isolation(tmp_path):
    # --- duplicate q-direct keys fail fast (no keep-last) ---
    truth, arms = make_fixture()
    q = arms.loc[arms["arm"] == "Two-Pass-b", ["sample_id", "gene_id", "q_direct"]].copy()
    dup = pd.concat([q, q.iloc[[0]]], ignore_index=True)
    with pytest.raises(ValueError, match="duplicated"):
        ev.prepare_arm_frame(truth, arms, "Two-Pass-b", dup)

    # --- explicit denominators / missingness accounting ---
    truth_acct = pd.DataFrame([
        {"sample_id": "S1", "gene_id": f"g{i}", "E_count": e, "CDS_length_bp": 300.0,
         "chrom": "chr1", "start": 1000 + 200_000 * i, "end": 1300 + 200_000 * i}
        for i, e in enumerate([5.0, 100.0, 200.0, 150.0, 120.0])
    ])
    arms_acct = pd.DataFrame([
        # g0 is outside U_ref_expr; g1 scored; g2 missing q; g3 missing InfRV; g4 scored
        {"arm": "A", "sample_id": "S1", "gene_id": "g0", "NumReads": 50.0, "TPM": 10.0,
         "q_direct": 0.9, "InfRV": 0.02},
        {"arm": "A", "sample_id": "S1", "gene_id": "g1", "NumReads": 100.0, "TPM": 10.0,
         "q_direct": 0.9, "InfRV": 0.02},
        {"arm": "A", "sample_id": "S1", "gene_id": "g2", "NumReads": 200.0, "TPM": 10.0,
         "q_direct": np.nan, "InfRV": 0.02},
        {"arm": "A", "sample_id": "S1", "gene_id": "g3", "NumReads": 150.0, "TPM": 10.0,
         "q_direct": 0.8, "InfRV": np.nan},
        {"arm": "A", "sample_id": "S1", "gene_id": "g4", "NumReads": 120.0, "TPM": 10.0,
         "q_direct": 0.5, "InfRV": 0.02},
    ])
    res = ev.evaluate(truth_acct, arms_acct, target_arm="A", expected_arms=["A"], B=4)
    acc = res["denominators"]["primary"]
    assert acc["n_expected_rows"] == 5 and acc["n_scored_rows"] == 2
    assert acc["n_dropped_missing_q"] == 1 and acc["n_dropped_missing_infrv"] == 1
    assert acc["n_dropped_not_in_U_ref_expr"] == 1 and acc["identity_ok"] is True
    # Same explicit accounting appears in benchmark_gates.json and evaluator_metadata.json,
    # and both the evaluator and scorer read .tsv.gz transparently.
    truth_path, arms_path, out_dir = tmp_path / "truth.tsv.gz", tmp_path / "arms.tsv.gz", tmp_path / "out_gz"
    truth_acct.to_csv(truth_path, sep="\t", index=False, compression="gzip")
    arms_acct.to_csv(arms_path, sep="\t", index=False, compression="gzip")
    rc = ev.main(["--truth", str(truth_path), "--arms", str(arms_path),
                  "--out-dir", str(out_dir), "--target-arm", "A", "--expected-arms", "A",
                  "--bootstrap-B", "4"])
    assert rc == 0
    gates = json.loads((out_dir / "benchmark_gates.json").read_text(encoding="utf-8"))
    meta = json.loads((out_dir / "evaluator_metadata.json").read_text(encoding="utf-8"))
    assert gates["metadata"]["denominators"]["primary"]["n_scored_rows"] == 2
    assert gates["metadata"]["denominators"]["primary"]["n_dropped_missing_q"] == 1
    assert gates["metadata"]["denominators"]["primary"]["n_dropped_missing_infrv"] == 1
    assert meta["denominators"]["primary"]["n_expected_rows"] == 5

    # --- all-zero library on U_ref_expr is maximal severe error, never NaN->0 ---
    truth_zero = pd.DataFrame([
        {"sample_id": sid, "gene_id": gid, "E_count": 100.0, "CDS_length_bp": 300.0,
         "chrom": "chr1", "start": 1000 + 200_000 * i, "end": 1300 + 200_000 * i}
        for sid in ("S1", "S2") for i, gid in enumerate(("g1", "g2"))
    ])
    arms_zero = pd.DataFrame([
        {"arm": "A", "sample_id": sid, "gene_id": gid,
         "NumReads": (100.0 if sid == "S1" else 0.0), "TPM": 10.0, "InfRV": 0.02,
         "q_direct": 0.9}
        for sid in ("S1", "S2") for gid in ("g1", "g2")
    ])
    zf = ev.prepare_arm_frame(truth_zero, arms_zero, "A").set_index(["sample_id", "gene_id"])
    for gid in ("g1", "g2"):
        row = zf.loc[("S2", gid)]
        assert row["all_zero_library"] is True or bool(row["all_zero_library"])
        assert row["cgCPM_hat"] == pytest.approx(0.0)
        assert row["loss_cat_2x"] == 1.0 and row["loss_cat_4x"] == 1.0
        assert np.isfinite(row["delta"]) and row["loss_abs"] >= 2.0
        assert zf.loc[("S1", gid), "loss_cat_2x"] == 0.0
    res_zero = ev.evaluate(truth_zero, arms_zero, target_arm="A", expected_arms=["A"], B=4)
    assert res_zero["denominators"]["primary"]["n_all_zero_library_samples"] == 1
    assert res_zero["denominators"]["primary"]["n_all_zero_library_rows"] == 2
    assert res_zero["n_scored_individual_gene_rows"] == 4

    # --- M5-OFF uses only its own q_direct, never external ON --q-direct scores ---
    genes = [f"g{i}" for i in range(1, 7)]
    truth_m5 = pd.DataFrame([
        {"sample_id": "S1", "gene_id": gid, "E_count": 100.0, "CDS_length_bp": 300.0,
         "chrom": "chr1", "start": 1000 + 200_000 * i, "end": 1300 + 200_000 * i}
        for i, gid in enumerate(genes)
    ])
    pred = [100.0, 100.0, 100.0, 0.0, 0.0, 0.0]
    arms_on = pd.DataFrame({
        "arm": "A", "sample_id": "S1", "gene_id": genes, "NumReads": pred,
        "TPM": 10.0, "InfRV": 0.02,
    })
    q_on = pd.DataFrame({
        "sample_id": "S1", "gene_id": genes, "q_direct": [0.9, 0.9, 0.9, 0.1, 0.1, 0.1],
    })
    q_off = [0.1, 0.1, 0.1, 0.9, 0.9, 0.9]
    arms_off = arms_on.copy()
    arms_off["q_direct"] = q_off
    res_m5 = ev.evaluate(truth_m5, arms_on, q_direct=q_on, m5_off_arms=arms_off,
                         target_arm="A", expected_arms=["A"], B=4, seed=20261218)
    on_only = ev.evaluate(truth_m5, arms_on, q_direct=q_on, target_arm="A",
                          expected_arms=["A"], B=4, seed=20261218)
    off_only = ev.evaluate(truth_m5, arms_off, target_arm="A", expected_arms=["A"],
                           B=4, seed=20261218)
    on_point = on_only["gates"]["G3"]["point_delta_eaurc"]["B0"]
    off_point = off_only["gates"]["G3"]["point_delta_eaurc"]["B0"]
    assert res_m5["gates"]["G3"]["point_delta_eaurc"]["B0"] == pytest.approx(on_point)
    assert res_m5["m5_off"]["g3"]["point_delta_eaurc"]["B0"] == pytest.approx(off_point)
    assert res_m5["m5_off"]["g3"]["point_delta_eaurc"]["B0"] != pytest.approx(on_point)
    assert res_m5["m5_off"]["external_q_direct_applied"] is False
    assert res_m5["m5_off"]["score_source"] == "m5_off_arms_own_columns"
    assert res_m5["action_contract"]["m5_off_external_q_direct_applied"] is False
    # Arm-scoped q table: a row for another arm with the same key does not leak
    # into target arm A.
    q_scoped = q_on.copy()
    q_scoped["arm"] = "A"
    other_arm = q_on.iloc[[0]].copy()
    other_arm["arm"] = "B"
    other_arm["q_direct"] = 0.0
    q_scoped = pd.concat([q_scoped, other_arm], ignore_index=True)
    res_scoped = ev.evaluate(truth_m5, arms_on, q_direct=q_scoped, target_arm="A",
                             expected_arms=["A"], B=4, seed=20261218)
    assert res_scoped["gates"]["G3"]["point_delta_eaurc"]["B0"] == pytest.approx(on_point)


def test_group_only_member_sum_and_family_total_exact_and_arm_isolated():
    truth = pd.DataFrame([
        {"sample_id": "S1", "gene_id": "g1", "orthogroup_id": "OG1", "E_count": 100.0,
         "CDS_length_bp": 300.0, "chrom": "chr1", "start": 1, "end": 2},
        {"sample_id": "S1", "gene_id": "g2", "orthogroup_id": "OG1", "E_count": 50.0,
         "CDS_length_bp": 300.0, "chrom": "chr1", "start": 3, "end": 4},
        {"sample_id": "S1", "gene_id": "g3", "orthogroup_id": "OG2", "E_count": 80.0,
         "CDS_length_bp": 300.0, "chrom": "chr1", "start": 500_000, "end": 500_001},
        {"sample_id": "S1", "gene_id": "g4", "orthogroup_id": "OG2", "E_count": 20.0,
         "CDS_length_bp": 300.0, "chrom": "chr1", "start": 500_002, "end": 500_003},
    ])
    member_rows = pd.DataFrame([
        {"arm": "A", "sample_id": "S1", "gene_id": "g1", "orthogroup_id": "OG1",
         "NumReads": 100.0, "TPM": 10.0, "q_group": 0.9, "prediction_scope": "GROUP_ONLY"},
        {"arm": "A", "sample_id": "S1", "gene_id": "g2", "orthogroup_id": "OG1",
         "NumReads": 50.0, "TPM": 10.0, "q_group": 0.9, "prediction_scope": "GROUP_ONLY"},
        {"arm": "A", "sample_id": "S1", "gene_id": "g3", "orthogroup_id": "OG2",
         "NumReads": 80.0, "TPM": 10.0, "q_group": 0.9, "prediction_scope": "GROUP_ONLY"},
        {"arm": "A", "sample_id": "S1", "gene_id": "g4", "orthogroup_id": "OG2",
         "NumReads": 20.0, "TPM": 10.0, "q_group": 0.9, "prediction_scope": "GROUP_ONLY"},
    ])
    family_rows = pd.DataFrame([
        {"arm": "B", "sample_id": "S1", "gene_id": "OG1", "orthogroup_id": "OG1",
         "NumReads": 150.0, "TPM": 10.0, "q_group": 0.85, "prediction_scope": "GROUP_ONLY"},
        {"arm": "B", "sample_id": "S1", "gene_id": "OG2", "orthogroup_id": "OG2",
         "NumReads": 100.0, "TPM": 10.0, "q_group": 0.85, "prediction_scope": "GROUP_ONLY"},
    ])
    a = ev.evaluate_group_only(truth, member_rows, arm_name="A")
    b = ev.evaluate_group_only(truth, family_rows, arm_name="B")
    assert a["mode_counts"] == {"member_sum": 2} and a["n_groups"] == 2
    assert a["pct_gt_2x"] == 0.0 and a["median_abs_log2fc"] == 0.0
    assert b["mode_counts"] == {"family_total": 2} and b["n_groups"] == 2
    assert b["pct_gt_2x"] == 0.0 and b["median_abs_log2fc"] == 0.0
    for row in a["per_sample"] + b["per_sample"]:
        assert row["pct_gt_2x"] == 0.0 and row["median_abs_log2fc"] == 0.0
        assert row["eaurc_q_group"] == pytest.approx(0.0)
    # Add a second arm: first arm's metrics are untouched with or without arm_name.
    combined = pd.concat([member_rows, family_rows], ignore_index=True)
    a_with_b = ev.evaluate_group_only(truth, combined, arm_name="A")
    b_with_a = ev.evaluate_group_only(truth, combined, arm_name="B")
    assert a_with_b == a and b_with_a == b
    multi = ev.evaluate_group_only(truth, combined)
    assert multi["n_arms"] == 2 and multi["per_arm"]["A"] == a and multi["per_arm"]["B"] == b
    # Explicit conflicting family totals fail fast instead of silently averaging.
    conflict = pd.concat([family_rows, family_rows.iloc[[0]]], ignore_index=True)
    conflict.loc[len(conflict) - 1, "NumReads"] = 149.0
    with pytest.raises(ValueError, match="conflicting"):
        ev.evaluate_group_only(truth, conflict, arm_name="B")
