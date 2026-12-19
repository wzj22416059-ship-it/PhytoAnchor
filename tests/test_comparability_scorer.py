"""Synthetic tests for the T26a three-axis comparability scorer."""

from __future__ import annotations

import copy
import json

import numpy as np
import pandas as pd
import pytest

from scripts.sandbox.il_pan import score_comparability as sc


def _base_rows():
    """Four cleanly separated synthetic feature regimes (one sample)."""
    base = dict(
        sample_id="S1", orthogroup_id="OG", homology_class="ONE_TO_ONE",
        a_multiplicity=1, b_multiplicity=1,
        cds_length_a_bp=600.0, cds_length_b_bp=600.0,
        parent_sequence_identity=0.995, cross_chromosome=False,
        paralog_max_identity=0.0, paralog_max_kmer_overlap=0.0,
        high_identity_competitors=0,
        NumReads=500.0, TPM=100.0, InfRV=0.02,
        genotype_state="AA", genotype_posterior=0.99,
    )
    rows = []
    clean = dict(base, gene_id="clean", orthogroup_id="OG_CLEAN")
    rows.append(clean)
    asym = dict(base, gene_id="asym", orthogroup_id="OG_ASYM",
                cds_length_a_bp=300.0, cds_length_b_bp=1800.0,
                parent_sequence_identity=0.999, InfRV=0.01,
                genotype_state="BB")
    rows.append(asym)
    tandem = dict(base, gene_id="tandem", orthogroup_id="OG_TANDEM",
                  homology_class="MANY_TO_MANY", a_multiplicity=3, b_multiplicity=3,
                  cds_length_a_bp=900.0, cds_length_b_bp=900.0,
                  paralog_max_identity=0.97, paralog_max_kmer_overlap=0.92,
                  high_identity_competitors=2, NumReads=800.0,
                  InfRV=0.02, genotype_state="BB")
    rows.append(tandem)
    pav = dict(base, gene_id="pav", orthogroup_id="PAV_B:P1",
               homology_class="PAV", a_multiplicity=0, b_multiplicity=1,
               cds_length_a_bp=np.nan, cds_length_b_bp=450.0,
               NumReads=120.0, InfRV=0.03, genotype_state="BB",
               genotype_posterior=0.95)
    rows.append(pav)
    return pd.DataFrame(rows)


def test_clean_one_to_one_gene_is_direct_high_reliability():
    scores = sc.score_features(_base_rows()).set_index("gene_id")
    clean = scores.loc["clean"]
    assert clean["homology_class"] == "ONE_TO_ONE"
    assert clean["comparison_action"] == "DIRECT"
    assert clean["measurement_quality"] == "HIGH"
    assert clean["prediction_scope"] == "DIRECT"
    assert 0.85 <= clean["q_direct"] <= 1.0
    assert clean["reason_tags"] == ""
    assert clean["homology_source"] == "explicit_homology_class"
    assert scores["q_direct"].between(0.0, 1.0).all()
    assert scores["q_group"].between(0.0, 1.0).all()


def test_tandem_paralog_cluster_is_group_only_and_tagged_paralog_ambiguity():
    scores = sc.score_features(_base_rows()).set_index("gene_id")
    tandem = scores.loc["tandem"]
    assert tandem["homology_class"] == "MANY_TO_MANY"
    assert tandem["comparison_action"] == "GROUP_ONLY"
    assert tandem["prediction_scope"] == "GROUP_ONLY"
    assert "PARALOG_AMBIGUITY" in tandem["reason_tags"].split("|")
    assert tandem["q_group"] > tandem["q_direct"]
    assert tandem["paralog_competition_risk"] > 0.5
    # q_group is an orthogroup-level score: a second member of the same
    # (sample, orthogroup) family gets the same q_group, while q_direct remains
    # an individual-gene score.
    df = _base_rows()
    sib = df.loc[df["gene_id"] == "tandem"].iloc[0].to_dict()
    sib.update({"gene_id": "tandem_sibling", "NumReads": 100.0, "InfRV": 0.2})
    both = sc.score_features(pd.concat([df, pd.DataFrame([sib])], ignore_index=True)).set_index("gene_id")
    assert both.loc["tandem", "q_group"] == both.loc["tandem_sibling", "q_group"]
    assert both.loc["tandem", "q_direct"] != both.loc["tandem_sibling", "q_direct"]


def test_high_identity_tandem_competition_escapes_to_group_only_even_if_class_one_to_one():
    df = _base_rows()
    row = df.loc[df["gene_id"] == "clean"].iloc[0].to_dict()
    row.update({"gene_id": "tandem_by_overlap", "homology_class": "ONE_TO_ONE",
                "a_multiplicity": 1, "b_multiplicity": 1,
                "paralog_max_identity": 0.97, "paralog_max_kmer_overlap": 0.92,
                "high_identity_competitors": 2})
    scores = sc.score_features(pd.DataFrame([row])).set_index("gene_id")
    rec = scores.loc["tandem_by_overlap"]
    assert rec["homology_class"] == "ONE_TO_ONE"  # axis remains the supplied class
    assert rec["comparison_action"] == "GROUP_ONLY"
    assert rec["prediction_scope"] == "GROUP_ONLY"
    assert "PARALOG_AMBIGUITY" in rec["reason_tags"]
    assert rec["q_group"] > rec["q_direct"]


def test_low_infrv_severe_cds_asymmetry_is_penalized_and_annotation_flagged():
    scores = sc.score_features(_base_rows()).set_index("gene_id")
    clean, asym = scores.loc["clean"], scores.loc["asym"]
    assert asym["infrv_value"] == pytest.approx(0.01)
    assert asym["infrv_value"] < clean["infrv_value"]  # more confident by InfRV alone
    assert "ANNOTATION_ASYMMETRY" in asym["reason_tags"].split("|")
    assert asym["annotation_asymmetry_log2"] == pytest.approx(np.log2(6.0))
    assert asym["q_direct"] < clean["q_direct"] - 0.25
    assert asym["q_direct"] < 0.60  # falls below the DIRECT decision threshold
    assert asym["comparison_action"] == "ABSTAIN"
    assert asym["measurement_quality"] == "LOW"


def test_wild_pav_in_bb_is_presence_only():
    scores = sc.score_features(_base_rows()).set_index("gene_id")
    pav = scores.loc["pav"]
    assert pav["homology_class"] == "PAV"
    assert pav["comparison_action"] == "PRESENCE_ONLY"
    assert pav["genotype_state"] == "BB"
    assert "ANNOTATION_ASYMMETRY" in pav["reason_tags"].split("|")
    assert pav["prediction_scope"] == "DIRECT"  # q_direct is the score scope; action is PRESENCE_ONLY
    assert pav["reason_tags"] != ""


def test_four_axes_assignments_and_pipe_multilabel_all_six_reasons():
    df = _base_rows()
    deep_bad = df.loc[df["gene_id"] == "clean"].iloc[0].to_dict()
    deep_bad.update({
        "gene_id": "everything_wrong", "orthogroup_id": "OG_BAD",
        "homology_class": "MANY_TO_MANY", "a_multiplicity": 4, "b_multiplicity": 4,
        "cds_length_a_bp": 200.0, "cds_length_b_bp": 1800.0,
        "parent_sequence_identity": 0.80, "cross_chromosome": True,
        "paralog_max_identity": 0.98, "paralog_max_kmer_overlap": 0.95,
        "high_identity_competitors": 3, "NumReads": 2.0, "InfRV": 50.0,
        "genotype_state": "BB", "genotype_posterior": 0.2,
        "transcript_structure_risk": 0.9,
    })
    scores = sc.score_features(pd.concat([df, pd.DataFrame([deep_bad])], ignore_index=True)).set_index("gene_id")
    tags = set(scores.loc["everything_wrong", "reason_tags"].split("|"))
    assert tags == set(sc.REASON_ORDER)
    assert scores.loc["everything_wrong", "measurement_quality"] in sc.QUALITY_CLASSES
    assert scores.loc["everything_wrong", "comparison_action"] == "ABSTAIN"
    assert all(scores[c].isin(vals).all() for c, vals in (
        ("homology_class", sc.HOMOLOGY_CLASSES),
        ("measurement_quality", sc.QUALITY_CLASSES),
        ("comparison_action", sc.ACTIONS)))


def test_external_json_config_changes_scores_and_is_deterministic(tmp_path):
    df = _base_rows()
    cfg = sc.load_config()
    assert "weights" in cfg and "penalties" in cfg and "thresholds" in cfg
    a = sc.score_features(df, cfg)
    b = sc.score_features(df.sample(frac=1.0, random_state=7), cfg)
    pd.testing.assert_frame_equal(a, b)  # sorted key output, no RNG
    changed = copy.deepcopy(cfg)
    changed["penalties"]["q_direct"]["paralog"] += 0.25
    c = sc.score_features(df, changed)
    assert c.set_index("gene_id").loc["tandem", "q_direct"] < a.set_index("gene_id").loc["tandem", "q_direct"]
    # Loading the same external JSON file through disk is reproducible.
    cfg_path = tmp_path / "changed_weights.json"
    cfg_path.write_text(json.dumps(changed), encoding="utf-8")
    d = sc.score_features(df, sc.load_config(cfg_path))
    pd.testing.assert_frame_equal(c, d)
    # Invalid/missing config members fail fast instead of silently using defaults.
    broken = copy.deepcopy(cfg)
    del broken["weights"]["q_direct"]["paralog"]
    with pytest.raises(sc.ScorerError):
        sc.validate_config(broken)


def test_missing_alias_derivation_and_feature_merge(tmp_path):
    """Features split into an observation table + static gene table are joined."""
    df = _base_rows().set_index("gene_id")
    obs = df.loc[["clean", "tandem", "pav"], ["sample_id", "NumReads", "TPM", "InfRV"]].reset_index()
    feats = _base_rows().drop(columns=["NumReads", "TPM", "InfRV"]).set_index("gene_id")
    # Pass only static features; aliases exercise lowercase/alt names.
    feats = feats.reset_index().rename(columns={
        "cds_length_a_bp": "cds_len_a", "cds_length_b_bp": "cds_len_b",
        "paralog_max_identity": "paralog_identity",
        "paralog_max_kmer_overlap": "kmer_overlap_with_paralogs",
    })
    merged = sc.merge_feature_tables(obs, feats)
    scores = sc.score_features(merged).set_index("gene_id")
    assert scores.loc["tandem", "homology_class"] == "MANY_TO_MANY"
    assert scores.loc["tandem", "comparison_action"] == "GROUP_ONLY"
    assert scores.loc["clean", "comparison_action"] == "DIRECT"
    assert scores.loc["pav", "comparison_action"] == "PRESENCE_ONLY"


def test_write_outputs_and_dual_table_contract(tmp_path):
    scores = sc.score_features(_base_rows())
    meta = sc.write_outputs(scores, tmp_path, metadata={"config_version": "test", "config_sha256": "x"})
    full = pd.read_csv(tmp_path / "comparability_full_scores.tsv", sep="\t")
    direct = pd.read_csv(tmp_path / "comparable_direct_genes.tsv", sep="\t")
    flagged = pd.read_csv(tmp_path / "flagged_for_targeted_study.tsv", sep="\t")
    assert len(full) == 4 and len(direct) == 1 and len(flagged) == 3
    assert set(direct["comparison_action"]) == {"DIRECT"}
    assert set(flagged["comparison_action"]) <= {"GROUP_ONLY", "PRESENCE_ONLY", "ABSTAIN"}
    assert set(flagged["gene_id"]) == {"asym", "tandem", "pav"}
    assert flagged["reason_tags"].notna().all() and flagged["reason_tags"].str.len().gt(0).all()
    for col in ("sample_id", "gene_id", "q_direct", "q_group", "prediction_scope",
                "homology_class", "measurement_quality", "comparison_action", "reason_tags"):
        assert col in full.columns
    assert meta["n_direct"] == 1 and meta["n_flagged"] == 3
    assert (tmp_path / "scorer_metadata.json").is_file()


def test_cli_merges_observation_and_feature_files_and_writes_three_tables(tmp_path):
    df = _base_rows()
    obs = df[["sample_id", "gene_id", "NumReads", "TPM", "InfRV"]].copy()
    feats = df.drop(columns=["NumReads", "TPM", "InfRV"]).copy()
    obs_path, feats_path = tmp_path / "obs.tsv", tmp_path / "features.tsv"
    obs.to_csv(obs_path, sep="\t", index=False)
    feats.to_csv(feats_path, sep="\t", index=False)
    out = tmp_path / "out"
    rc = sc.main(["--observations", str(obs_path), "--features", str(feats_path),
                  "--out-dir", str(out)])
    assert rc == 0
    for name in ("comparability_full_scores.tsv", "comparable_direct_genes.tsv",
                 "flagged_for_targeted_study.tsv", "scorer_metadata.json"):
        assert (out / name).is_file(), name
    full = pd.read_csv(out / "comparability_full_scores.tsv", sep="\t")
    assert len(full) == 4
    assert set(full["comparison_action"]) == {"DIRECT", "GROUP_ONLY", "PRESENCE_ONLY", "ABSTAIN"}
    meta = json.loads((out / "scorer_metadata.json").read_text(encoding="utf-8"))
    assert meta["config_sha256"] and meta["n_rows"] == 4


def test_end_to_end_pipe_into_comparability_benchmark(tmp_path):
    """The full-score q_direct table is a valid --q-direct input for T25a evaluator."""
    from scripts.sandbox.il_pan import evaluate_comparability_benchmark as ev

    features = _base_rows()
    scored = sc.score_features(features)
    features = features.set_index("gene_id")
    # a small synthetic truth/arm bundle consistent with the scored genes
    truth = features.reset_index()[["sample_id", "gene_id", "orthogroup_id"]].copy()
    truth["E_count"] = truth["gene_id"].map(
        {"clean": 500.0, "asym": 600.0, "tandem": 800.0, "pav": 120.0})
    truth["CDS_length_bp"] = truth["gene_id"].map(
        {"clean": 600.0, "asym": 300.0, "tandem": 900.0, "pav": 450.0})
    truth["chrom"] = "chr1"
    truth["start"] = [1000, 50_000, 120_000, 250_000]
    truth["end"] = truth["start"] + 500
    truth["homology_class"] = truth["gene_id"].map(
        {"clean": "ONE_TO_ONE", "asym": "ONE_TO_ONE", "tandem": "MANY_TO_MANY", "pav": "PAV"})
    arms = truth[["sample_id", "gene_id"]].copy()
    arms["arm"] = "Two-Pass-b"
    arms = arms.merge(features.reset_index()[["sample_id", "gene_id", "NumReads", "InfRV"]],
                      on=["sample_id", "gene_id"], how="left")
    arms["TPM"] = 100.0
    arms["InfRV_mean"] = 100.0
    arms["InfRV_var"] = 50.0
    truth_path = tmp_path / "truth.tsv"
    arms_path = tmp_path / "arms.tsv"
    q_path = tmp_path / "comparability_full_scores.tsv"
    truth.to_csv(truth_path, sep="\t", index=False)
    arms.to_csv(arms_path, sep="\t", index=False)
    scored.to_csv(q_path, sep="\t", index=False)
    out_dir = tmp_path / "eval"
    rc = ev.main(["--truth", str(truth_path), "--arms", str(arms_path),
                  "--q-direct", str(q_path), "--out-dir", str(out_dir),
                  "--target-arm", "Two-Pass-b", "--expected-arms", "Two-Pass-b",
                  "--bootstrap-B", "4", "--zero-look-attested"])
    assert rc == 0
    assert (out_dir / "benchmark_gates.json").is_file()
    assert (out_dir / "summary_table.tsv").is_file()
    gates = json.loads((out_dir / "benchmark_gates.json").read_text(encoding="utf-8"))
    assert set(gates["gates"]) == {"G1", "G2", "G3", "G4", "G5", "G6"}
    assert gates["metadata"]["n_scored_individual_gene_rows"] > 0
    # evaluate() API accepts the q-direct score subset directly as well.
    result = ev.evaluate(truth, arms, target_arm="Two-Pass-b",
                         q_direct=scored[["sample_id", "gene_id", "q_direct"]],
                         expected_arms=["Two-Pass-b"], B=4)
    assert "G3" in result["gates"] and result["n_scored_individual_gene_rows"] > 0


# ---------------------------------------------------------------------------
# T28a P1 regressions
# ---------------------------------------------------------------------------
def _clean_template() -> dict:
    return _base_rows().set_index("gene_id").loc["clean"].to_dict()


def test_pav_blank_same_chromosome_not_cross_chromosome_or_reference_bias():
    df = _base_rows().drop(columns=["cross_chromosome"]).copy()
    # same_chromosome column with blank/NaN for PAV, explicit False for another
    # non-PAV locus, True for clean, missing for asym/others.
    df["same_chromosome"] = pd.Series([np.nan] * len(df), index=df.index, dtype="object")
    df.loc[df["gene_id"] == "pav", "same_chromosome"] = np.nan
    df.loc[df["gene_id"] == "clean", "same_chromosome"] = True
    df.loc[df["gene_id"] == "asym", "same_chromosome"] = False
    df.loc[df["gene_id"] == "tandem", "same_chromosome"] = True
    scores = sc.score_features(df).set_index("gene_id")
    pav_tags = scores.loc["pav", "reason_tags"].split("|")
    assert "REFERENCE_BIAS" not in pav_tags
    assert "ANNOTATION_ASYMMETRY" in pav_tags and scores.loc["pav", "comparison_action"] == "PRESENCE_ONLY"
    assert "REFERENCE_BIAS" not in scores.loc["clean", "reason_tags"].split("|")
    # Explicit same_chromosome False for a non-PAV row is still cross-chromosome.
    assert "REFERENCE_BIAS" in scores.loc["asym", "reason_tags"].split("|")
    # PAV with cross_chromosome explicitly True is still not cross-penalized.
    df2 = _base_rows().copy()
    df2.loc[df2["gene_id"] == "pav", "cross_chromosome"] = True
    scores2 = sc.score_features(df2).set_index("gene_id")
    assert "REFERENCE_BIAS" not in scores2.loc["pav", "reason_tags"].split("|")


def test_probability_strict_validation_no_batch_contamination_and_percent_flag():
    base = _base_rows()
    baseline = base.copy()
    baseline.loc[baseline["gene_id"] == "clean", "parent_sequence_identity"] = 1.0
    modified = base.copy()
    modified.loc[modified["gene_id"] == "clean", "parent_sequence_identity"] = 1.0004
    # A single float-rounding value <=1.0005 is clamped individually and must
    # not rescale any other row (old batch-wide /100 contamination).
    pd.testing.assert_frame_equal(sc.score_features(baseline), sc.score_features(modified))
    for bad in (1.01, 1.5, 2.0, 50.0, 95.0):
        bad_df = base.copy()
        bad_df.loc[bad_df["gene_id"] == "clean", "paralog_max_identity"] = bad
        with pytest.raises(sc.ScorerError, match="percentage-scale|must be in"):
            sc.score_features(bad_df)
        bad_df2 = base.copy()
        bad_df2.loc[bad_df2["gene_id"] == "clean", "parent_sequence_identity"] = bad
        with pytest.raises(sc.ScorerError):
            sc.score_features(bad_df2)
    negative = base.copy()
    negative.loc[negative["gene_id"] == "clean", "genotype_posterior"] = -0.1
    with pytest.raises(sc.ScorerError, match="must be in"):
        sc.score_features(negative)
    # Explicit --percent-scale opt-in interprets >1 probability inputs as %.
    pct = base.copy()
    pct.loc[pct["gene_id"] == "clean", "parent_sequence_identity"] = 95.0
    frac = base.copy()
    frac.loc[frac["gene_id"] == "clean", "parent_sequence_identity"] = 0.95
    pd.testing.assert_frame_equal(sc.score_features(pct, percent_scale=True),
                                  sc.score_features(frac))


@pytest.mark.parametrize("column", ["E_count", "loss", "loss_cat_2x", "error",
                                    "abs_log2fc", "is_true_deg", "mismatch_stratum", "stratum"])
def test_forbidden_truth_columns_rejected(column):
    df = _base_rows()
    df[column] = 0.0
    with pytest.raises(sc.ScorerError, match="forbidden"):
        sc.score_features(df)
    feats = df.iloc[[0]].copy()
    obs = _base_rows().iloc[[0]][["sample_id", "gene_id", "NumReads", "TPM", "InfRV"]].copy()
    with pytest.raises(sc.ScorerError, match="forbidden"):
        sc.merge_feature_tables(obs, feats)


def test_removed_broad_aliases_state_and_bare_identity_and_explicit_paralog():
    row = _base_rows().iloc[[0]].drop(columns=["genotype_state", "parent_sequence_identity"]).copy()
    row["state"] = "AA"       # ignored broad alias
    row["identity"] = 0.50    # ignored broad alias
    scored = sc.score_features(row).iloc[0]
    assert scored["genotype_state"] == "UNKNOWN"
    assert "GENOTYPE_UNCERTAIN" in scored["reason_tags"].split("|")
    assert "REFERENCE_BIAS" not in scored["reason_tags"].split("|")  # default identity 0.99
    row_explicit = row.copy()
    row_explicit["parent_identity"] = 0.50
    scored_explicit = sc.score_features(row_explicit).iloc[0]
    assert "REFERENCE_BIAS" in scored_explicit["reason_tags"].split("|")
    # Explicit paralog_identity alias is accepted when no broad identity alias is used.
    pd_df = _base_rows().iloc[[0]].drop(columns=["paralog_max_identity"]).copy()
    pd_df["paralog_identity"] = 0.90
    pd_df["paralog_max_kmer_overlap"] = 0.92
    pd_df["high_identity_competitors"] = 2
    out = sc.score_features(pd_df).iloc[0]
    assert "PARALOG_AMBIGUITY" in out["reason_tags"].split("|")
    assert out["comparison_action"] == "GROUP_ONLY"


def test_high_infrv_zero_reads_coverage_and_structural_absence_never_direct():
    t = _clean_template()

    def variant(gid, **kw):
        r = dict(t)
        r.update(gene_id=gid, orthogroup_id="OG_" + gid)
        r.update(kw)
        return r

    df = pd.DataFrame([
        variant("clean"),
        variant("hi_infrv", InfRV=50.0),
        variant("missing_infrv", InfRV=np.nan),
        variant("zero_reads", NumReads=0.0),
        variant("low_cov", NumReads=2.0),
        variant("missing_cov", NumReads=np.nan),
        variant("unmeas", availability_status="UNMEASURABLE"),
        variant("struct", availability_status="STRUCTURAL_ABSENCE"),
    ])
    scores = sc.score_features(df).set_index("gene_id")
    assert scores.loc["clean", "comparison_action"] == "DIRECT"
    for gid in ("hi_infrv", "missing_infrv", "zero_reads", "low_cov",
                "missing_cov", "unmeas", "struct"):
        assert scores.loc[gid, "comparison_action"] != "DIRECT", gid
        assert scores.loc[gid, "reason_tags"] != "", gid
    hi = scores.loc["hi_infrv"]
    assert "HIGH_INFERENTIAL_UNCERTAINTY" in hi["reason_tags"].split("|")
    assert hi["coverage_status"] == "OK"
    assert "HIGH_INFERENTIAL_UNCERTAINTY" in scores.loc["missing_infrv", "reason_tags"].split("|")
    assert scores.loc["zero_reads", "coverage_status"] == "ZERO_READS"
    assert "INSUFFICIENT_COVERAGE" in scores.loc["zero_reads", "reason_tags"].split("|")
    # True low coverage vs missing coverage metadata are distinguished.
    assert scores.loc["low_cov", "coverage_status"] == "LOW_COVERAGE"
    assert scores.loc["missing_cov", "coverage_status"] == "MISSING_COVERAGE_METADATA"
    assert scores.loc["low_cov", "coverage_status"] != scores.loc["missing_cov", "coverage_status"]
    for gid in ("low_cov", "missing_cov"):
        assert "INSUFFICIENT_COVERAGE" in scores.loc[gid, "reason_tags"].split("|")
    assert scores.loc["unmeas", "availability_status"] == "UNMEASURABLE"
    assert {"INSUFFICIENT_COVERAGE", "PARALOG_AMBIGUITY"} <= set(
        scores.loc["unmeas", "reason_tags"].split("|"))
    assert scores.loc["struct", "availability_status"] == "STRUCTURAL_ABSENCE"
    assert {"ANNOTATION_ASYMMETRY", "INSUFFICIENT_COVERAGE"} <= set(
        scores.loc["struct", "reason_tags"].split("|"))


def test_flagged_includes_direct_tagged_and_gzip_and_partial_missing_homology(tmp_path):
    base = _base_rows()
    mild = base.loc[base["gene_id"] == "clean"].iloc[0].to_dict()
    mild.update(gene_id="mildref", orthogroup_id="OG_MILD", parent_sequence_identity=0.94)
    df = pd.concat([base, pd.DataFrame([mild])], ignore_index=True)
    # Partial missing homology_class with pandas 3.x string/NA semantics.
    df["homology_class"] = df["homology_class"].astype("string")
    df.loc[df["gene_id"] == "clean", "homology_class"] = pd.NA
    scores = sc.score_features(df)
    idx = scores.set_index("gene_id")
    assert idx.loc["mildref", "comparison_action"] == "DIRECT"
    assert "REFERENCE_BIAS" in idx.loc["mildref", "reason_tags"].split("|")
    # Missing explicit class falls back to multiplicity-derived ONE_TO_ONE.
    assert idx.loc["clean", "homology_class"] == "ONE_TO_ONE"
    out = tmp_path / "out"
    meta = sc.write_outputs(scores, out, metadata={"config_version": "test", "config_sha256": "x"})
    flagged = pd.read_csv(out / "flagged_for_targeted_study.tsv", sep="\t", keep_default_na=False)
    assert "mildref" in set(flagged["gene_id"])
    mild_row = flagged.loc[flagged["gene_id"] == "mildref"].iloc[0]
    assert mild_row["comparison_action"] == "DIRECT"
    assert "REFERENCE_BIAS" in mild_row["reason_tags"].split("|")
    direct = pd.read_csv(out / "comparable_direct_genes.tsv", sep="\t", keep_default_na=False)
    assert "mildref" in set(direct["gene_id"])
    assert meta["n_direct_with_reason_tags"] >= 1
    # .tsv.gz inputs are read transparently by the CLI; outputs match uncompressed.
    obs = df[["sample_id", "gene_id", "NumReads", "TPM", "InfRV"]].copy()
    feats = df.drop(columns=["NumReads", "TPM", "InfRV"]).copy()
    obs_gz, feats_gz = tmp_path / "obs.tsv.gz", tmp_path / "feats.tsv.gz"
    obs.to_csv(obs_gz, sep="\t", index=False, compression="gzip")
    feats.to_csv(feats_gz, sep="\t", index=False, compression="gzip")
    out_gz = tmp_path / "out_gz"
    rc = sc.main(["--observations", str(obs_gz), "--features", str(feats_gz),
                  "--out-dir", str(out_gz)])
    assert rc == 0
    full1 = pd.read_csv(out / "comparability_full_scores.tsv", sep="\t", keep_default_na=False)
    full2 = pd.read_csv(out_gz / "comparability_full_scores.tsv", sep="\t", keep_default_na=False)
    assert len(full1) == len(full2) == len(df)
    for col in ("sample_id", "gene_id", "comparison_action", "measurement_quality", "reason_tags"):
        assert full1[col].tolist() == full2[col].tolist(), col
