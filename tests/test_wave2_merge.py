"""T20 Wave-2 merge + canonical-dedup end-to-end tests on a synthetic fixture."""

from __future__ import annotations

import json
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scripts.sandbox.coexpr import merge_wave2_and_run_cards as merge

GENES = [
    "Solyc12g008980",  # LCYE
    "Solyc03g031860",  # PSY1
    "Solyc05g012020",  # RIN
    "Solyc04g012020",  # ASAT2
    "Solyc11g067270",  # ASAT3
    "Solyc01g105580",  # ASAT4
] + [f"Solyc99g0000{i:02d}" for i in range(1, 19)]


def _write_tpm(path: Path, samples: list[str], seed: int = 7) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    df = pd.DataFrame(
        rng.lognormal(mean=4.0, sigma=0.8, size=(len(GENES), len(samples))),
        index=GENES, columns=samples,
    )
    df.to_csv(path, sep="\t", compression="gzip")
    return df


def _qc(samples: list[str], low_map: set[str] | None = None) -> pd.DataFrame:
    rng = np.random.default_rng(19)
    rows = []
    for s in samples:
        rows.append({
            "gsm": s,
            "inferred_protocol_task1": "polyA_likely",
            "chloroplast_read_frac": round(float(rng.uniform(0.001, 0.02)), 5),
            "rrna_read_frac": round(float(rng.uniform(0.001, 0.04)), 5),
            "salmon_percent_mapped": 5.0 if (low_map and s in low_map) else 95.0,
            "fastp_after_reads": int(rng.integers(2_000_000, 5_000_000)),
            "fastp_gc_content": round(float(rng.uniform(0.40, 0.45)), 4),
        })
    return pd.DataFrame(rows)


def _fixture(tmp_path: Path) -> dict:
    pilot_dir = tmp_path / "pilot"
    wave2_dir = tmp_path / "wave2"
    pilot_dir.mkdir()
    wave2_dir.mkdir()

    pilot_groups = {
        "GSE_P1": [("GSM_P1_1", "fruit"), ("GSM_P1_2", "leaf"),
                   ("GSM_P1_3", "leaf"), ("GSM_P1_4", "fruit")],
        "GSE_P2": [("GSM_P2_1", "leaf"), ("GSM_P2_2", "root"),
                   ("GSM_P2_3", "leaf"), ("GSM_P2_4", "root")],
        "GSE_P3": [("GSM_P3_1", "fruit"), ("GSM_P3_2", "leaf"),
                   ("GSM_P3_3", "fruit"), ("GSM_P3_4", "leaf")],
    }
    pilot_samples = [s for rows in pilot_groups.values() for s, _ in rows]
    overlap = ["GSM_P1_1", "GSM_P2_1"]
    w1 = [f"GSM_W1_{i}" for i in range(1, 7)]
    w2 = [f"GSM_W2_{i}" for i in range(1, 5)]
    w3 = [f"GSM_W3_{i}" for i in range(1, 5)]
    x_studies = {
        f"GSE_X{i}": [f"GSM_X{i}_{j}" for j in range(1, 5)]
        for i in range(1, 11)
    }
    x_samples = [s for rows in x_studies.values() for s in rows]
    low = ["GSM_LOWMAP"]
    wave2_samples = overlap + w1 + w2 + w3 + x_samples + low

    all_samples = list(dict.fromkeys(pilot_samples + wave2_samples))
    full = _write_tpm(tmp_path / "_all.tsv.gz", all_samples)
    # Wave2's copy of the second overlap deliberately differs (>1e-3 warning).
    wave_full = full.copy()
    wave_full.loc[:, "GSM_P2_1"] = wave_full.loc[:, "GSM_P2_1"] + 2.0
    full.loc[:, pilot_samples].to_csv(
        pilot_dir / "tomato_full_tpm_matrix.tsv.gz", sep="\t", compression="gzip")
    wave_full.loc[:, wave2_samples].to_csv(
        wave2_dir / "tomato_full_tpm_matrix.tsv.gz", sep="\t", compression="gzip")

    _qc(pilot_samples).to_csv(
        pilot_dir / "tomato_full_qc_fingerprints.csv", index=False)
    _qc(wave2_samples, low_map=set(low)).to_csv(
        wave2_dir / "tomato_full_qc_fingerprints.csv", index=False)

    pilot_manifest_rows = []
    canonical_rows = []
    for gse, rows in pilot_groups.items():
        for gsm, tissue in rows:
            pilot_manifest_rows.append({"gsm": gsm, "gse": gse,
                                        "tissue_v2": tissue})
            canonical_rows.append({
                "gsm": gsm, "gse": gse, "tissue": tissue,
                "tissue_v2": tissue, "tissue_raw": tissue,
                "title": tissue, "chars": tissue,
            })
    pilot_manifest = pd.DataFrame(pilot_manifest_rows)
    manifest_path = tmp_path / "pilot_manifest.csv"
    pilot_manifest.to_csv(manifest_path, index=False)
    canonical = pd.DataFrame(canonical_rows)
    canonical_path = tmp_path / "canonical.csv"
    canonical.to_csv(canonical_path, index=False)

    wave2_rows = []
    # A SuperSeries/subseries pair on W1; the two pilot overlap GSMs belong to
    # GSE_WSUPER, so canonical study dedup must merge P1 + P2 + W1 + WSUPER.
    for gsm in w1:
        tissue = "fruit" if gsm in ("GSM_W1_1", "GSM_W1_3", "GSM_W1_5") else "leaf"
        for gse in ("GSE_W1", "GSE_WSUPER"):
            wave2_rows.append({"gsm": gsm, "gse": gse,
                               "tissue_v2": tissue,
                               "wave2_category": "pericarp_ripening"})
    for gsm in overlap:
        wave2_rows.append({"gsm": gsm, "gse": "GSE_WSUPER",
                           "tissue_v2": "fruit",
                           "wave2_category": "pericarp_ripening"})
    for gsm in w2:
        tissue = "root" if gsm in ("GSM_W2_2", "GSM_W2_4") else "leaf"
        wave2_rows.append({"gsm": gsm, "gse": "GSE_W2",
                           "tissue_v2": tissue, "wave2_category": "il_bil"})
    for gsm in w3:
        wave2_rows.append({"gsm": gsm, "gse": "GSE_W3",
                           "tissue_v2": "leaf", "wave2_category": "trichome"})
    for gse, samples in x_studies.items():
        for gsm in samples:
            wave2_rows.append({"gsm": gsm, "gse": gse,
                               "tissue_v2": "leaf",
                               "wave2_category": "il_bil"})
    wave2_rows.append({"gsm": "GSM_LOWMAP", "gse": "GSE_W2",
                       "tissue_v2": "leaf", "wave2_category": "il_bil"})
    wave2_manifest = pd.DataFrame(wave2_rows)
    wave2_manifest_path = tmp_path / "wave2_manifest.csv"
    wave2_manifest.to_csv(wave2_manifest_path, index=False)

    gmt = tmp_path / "tiny.gmt"
    gmt.write_text(
        "GO:0000001\tprocess1\tSolyc12g008980\tSolyc03g031860\tSolyc99g000001\n"
        "GO:0000002\tprocess2\tSolyc04g012020\tSolyc11g067270\tSolyc99g000002\n",
        encoding="utf-8")
    rng = np.random.default_rng(23)
    gse_counts = pd.DataFrame(
        rng.integers(3_000, 12_000, size=(len(GENES), 8)),
        index=GENES, columns=[f"GSE_EXT_{i}" for i in range(1, 9)],
    )
    gse_path = tmp_path / "tiny_gse.tsv.gz"
    gse_counts.to_csv(gse_path, sep="\t", compression="gzip")

    return {
        "pilot_dir": pilot_dir, "wave2_dir": wave2_dir,
        "pilot_manifest": manifest_path,
        "wave2_manifest": wave2_manifest_path,
        "canonical": canonical_path, "gmt": gmt, "gse": gse_path,
        "out_dir": tmp_path / "out",
        "pilot_samples": pilot_samples, "wave2_samples": wave2_samples,
    }


def test_wave2_merge_end_to_end(tmp_path):
    fx = _fixture(tmp_path)
    argv = [
        "--pilot-dir", str(fx["pilot_dir"]),
        "--wave2-dir", str(fx["wave2_dir"]),
        "--manifests", str(fx["pilot_manifest"]), str(fx["wave2_manifest"]),
        "--clean-meta", str(fx["canonical"]),
        "--out-dir", str(fx["out_dir"]),
        "--min-mapped", "10",
        "--top", "10",
        "--gmt", str(fx["gmt"]),
        "--gse", str(fx["gse"]),
    ]
    rc = merge.main(argv)
    assert rc == 0
    out = fx["out_dir"]

    # Matrix/QC gate: 12 pilot + 54 gated wave2 new; low-map rejected.
    joint = pd.read_csv(out / "joint_tpm_matrix.tsv.gz", sep="\t", index_col=0)
    assert joint.shape == (len(GENES), 66)
    assert "GSM_LOWMAP" not in joint.columns
    assert {"GSM_P1_1", "GSM_P2_1"}.issubset(joint.columns)
    joint_qc = pd.read_csv(out / "joint_qc_fingerprints.csv")
    assert len(joint_qc) == 66
    assert "GSM_LOWMAP" not in set(joint_qc["gsm"])

    audit = json.loads((out / "wave2_gain_audit.json").read_text(encoding="utf-8"))
    assert audit["resumed_from_checkpoint"] is False
    assert audit["transcript_axis"]["identical"] is True
    assert audit["samples"]["kept_pilot"] == 12
    assert audit["samples"]["kept_wave2"] == 54
    assert audit["samples"]["overlaps"] == 2
    assert audit["samples"]["kept_total"] == 66
    assert len(audit["overlaps"]) == 2
    assert sum(x["exceeds_1e-3"] for x in audit["overlaps"]) == 1
    assert len(audit["warnings"]) >= 1
    assert audit["rejected"]["n_wave2"] == 1
    assert audit["rejected"]["wave2"][0]["gsm"] == "GSM_LOWMAP"
    assert audit["before"]["n_canonical_studies"] == 3
    # P1 + P2 + W1 + WSUPER collapse into one cross-wave canonical study.
    assert audit["after"]["n_canonical_studies"] == 14
    assert audit["after"]["trichome_samples"] >= 4
    assert audit["after"]["trichome_samples"] > audit["before"]["trichome_samples"]
    assert audit["gain"]["n_gsms_added"] == 54

    # ASAT support/N_eff gain keys and positive gain.
    assert set(audit["asat"]["before"]) == {"ASAT2", "ASAT3", "ASAT4"}
    for label in ("ASAT2", "ASAT3", "ASAT4"):
        assert audit["asat"]["after"][label]["bait_valid_studies"] >= 14
        assert audit["asat"]["gain"][label]["bait_valid_studies_gain"] >= 1
        assert audit["asat"]["gain"][label]["max_pair_n_valid_studies_gain"] >= 1
        assert audit["asat"]["gain"][label]["max_pair_N_eff_gain"] > 0

    # Cards + PI highlights are generated with v2 columns.
    for fname in ("lcye_psy1_rin_cards_v2.csv", "asat234_cards_v2.csv",
                  "pi_gold_highlights_v2.csv"):
        assert (out / fname).is_file()
    cards = pd.read_csv(out / "asat234_cards_v2.csv")
    required = {
        "r_within_shrunk", "r_within_lcb90", "evidence_tier",
        "go_n_terms", "go_terms_preview", "shared_go_with_bait",
        "shared_go_with_bait_n", "r_gse151451_pericarp",
        "gse151451_sign_agree",
    }
    assert required.issubset(cards.columns)
    assert {"ASAT2", "ASAT3", "ASAT4"}.issubset(set(cards["bait_label"]))
    assert (out / "pi_gold_highlights_v2.csv").is_file()
    assert (out / "joint_sample_metadata.csv").is_file()
    assert (out / "evidence_cards_summary.json").is_file()

    # A second invocation resumes the joint-matrix checkpoint without changing
    # the sample accounting (resumable and deterministic).
    assert merge.main(argv) == 0
    audit2 = json.loads((out / "wave2_gain_audit.json").read_text(encoding="utf-8"))
    assert audit2["resumed_from_checkpoint"] is True
    assert audit2["samples"] == audit["samples"]


def test_wave2_merge_excludes_gse151451_even_without_pilot_or_clean_meta(tmp_path):
    """P0 T22-01: a GSE151451-only GSM must be hard-excluded before QC."""
    fx = _fixture(tmp_path)
    gsm = "GSM_GSE151451_LEAK"
    wave_dir = fx["wave2_dir"]
    wave = pd.read_csv(wave_dir / "tomato_full_tpm_matrix.tsv.gz", sep="\t",
                       index_col=0)
    rng = np.random.default_rng(101)
    wave[gsm] = rng.lognormal(mean=4.0, sigma=0.8, size=len(GENES))
    wave.to_csv(wave_dir / "tomato_full_tpm_matrix.tsv.gz", sep="\t",
                compression="gzip")
    qc = pd.read_csv(wave_dir / "tomato_full_qc_fingerprints.csv")
    extra = qc.iloc[[0]].copy()
    extra["gsm"] = gsm
    pd.concat([qc, extra], ignore_index=True).to_csv(
        wave_dir / "tomato_full_qc_fingerprints.csv", index=False)
    manifest = pd.read_csv(fx["wave2_manifest"])
    manifest = pd.concat([
        manifest,
        pd.DataFrame([{"gsm": gsm, "gse": "GSE151451",
                       "tissue_v2": "leaf", "wave2_category": "il_bil",
                       "line_name": "IL_EXTERNAL_REPLICATION_TEST"}]),
    ], ignore_index=True)
    manifest.to_csv(fx["wave2_manifest"], index=False)
    pilot_manifest = pd.read_csv(fx["pilot_manifest"])
    canonical = pd.read_csv(fx["canonical"])
    assert gsm not in set(pilot_manifest["gsm"])
    assert gsm not in set(canonical["gsm"])

    argv = [
        "--pilot-dir", str(fx["pilot_dir"]),
        "--wave2-dir", str(wave_dir),
        "--manifests", str(fx["pilot_manifest"]), str(fx["wave2_manifest"]),
        "--clean-meta", str(fx["canonical"]),
        "--out-dir", str(fx["out_dir"]),
        "--min-mapped", "10", "--top", "10",
        "--gmt", str(fx["gmt"]), "--gse", str(fx["gse"]),
    ]
    assert merge.main(argv) == 0
    out = fx["out_dir"]
    joint = pd.read_csv(out / "joint_tpm_matrix.tsv.gz", sep="\t", index_col=0)
    assert gsm not in joint.columns
    audit = json.loads((out / "wave2_gain_audit.json").read_text(encoding="utf-8"))
    assert audit["exclusions"]["n_excluded_gsms"] == 1
    assert audit["exclusions"]["n_excluded_wave2"] == 1
    assert audit["exclusions"]["n_excluded_pilot"] == 0
    ledger = pd.read_csv(out / "excluded_studies_ledger.tsv", sep="\t")
    assert list(ledger.columns) == ["gsm", "wave", "matched_study",
                                    "wave2_category", "line_name", "reason"]
    row = ledger.loc[ledger["gsm"].eq(gsm)].iloc[0]
    assert row["matched_study"] == "GSE151451"
    assert row["wave2_category"] == "il_bil"
    assert row["line_name"] == "IL_EXTERNAL_REPLICATION_TEST"
    assert "excluded_study:GSE151451" in row["reason"]
    assert audit["samples"]["kept_total"] == 66


def test_read_matrix_rejects_duplicate_raw_header(tmp_path):
    """P1 T22-07: detect duplicate raw headers before pandas renames them."""
    path = tmp_path / "dup_header.tsv.gz"
    with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
        handle.write("gene\tGSM1\tGSM1\nG1\t1\t2\n")
    with pytest.raises(ValueError, match="duplicate raw matrix column"):
        merge._read_matrix(path)


def test_read_qc_rejects_mapping_conflict_and_is_order_invariant(tmp_path):
    """P1 T22-07: mapping conflicts fail; compatible duplicate rows collapse."""
    cols = ["gsm", "salmon_percent_mapped", "note"]
    conflict = pd.DataFrame([
        ["GSM1", 95.0, "a"], ["GSM1", 95.0001, "a"], ["GSM2", 90.0, "b"],
    ], columns=cols)
    path = tmp_path / "qc_conflict.csv"
    conflict.to_csv(path, index=False)
    with pytest.raises(ValueError, match="conflicting salmon_percent_mapped"):
        merge._read_qc(path)

    rows_a = pd.DataFrame([
        ["GSM1", 95.0, "same"], ["GSM1", 95.0, "same"], ["GSM2", 90.0, "x"],
    ], columns=cols)
    rows_b = rows_a.iloc[[1, 0, 2]].reset_index(drop=True)
    path_a, path_b = tmp_path / "qc_a.csv", tmp_path / "qc_b.csv"
    rows_a.to_csv(path_a, index=False)
    rows_b.to_csv(path_b, index=False)
    qc_a, qc_b = merge._read_qc(path_a), merge._read_qc(path_b)
    assert qc_a.equals(qc_b)
    assert len(qc_a) == 2
    assert any("duplicate QC rows for GSM1" in w for w in qc_a.attrs["warnings"])

    # Same mapping but different non-mapping fields: deterministic representative.
    rows_c = pd.DataFrame([
        ["GSM1", 95.0, "z"], ["GSM1", 95.0, "a"], ["GSM2", 90.0, "x"],
    ], columns=cols)
    rows_d = rows_c.iloc[[1, 0, 2]].reset_index(drop=True)
    path_c, path_d = tmp_path / "qc_c.csv", tmp_path / "qc_d.csv"
    rows_c.to_csv(path_c, index=False)
    rows_d.to_csv(path_d, index=False)
    qc_c, qc_d = merge._read_qc(path_c), merge._read_qc(path_d)
    assert qc_c.equals(qc_d)
    assert qc_c.loc[qc_c["gsm"].eq("GSM1"), "note"].iloc[0] == "a"


def test_overlap_pilot_failure_keeps_passing_wave2_copy(tmp_path):
    """P1 T22-07: a failed pilot overlap must not delete a passing wave2 copy."""
    fx = _fixture(tmp_path)
    qc_path = fx["pilot_dir"] / "tomato_full_qc_fingerprints.csv"
    qc = pd.read_csv(qc_path)
    qc.loc[qc["gsm"].eq("GSM_P1_1"), "salmon_percent_mapped"] = 5.0
    qc.to_csv(qc_path, index=False)
    argv = [
        "--pilot-dir", str(fx["pilot_dir"]),
        "--wave2-dir", str(fx["wave2_dir"]),
        "--manifests", str(fx["pilot_manifest"]), str(fx["wave2_manifest"]),
        "--clean-meta", str(fx["canonical"]),
        "--out-dir", str(fx["out_dir"]),
        "--min-mapped", "10", "--top", "10",
        "--gmt", str(fx["gmt"]), "--gse", str(fx["gse"]),
    ]
    assert merge.main(argv) == 0
    out = fx["out_dir"]
    joint = pd.read_csv(out / "joint_tpm_matrix.tsv.gz", sep="\t", index_col=0)
    assert joint.columns.is_unique
    assert "GSM_P1_1" in joint.columns
    audit = json.loads((out / "wave2_gain_audit.json").read_text(encoding="utf-8"))
    assert audit["samples"]["kept_pilot"] == 11
    assert audit["samples"]["kept_wave2"] == 55
    assert audit["samples"]["kept_total"] == 66
    assert audit["samples"]["wave2_replacements"] == 1
    rec = next(x for x in audit["overlaps"] if x["gsm"] == "GSM_P1_1")
    assert rec["chosen"] == "wave2_replacement_for_failed_pilot"
    assert rec["pilot_qc_ok"] is False and rec["wave2_qc_ok"] is True
    assert any("wave2 copy retained" in w for w in audit["warnings"])


def test_manifest_blank_and_non_srr_run_rows_are_filtered_and_counted(tmp_path):
    path = tmp_path / "manifest.csv"
    pd.DataFrame([
        {"gsm": "GSM1", "gse": "GSE1", "run_accession": "SRR100"},
        {"gsm": "GSM2", "gse": "GSE2", "run_accession": ""},
        {"gsm": "GSM3", "gse": "GSE3", "run_accession": "ERR100"},
        {"gsm": "GSM4", "gse": "GSE4", "run_accession": "SRR400"},
    ]).to_csv(path, index=False)
    resolved, all_rows, info = merge._read_manifest_frame(path)
    assert set(resolved["gsm"]) == {"GSM1", "GSM4"}
    assert len(all_rows) == 4 and info["rows"] == 4
    assert info["n_blank_run_rows"] == 1
    assert info["n_non_srr_run_rows"] == 1
    assert info["n_resolved_rows"] == 2 and info["n_resolved_gsms"] == 2
