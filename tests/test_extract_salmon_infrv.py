"""Tests for extract_salmon_infrv.py and the real-NCBI-header handling of the ortholog builder (T26b)."""

from __future__ import annotations

import gzip
import json

import numpy as np
import pandas as pd
import pytest

from scripts.sandbox.il_pan import build_cross_species_orthologs as ortho
from scripts.sandbox.il_pan import extract_salmon_infrv as infrv


def quant_dir(path, counts, boots, tpm=None, num_bootstraps=None, dtype=np.float32, write_boots=True):
    """A Salmon-like directory: quant.sf, aux_info/meta_info.json, bootstraps.gz."""
    (path / "aux_info" / "bootstrap").mkdir(parents=True)
    n_tx = len(counts)
    pd.DataFrame({"Name": [f"tx{i + 1}" for i in range(n_tx)], "Length": [1000] * n_tx,
                  "EffectiveLength": [900] * n_tx, "TPM": tpm if tpm is not None else list(counts),
                  "NumReads": list(counts)}).to_csv(path / "quant.sf", sep="\t", index=False)
    n_boot = len(boots) if num_bootstraps is None else num_bootstraps
    (path / "aux_info" / "meta_info.json").write_text(json.dumps({"num_bootstraps": n_boot}), encoding="utf-8")
    if write_boots:
        infrv.write_bootstraps(path / "aux_info" / "bootstrap" / "bootstraps.gz", np.asarray(boots, dtype=float), dtype)
    return path


def test_binary_bootstraps_round_trip_float32_and_float64(tmp_path):
    matrix = np.arange(6, dtype=float).reshape(3, 2) * 0.5
    for dtype in (np.float32, np.float64):
        path = tmp_path / f"bootstraps_{np.dtype(dtype).itemsize}.gz"
        infrv.write_bootstraps(path, matrix, dtype)
        with gzip.open(path, "rb") as handle:                       # really gzip, really binary, fixed width
            assert len(handle.read()) == matrix.size * np.dtype(dtype).itemsize
        back = infrv.read_bootstraps(path, 3, 2)
        assert back.shape == (3, 2) and np.allclose(back, matrix)


def test_bootstraps_with_wrong_size_are_refused(tmp_path):
    path = tmp_path / "b.gz"
    infrv.write_bootstraps(path, np.ones((3, 2)), np.float32)
    with pytest.raises(infrv.InfrvError, match="fit neither"):
        infrv.read_bootstraps(path, 4, 2)
    with pytest.raises(infrv.InfrvError, match="fit neither"):
        infrv.read_bootstraps(path, 3, 3)
    with pytest.raises(infrv.InfrvError, match="cannot read"):
        infrv.read_bootstraps(tmp_path / "missing.gz", 3, 2)


def test_infrv_is_the_exact_swish_formula():
    mean = np.array([0.0, 5.0, 10.0, 100.0])
    var = np.array([0.0, 10.0, 5.0, 400.0])
    expected = np.maximum(0, (var - mean) / (mean + 5)) + 0.01
    assert np.allclose(infrv.inf_rv(mean, var), expected)
    assert infrv.inf_rv(10.0, 5.0) == pytest.approx(0.01)            # under-dispersed: floor at 0.01
    assert infrv.inf_rv(5.0, 10.0) == pytest.approx(0.01 + 5 / 10)
    assert infrv.inf_rv(100.0, 400.0) == pytest.approx(0.01 + 300 / 105)


def test_quant_table_values_and_long_table_schema(tmp_path):
    boots = [[10.0, 0.0], [12.0, 4.0], [8.0, 2.0]]                  # bootstrap x target
    directory = quant_dir(tmp_path / "s1", [30.0, 5.0], boots, tpm=[3.0, 0.5])
    table = infrv.extract({"s1": directory})
    assert list(table.columns) == list(infrv.COLUMNS)
    mean, var = np.array(boots).mean(axis=0), np.array(boots).var(axis=0, ddof=1)
    assert not np.allclose(var, np.array(boots).var(axis=0))            # not the population variance
    manual = np.array([np.mean(b) for b in np.array(boots).T]), np.array(
        [sum((x - np.mean(b)) ** 2 for x in b) / (len(b) - 1) for b in np.array(boots).T])
    assert np.allclose((table["InfRV_mean"].values, table["InfRV_var"].values), manual)
    assert np.allclose(table["InfRV"], np.maximum(0, (var - mean) / (mean + 5)) + 0.01)
    assert np.allclose(table["boot_cv"], np.sqrt(var) / (mean + 1))
    assert list(table["NumReads"]) == [30.0, 5.0] and list(table["TPM"]) == [3.0, 0.5]
    assert list(table["sample_id"]) == ["s1", "s1"] and list(table["gene_id"]) == ["tx1", "tx2"]
    assert infrv.inf_rv(mean[0], var[0]) == pytest.approx(0.01)        # tx1 is under-dispersed: the floor


def test_tx_map_sums_transcripts_before_computing(tmp_path):
    boots = [[10.0, 0.0, 100.0], [20.0, 10.0, 80.0], [30.0, 20.0, 100.0], [0.0, 0.0, 120.0]]
    directory = quant_dir(tmp_path / "s1", [15.0, 7.5, 100.0], boots)
    tx_map = tmp_path / "tx2gene.tsv"
    tx_map.write_text("tx_id\tgene_id\ntx1\tG1\ntx2\tG1\ntx3\tG2\n", encoding="utf-8")
    table = infrv.extract({"s1": directory}, tx_map).set_index("gene_id")
    assert list(table.index) == ["G1", "G2"]
    assert table.loc["G1", "NumReads"] == 22.5 and table.loc["G1", "TPM"] == 22.5
    g1 = np.array([10.0, 30.0, 50.0, 0.0])                          # tx1 + tx2 in every bootstrap
    assert table.loc["G1", "InfRV_mean"] == pytest.approx(g1.mean())
    assert table.loc["G1", "InfRV_var"] == pytest.approx(g1.var(ddof=1))   # sample variance, ddof=1
    assert table.loc["G1", "InfRV_var"] != pytest.approx(g1.var(ddof=0))
    assert table.loc["G1", "InfRV"] == pytest.approx(float(infrv.inf_rv(g1.mean(), g1.var(ddof=1))))
    g2 = np.array([100.0, 80.0, 100.0, 120.0])
    assert table.loc["G2", "boot_cv"] == pytest.approx(np.sqrt(g2.var(ddof=1)) / (g2.mean() + 1))


def test_single_bootstrap_is_refused(tmp_path):
    directory = quant_dir(tmp_path / "s1", [10.0, 20.0], [[1.0, 2.0]])
    with pytest.raises(infrv.InfrvError, match="at least 2"):
        infrv.extract({"s1": directory})


def test_tx_map_identical_duplicates_are_deduplicated(tmp_path):
    directory = quant_dir(tmp_path / "s1", [10.0, 20.0], [[1.0, 2.0], [3.0, 4.0]])
    tx_map = tmp_path / "tx2gene.tsv"
    tx_map.write_text("tx_id\tgene_id\ntx1\tG1\ntx1\tG1\ntx2\tG2\ntx2\tG2\n", encoding="utf-8")   # each row twice
    table = infrv.extract({"s1": directory}, tx_map)
    assert list(table["gene_id"]) == ["G1", "G2"] and list(table["NumReads"]) == [10.0, 20.0]


@pytest.mark.parametrize("breaks", ["num_bootstraps_zero", "num_bootstraps_missing", "bootstraps_missing",
                                    "wrong_count", "no_quant"])
def test_broken_quant_directories_fail_fast(tmp_path, breaks):
    directory = quant_dir(tmp_path / "s1", [10.0, 20.0], [[1.0, 2.0], [3.0, 4.0]], write_boots=breaks != "bootstraps_missing")
    meta = directory / "aux_info" / "meta_info.json"
    if breaks == "num_bootstraps_zero":
        meta.write_text(json.dumps({"num_bootstraps": 0}), encoding="utf-8")
        pattern = "num_bootstraps is 0"
    elif breaks == "num_bootstraps_missing":
        meta.write_text(json.dumps({"salmon_version": "x"}), encoding="utf-8")
        pattern = "num_bootstraps is None"
    elif breaks == "bootstraps_missing":
        pattern = "is missing"
    elif breaks == "wrong_count":
        meta.write_text(json.dumps({"num_bootstraps": 3}), encoding="utf-8")   # 3 x 2 floats do not fill the file
        pattern = "fit neither"
    else:
        (directory / "quant.sf").unlink()
        pattern = "no quant.sf"
    with pytest.raises(infrv.InfrvError, match=pattern):
        infrv.extract({"s1": directory})


def test_tx_map_problems_are_refused(tmp_path):
    directory = quant_dir(tmp_path / "s1", [10.0, 20.0], [[1.0, 2.0], [3.0, 4.0]])
    tx_map = tmp_path / "tx2gene.tsv"
    tx_map.write_text("tx_id\tgene_id\ntx9\tG1\n", encoding="utf-8")
    with pytest.raises(infrv.InfrvError, match="tx1 is not in --tx-map"):
        infrv.extract({"s1": directory}, tx_map)
    tx_map.write_text("tx_id\tgene_id\ntx1\tG1\ntx1\tG2\n", encoding="utf-8")
    with pytest.raises(infrv.InfrvError, match="more than one gene"):
        infrv.extract({"s1": directory}, tx_map)


def test_cli_writes_the_long_table(tmp_path, capsys):
    directory = quant_dir(tmp_path / "s1", [10.0, 20.0], [[1.0, 2.0], [3.0, 4.0]])
    out = tmp_path / "infrv.tsv"
    assert infrv.main(["--quant", f"s1={directory}", "--out", str(out)]) == 0
    table = pd.read_csv(out, sep="\t")
    assert list(table.columns) == list(infrv.COLUMNS) and len(table) == 2
    assert infrv.main(["--quant", "bad", "--out", str(out)]) == 1


# --------------------------------------------------------------------- real NCBI rice headers

NIPPONBARE = (">lcl|NC_089035.1_cds_XP_066160607.1_1 [gene=LOC4326813] [db_xref=GeneID:4326813] "
              "[protein=uncharacterized protein isoform X1] [protein_id=XP_066160607.1] "
              "[location=join(7851..8018,8759..8857,9859..9962)] [gbkey=CDS]")
NIPPONBARE_SHORT_ISOFORM = (">lcl|NC_089035.1_cds_XP_066160608.1_2 [gene=LOC4326813] "
                            "[protein=uncharacterized protein isoform X2] [protein_id=XP_066160608.1] "
                            "[location=join(7851..8018,8759..8857)] [gbkey=CDS]")
INDICA = (">lcl|CM000126.1_cds_EEC69755.1_1 [locus_tag=OsI_00001] [protein=hypothetical protein] "
          "[protein_id=EEC69755.1] [location=join(18113..19150,19344..20165)] [gbkey=CDS]")
ASSEMBLY_REPORT = ("# Organism name:  Oryza sativa Japonica Group\n"
                   "1\tassembled-molecule\t1\tChromosome\tCP132235.1\t=\tNC_089035.1\tPrimary Assembly\t43929697\tna\n"
                   "MT\tassembled-molecule\tMT\tMitochondrion\tna\t=\tNC_011033.1\tNon-nuclear\t \tna\n"
                   "# Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\n"
                   "GenBank-Accn\t<na>\t=\t13\n")


def test_real_ncbi_header_parsing():
    assert ortho.accession_of(NIPPONBARE) == "NC_089035.1"
    assert ortho.accession_of(INDICA) == "CM000126.1"
    assert ortho.gene_id_of(NIPPONBARE, "x", "auto") == "LOC4326813"          # gene=, not the isoform's protein_id
    assert ortho.gene_id_of(INDICA, "x", "auto") == "OsI_00001"
    assert ortho.coordinates(NIPPONBARE) == ("", "", "")                      # no [chromosome=] in cds_from_genomic
    report = ortho.coordinates(NIPPONBARE, {"NC_089035": "1"})
    assert report == ("1", "7851", "9962")                                    # genomic span of the join()
    assert ortho.coordinates(INDICA, {"CM000126": "1"}) == ("1", "18113", "20165")


def test_assembly_report_and_two_column_maps(tmp_path):
    report = tmp_path / "report.txt"
    report.write_text(ASSEMBLY_REPORT, encoding="utf-8")
    assert ortho.read_accession_map(report) == {"NC_089035": "1", "NC_011033": "MT"}   # legend rows are not entries
    pairs = tmp_path / "map.tsv"
    pairs.write_text("CM000126.1\t1\nCM000135.2\t10\n", encoding="utf-8")
    assert ortho.read_accession_map(pairs) == {"CM000126": "1", "CM000135": "10"}       # version is dropped
    (tmp_path / "empty.tsv").write_text("# nothing here\n", encoding="utf-8")
    with pytest.raises(ortho.OrthologError, match="no accession"):
        ortho.read_accession_map(tmp_path / "empty.tsv")


def test_isoforms_collapse_to_the_longest_cds(tmp_path):
    cds_a, cds_b = tmp_path / "a.fna.gz", tmp_path / "b.fna"
    root = "ACGT" * 250
    with gzip.open(cds_a, "wt") as handle:
        handle.write(f"{NIPPONBARE}\n{root[:600]}\n{NIPPONBARE_SHORT_ISOFORM}\n{root[:300]}\n")
        handle.write(INDICA.replace("CM000126.1", "CM000127.1").replace("OsI_00001", "LOC4326813") + f"\n{root[:500]}\n")
        handle.write(f">[gene=LOC4326813] [protein_id=XP_2.1] [location=join(5..{len(root) + 4})] [gbkey=CDS]\n{root}\n")
    with open(cds_b, "w") as handle:
        handle.write(INDICA + f"\n{root[:900]}\n")
    records = ortho.collapse_isoforms(ortho.read_fasta(cds_a))
    assert [(r["id"], r["len"]) for r in records] == [("LOC4326813", 1000)]
    out = tmp_path / "rice.tsv"
    (tmp_path / "a_map.tsv").write_text("NC_089035\t1\nNC_089036\t2\n", encoding="utf-8")
    (tmp_path / "b_map.tsv").write_text("CM000126\t1\n", encoding="utf-8")
    summary = ortho.build(cds_a, cds_b, out, "Nipponbare", "93-11", accession_map_a=tmp_path / "a_map.tsv",
                          accession_map_b=tmp_path / "b_map.tsv")
    assert summary["records"] == {"parent_a": 4, "parent_b": 1}
    assert summary["genes_after_isoform_collapse"] == {"parent_a": 1, "parent_b": 1}
    assert summary["genes_dropped_shorter_than_min_cds_bp"]["parent_b"] == 0
    assert summary["records_without_chromosome"] == {"parent_a": 0, "parent_b": 0}
    assert (tmp_path / "rice_parent_a.cds.fa").exists() and (tmp_path / "rice_parent_b.cds.fa").exists()
    assert summary["collapsed_cds"]["parent_a"] == "rice_parent_a.cds.fa"
    collapsed = {line[1:].strip() for line in open(tmp_path / "rice_parent_a.cds.fa") if line.startswith(">")}
    assert collapsed == {"LOC4326813"}                                     # plain gene ids for Track A's default regex
    assert summary["output_sha256"] == ortho.sha256(out)


def test_short_cds_are_dropped_to_match_track_a(tmp_path):
    cds_a, cds_b = tmp_path / "a.fna", tmp_path / "b.fna"
    seq = "ACGT" * 100
    cds_a.write_text(f">g1|1|10|409|+|400\n{seq}\n", encoding="utf-8")
    cds_b.write_text(f">b1|1|10|409|+|400\n{seq}\n>b2|2|10|49|+|40\n{'ACGT' * 10}\n", encoding="utf-8")
    summary = ortho.build(cds_a, cds_b, tmp_path / "o.tsv", "A", "B")
    assert summary["genes_dropped_shorter_than_min_cds_bp"]["parent_b"] == 1 and summary["parent_b_only_genes"] == 0
    assert all(int(row["CDS_length_bp"]) >= 90 for row in pd.read_csv(tmp_path / "o.tsv", sep="\t").to_dict("records"))


# --------------------------------------------------------------------- T28b: whole-record best hit and CDS lengths

def hit(a, b, ident, acov, bcov, alen):
    """One PAF record as the parser hands it over; matching bases follow from identity and length."""
    return (a, b, ident, acov, bcov, round(ident * alen), alen)


def test_best_hit_is_one_whole_paf_record_in_either_order():
    weak = hit("A", "B", 0.80, 0.56, 0.56, 100)       # matches = 80
    strong = hit("A", "B", 0.99, 0.99, 0.99, 300)     # matches = 297
    forward = [weak, hit("B", "A", 0.99, 0.99, 0.99, 300), strong]
    reverse = [strong, hit("B", "A", 0.99, 0.99, 0.99, 300), weak]
    best_forward, best_reverse = ortho.reciprocal_best(forward), ortho.reciprocal_best(reverse)
    assert best_forward["A"] == best_reverse["A"] == ("B", 0.99, 0.99, 0.99, round(0.99 * 300), 300)
    winner = best_forward["A"]
    assert winner[1:4] == (strong[2], strong[3], strong[4])            # identity and coverages of one record
    assert winner[1:] != (strong[2], weak[3], weak[4], weak[5], weak[6])   # never a mixture of the two
    # the example of the audit: a longer alignment wins even when its identity is the same
    short, long_ = hit("A", "B", 0.90, 0.30, 0.30, 150), hit("A", "B", 0.90, 0.95, 0.95, 900)
    for order in ([short, long_], [long_, short]):
        assert ortho.reciprocal_best([*order, hit("B", "A", 0.90, 0.95, 0.95, 900)])["A"][5] == 900


def test_table_carries_both_parent_cds_lengths(tmp_path):
    cds_a, cds_b = tmp_path / "a.fna", tmp_path / "b.fna"
    seq = "ACGT" * 100
    cds_a.write_text(f">g1|1|10|409|+|400\n{seq}\n>g2|1|900|1299|+|400\n{seq}\n", encoding="utf-8")
    cds_b.write_text(f">b1|1|10|409|+|400\n{seq}\n>b2|2|10|649|+|640\n{'ACGT' * 160}\n", encoding="utf-8")
    out = tmp_path / "o.tsv"
    summary = ortho.build(cds_a, cds_b, out, "A", "B")
    rows = {r["m82_id"]: r for r in pd.read_csv(out, sep="\t").to_dict("records")}
    assert "cds_length_a_bp" in rows["g1"] and "cds_length_b_bp" in rows["g1"]
    assert rows["g1"]["cds_length_a_bp"] == rows["g1"]["CDS_length_bp"] == 400 and rows["g1"]["cds_length_b_bp"] == 400
    assert rows["g1"]["is_pav"] == 0 and rows["g2"]["is_pav"] == 1
    assert pd.isna(rows["g2"]["cds_length_b_bp"]) and rows["g2"]["cds_length_a_bp"] == 400
    assert summary["cds_length_asymmetry"]["pairs_abs_log2_len_b_over_len_a_ge_0.5"] == 0
    assert summary["collapsed_cds"]["isoform_collapse_needed"] is False
    for name in ("o_parent_a.cds.fa", "o_parent_b.cds.fa"):              # filtered CDS also without isoforms
        assert (tmp_path / name).exists()
    assert {l[1:].strip() for l in open(tmp_path / "o_parent_b.cds.fa") if l.startswith(">")} == {"b1", "b2"}


def test_cross_parent_cds_length_asymmetry_is_counted(tmp_path):
    cds_a, cds_b = tmp_path / "a.fna", tmp_path / "b.fna"
    cds_a.write_text(">g1|1|10|409|+|400\n" + "ACGT" * 100 + "\n", encoding="utf-8")
    cds_b.write_text(">b1|1|10|849|+|580\n" + "ACGT" * 100 + "ACGT" * 45 + "\n", encoding="utf-8")   # 580 / 400
    summary = ortho.build(cds_a, cds_b, tmp_path / "o.tsv", "A", "B")
    assert summary["cds_length_asymmetry"]["pairs_abs_log2_len_b_over_len_a_ge_0.5"] == 1
    assert summary["pairs_1to1"] == 1
