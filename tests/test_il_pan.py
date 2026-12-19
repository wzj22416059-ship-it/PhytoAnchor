"""Tests for the M82 x LA0716 dual-parent pan-transcriptome pipeline (T16).

A synthetic M82 + LA0716 pair with two chromosomes carries 1:1 orthologs and genes that
only one parent has.  Salmon is simulated at the quant.sf level, so neither salmon nor
reads are needed, except in one end-to-end test that drives the shell runner with a
stand-in salmon.  The simulated introgression line carries a homozygous LA0716 block on
chr04 and a heterozygous block on chr01; the pipeline has to recover exactly those and
nothing else, and a pure M82 sample must give no introgression at all.
"""

from __future__ import annotations

import csv
import itertools
import json
import math
import os
import random
import shutil
import statistics
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

from scripts.sandbox.il_pan import build_dual_parent_pantranscriptome as builder
from scripts.sandbox.il_pan import parse_il_pan_quant as quant
from scripts.sandbox.viz import t16_aws260_audit as audit

IL_PAN_DIR = Path(builder.__file__).resolve().parent
CHROMOSOMES = ("chr01", "chr04")
N_PAIRS = 18                        # 1:1 ortholog pairs per chromosome
N_PAV = 2                           # parent-specific genes per chromosome and parent
GENE_LEN, STEP = 300, 1000
PAV_READS = 50.0
IDENTICAL_ALLELE = ("chr04", 17)    # this pair has the same CDS in both parents
IL_BB_BLOCK = ("chr04", 5, 10)      # homozygous LA0716 in the simulated IL, inclusive
IL_AB_BLOCK = ("chr01", 5, 9)       # heterozygous in the simulated IL, inclusive
IL_NOISY_GENE = ("chr04", 7)        # inside the BB block, but hard-called AB
IL_LOW_READ_GENE = ("chr04", 9)     # inside the BB block, but with too few reads
IL_SHORT_ISLAND = ("chr01", 15, 17)  # three LA0716-homozygous genes: shorter than --min-genes

STUB_SALMON = r"""#!/usr/bin/env bash
# Stand-in for salmon used by the end-to-end test.  It records its arguments in the
# file named by STUB_LOG and answers 'index' and 'quant' with a fixed quant.sf that
# lists every transcript of the fasta given to 'index'.
printf '%s\n' "$@" >> "$STUB_LOG"
echo '--' >> "$STUB_LOG"
case "$1" in
  index)
    while [ $# -gt 0 ]; do
      case "$1" in -t) fasta="$2" ;; -i) index_dir="$2" ;; esac
      shift
    done
    mkdir -p "$index_dir"
    cp "$fasta" "$index_dir/source.fa"
    echo '{}' > "$index_dir/info.json"
    ;;
  quant)
    while [ $# -gt 0 ]; do
      case "$1" in -i) index_dir="$2" ;; -o) out="$2" ;; esac
      shift
    done
    mkdir -p "$out/aux_info"
    { printf 'Name\tLength\tEffectiveLength\tTPM\tNumReads\n'
      sed -n 's/^>\([^ ]*\).*/\1\t300\t245.000000\t1.000000\t100.000000/p' "$index_dir/source.fa"
    } > "$out/quant.sf"
    echo '{"library_types": ["ISR"]}' > "$out/aux_info/meta_info.json"
    echo '{"expected_format": "ISR", "compatible_fragment_ratio": 0.99, "strand_mapping_bias": 0.02,
          "ISR": 100, "IU": 1}' > "$out/aux_info/lib_format_counts.json"
    ;;
  *) echo "stub salmon: unsupported command '$1'" >&2; exit 9 ;;
esac
"""


def _quiet(*_args):
    pass


def _dna(seed: str, length: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _la_allele(m82_seq: str) -> str:
    """The LA0716 allele: the M82 CDS with about one substitution per 50 bp."""
    rng = random.Random(m82_seq)
    return "".join(rng.choice("ACGT".replace(base, "")) if rng.random() < 0.02 else base
                   for base in m82_seq)


def _gene_position(index: int) -> tuple:
    start = STEP * (index + 1)
    return start, start + GENE_LEN - 1


def _orthogroup(chrom: str, index: int) -> str:
    return "OG%05d" % (CHROMOSOMES.index(chrom) * N_PAIRS + index + 1)


def _write_fasta(path: Path, records: list) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        for gene_id, seq in records:
            handle.write(f">{gene_id} hypothetical protein\n")      # an id followed by a description
            handle.write(seq + "\n")


def _write_table(path: Path, rows: list) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _read_tsv(path: Path) -> list:
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def make_inputs(root: Path, shuffle_ortho: bool = False) -> dict:
    """Write the two CDS fastas, the ortholog table and the Solyc bridge."""
    m82_records, la_records, ortho_rows, sly_rows = [], [], [], []
    for chrom in CHROMOSOMES:
        for index in range(N_PAIRS):
            m82_id, la_id = f"M82_{chrom}_{index:02d}", f"LA_{chrom}_{index:02d}"
            m82_seq = _dna(m82_id, GENE_LEN)
            la_seq = m82_seq if (chrom, index) == IDENTICAL_ALLELE else _la_allele(m82_seq)
            start, end = _gene_position(index)
            m82_records.append((m82_id, m82_seq))
            la_records.append((la_id, la_seq))
            ortho_rows.append({"m82_id": m82_id, "la_id": la_id, "chr": chrom, "start": str(start),
                               "end": str(end), "tier": "HIGH" if index % 3 else "MEDIUM"})
            if index % 2 == 0:
                sly_rows.append({"m82_id": m82_id, "sly_id": f"Solyc{chrom[-2:]}g{index:06d}"})
        for pav in range(N_PAV):
            m82_records.append((f"M82PAV_{chrom}_{pav}", _dna(f"m82pav{chrom}{pav}", GENE_LEN)))
            la_records.append((f"LAPAV_{chrom}_{pav}", _dna(f"lapav{chrom}{pav}", GENE_LEN)))
    _write_fasta(root / "m82.fa", m82_records)
    _write_fasta(root / "la.fa", la_records)
    if shuffle_ortho:
        random.Random(7).shuffle(ortho_rows)
    _write_table(root / "ortho.tsv", ortho_rows)
    _write_table(root / "sly_map.tsv", sly_rows)
    return {"m82_records": m82_records, "la_records": la_records, "ortho_rows": ortho_rows}


def build_inputs(root: Path, **options) -> dict:
    paths = dict(m82_cds=root / "m82.fa", la_cds=root / "la.fa", ortho=root / "ortho.tsv",
                 out_dir=root / "pan", sly_map=root / "sly_map.tsv")
    paths.update(options)
    return builder.build(log=_quiet, **paths)


def allele_reads(sample: str, chrom: str, index: int) -> tuple:
    """(M82 reads, LA0716 reads) of one ortholog in one simulated sample."""
    if sample == "LA0716":
        return 0.0, 100.0
    if sample == "IL":
        if (chrom, index) == IL_NOISY_GENE:
            return 40.0, 60.0
        if (chrom, index) == IL_LOW_READ_GENE:
            return 3.0, 3.0
        if chrom == IL_AB_BLOCK[0] and IL_AB_BLOCK[1] <= index <= IL_AB_BLOCK[2]:
            return 60.0 + index, 60.0 - index                 # la_frac from 0.43 to 0.46
        if any(chrom == chrom_ and first <= index <= last
               for chrom_, first, last in (IL_BB_BLOCK, IL_SHORT_ISLAND)):
            return 0.0, 100.0
        return 100.0, 8.0
    # pure M82 with M82-side noise up to a la_frac of 0.13
    return 100.0, float((index * 7) % 16)


def transcript_reads(map_rows: list, sample: str) -> dict:
    """Reads of every transcript of the pan-transcriptome in one simulated sample.

    The sample name starts with the kind of plant: M82, IL or LA0716.
    """
    kind = sample.split("_rep")[0]
    reads = {}
    for row in map_rows:
        if row["is_pav"]:
            value = PAV_READS
        else:
            index = int(row["m82_start"]) // STEP - 1
            value = dict(zip(("M82", "LA0716"), allele_reads(kind, row["m82_chr"], index)))[row["parent"]]
        reads[row["transcript_id"]] = value
    return reads


def write_quant(path: Path, map_rows: list, sample: str) -> None:
    """A salmon quant.sf in which every transcript's TPM is its share of 1e6."""
    reads = transcript_reads(map_rows, sample)
    total = sum(reads.values())
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("Name\tLength\tEffectiveLength\tTPM\tNumReads\n")
        for name, value in reads.items():
            handle.write(f"{name}\t300\t245.123000\t{value / total * 1e6:.6f}\t{value:.6f}\n")


@pytest.fixture
def built(tmp_path):
    """The synthetic inputs, the built pan-transcriptome and its map rows."""
    inputs = make_inputs(tmp_path)
    inputs["pan"] = tmp_path / "pan"
    build_inputs(tmp_path)
    inputs["map_rows"] = quant.read_map(tmp_path / "pan" / builder.MAP_NAME)
    return inputs


def quantify(built: dict, tmp_path: Path, samples: list) -> dict:
    """Simulate salmon output for each sample name, run the parser, return its summary."""
    quant_dir, result = tmp_path / "simulated_quant", tmp_path / "result"
    quant_dir.mkdir(exist_ok=True)
    sheet = tmp_path / "samplesheet.csv"
    with open(sheet, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["sample_id", "quant_sf_path", "group", "replicate"])
        for number, sample in enumerate(samples, 1):
            path = quant_dir / f"{sample}.sf"                 # a name no glob-based pipeline would expect
            write_quant(path, built["map_rows"], sample)
            writer.writerow([sample, str(path), sample.split("_")[0], number])
    summary = quant.run(sheet, built["pan"] / builder.MAP_NAME, result, log=_quiet)
    summary["_result"] = result
    return summary


# ---------------------------------------------------------------------------
# building the pan-transcriptome
# ---------------------------------------------------------------------------
def test_build_emits_tagged_headers_and_exact_counts(built):
    lines = (built["pan"] / builder.FASTA_NAME).read_text(encoding="utf-8").splitlines()
    headers = [line[1:] for line in lines if line.startswith(">")]
    pairs, parent_specific = len(CHROMOSOMES) * N_PAIRS, len(CHROMOSOMES) * N_PAV
    assert len(headers) == len(set(headers)) == 2 * pairs + 2 * parent_specific
    assert headers[:2] == ["OG00001|M82|M82_chr01_00", "OG00001|LA0716|LA_chr01_00"]
    assert headers[2 * N_PAIRS:2 * N_PAIRS + 2] == ["OG00019|M82|M82_chr04_00", "OG00019|LA0716|LA_chr04_00"]
    assert [h for h in headers if h.startswith("PAV_M82_")] == [
        f"PAV_M82_{number:04d}|M82|M82PAV_{chrom}_{pav}"
        for number, (chrom, pav) in enumerate([(c, p) for c in CHROMOSOMES for p in range(N_PAV)], 1)]
    assert headers[-1] == f"PAV_LA_{parent_specific:04d}|LA0716|LAPAV_{CHROMOSOMES[-1]}_{N_PAV - 1}"

    summary = json.loads((built["pan"] / builder.SUMMARY_NAME).read_text(encoding="utf-8"))
    assert summary["orthogroup_pairs"] == pairs and summary["pairs_by_tier"] == {"HIGH": 24, "MEDIUM": 12}
    assert summary["m82_pav"] == summary["la0716_pav"] == parent_specific
    assert summary["transcripts_in_index"] == len(headers) and summary["genes_in_index"] == pairs + 2 * parent_specific
    assert summary["m82_genes"] == summary["la0716_genes"] == pairs + parent_specific
    assert summary["m82_genes_with_sly_id"] == pairs // 2
    assert summary["pairs_unresolvable_for_allelic_ratio"] == 1 and summary["cds_below_min_length"] == 0

    first, second = built["map_rows"][:2]
    assert (first["orthogroup_id"], first["parent"], first["gene_id"], first["sly_id"]) == (
        "OG00001", "M82", "M82_chr01_00", "Solyc01g000000")
    assert (first["m82_chr"], first["m82_start"], first["m82_end"], first["is_pav"], first["allele_resolvable"]) == (
        "chr01", "1000", "1299", 0, 1)
    assert (second["parent"], second["gene_id"], second["sly_id"], second["m82_start"]) == (
        "LA0716", "LA_chr01_00", "", "1000")
    pav = next(row for row in _read_tsv(built["pan"] / builder.MAP_NAME) if row["is_pav"] == "1")
    assert (pav["orthogroup_id"], pav["transcript_id"], pav["parent"], pav["allele_resolvable"]) == (
        "PAV_M82_0001", "PAV_M82_0001|M82|M82PAV_chr01_0", "M82", "")


def test_build_gives_the_same_ids_whatever_the_order_of_the_ortholog_table(tmp_path):
    plain, shuffled = tmp_path / "plain", tmp_path / "shuffled"
    plain.mkdir()
    shuffled.mkdir()
    make_inputs(plain)
    make_inputs(shuffled, shuffle_ortho=True)
    build_inputs(plain)
    build_inputs(shuffled)
    assert (plain / "pan" / builder.MAP_NAME).read_bytes() == (shuffled / "pan" / builder.MAP_NAME).read_bytes()
    assert (plain / "pan" / builder.FASTA_NAME).read_bytes() == (shuffled / "pan" / builder.FASTA_NAME).read_bytes()


def test_build_rejects_duplicate_gene_ids(tmp_path):
    make_inputs(tmp_path)
    with open(tmp_path / "m82.fa", "a", encoding="utf-8") as handle:
        handle.write(">M82_chr01_00 a second copy\n" + "ACG" * 60 + "\n")
    with pytest.raises(builder.BuildError, match="duplicate gene id"):
        build_inputs(tmp_path)


def test_build_rejects_short_cds_unless_told_to_drop_them(tmp_path):
    make_inputs(tmp_path)
    with open(tmp_path / "la.fa", "a", encoding="utf-8") as handle:
        handle.write(">LA_tiny\nACGTACGTAC\n")
    with pytest.raises(builder.BuildError, match="shorter than 90 bp"):
        build_inputs(tmp_path)
    summary = build_inputs(tmp_path, drop_short=True)
    assert summary["cds_below_min_length"] == 1 and summary["la0716_pav"] == len(CHROMOSOMES) * N_PAV


def test_build_rejects_broken_orthology(tmp_path):
    make_inputs(tmp_path)
    pairs, parent_specific = len(CHROMOSOMES) * N_PAIRS, len(CHROMOSOMES) * N_PAV
    twice = [dict(row) for row in make_inputs(tmp_path)["ortho_rows"]]
    twice[1]["la_id"] = twice[0]["la_id"]                        # one LA0716 gene in two pairs
    _write_table(tmp_path / "ortho_twice.tsv", twice)
    with pytest.raises(builder.BuildError, match="1:1"):
        build_inputs(tmp_path, ortho=tmp_path / "ortho_twice.tsv")

    absent_m82 = [dict(row) for row in twice]
    absent_m82[1]["la_id"], absent_m82[2]["m82_id"] = "LA_chr01_01", "ghost"
    _write_table(tmp_path / "ortho_absent_m82.tsv", absent_m82)
    with pytest.raises(builder.BuildError, match="ghost is not in its fasta"):
        build_inputs(tmp_path, ortho=tmp_path / "ortho_absent_m82.tsv")
    summary = build_inputs(tmp_path, ortho=tmp_path / "ortho_absent_m82.tsv", skip_missing=True)
    assert summary["orthogroup_pairs"] == pairs - 1 and summary["pairs_reduced_to_pav"] == 1
    assert summary["la0716_pav"] == parent_specific + 1 and summary["pav_m82_with_coordinates"] == 0

    absent_la = [dict(row) for row in twice]
    absent_la[1]["la_id"], absent_la[3]["la_id"] = "LA_chr01_01", "ghost"
    _write_table(tmp_path / "ortho_absent_la.tsv", absent_la)
    summary = build_inputs(tmp_path, ortho=tmp_path / "ortho_absent_la.tsv", skip_missing=True)
    assert summary["m82_pav"] == parent_specific + 1 and summary["pav_m82_with_coordinates"] == 1


def test_gene_ids_may_not_collide_with_the_header_fields(tmp_path):
    make_inputs(tmp_path)
    with open(tmp_path / "m82.fa", "a", encoding="utf-8") as handle:
        handle.write(">M82_chr99_00|extra|fields\n" + "ACG" * 60 + "\n")
    with pytest.raises(builder.BuildError, match="id-regex"):
        build_inputs(tmp_path)


# ---------------------------------------------------------------------------
# unified expression
# ---------------------------------------------------------------------------
def test_unified_tpm_counts_every_gene_once(built, tmp_path):
    samples = ["M82_rep1", "IL_rep1", "LA0716_rep1"]
    summary = quantify(built, tmp_path, samples)
    matrix = _read_tsv(summary["_result"] / quant.MATRIX_NAME)
    pairs, parent_specific = len(CHROMOSOMES) * N_PAIRS, len(CHROMOSOMES) * N_PAV

    ids = [row["orthogroup_id"] for row in matrix]
    assert list(matrix[0]) == ["orthogroup_id", "sly_id"] + samples
    assert len(ids) == len(set(ids)) == pairs + 2 * parent_specific
    for row in built["map_rows"]:
        if row["is_pav"]:                                         # exact PAV retention, once each
            assert ids.count(row["orthogroup_id"]) == 1
    assert [row["sly_id"] for row in matrix if row["orthogroup_id"] == "OG00001"] == ["Solyc01g000000"]

    for sample in samples:                                        # an orthogroup is the sum of its two alleles
        reads = transcript_reads(built["map_rows"], sample)
        total = sum(reads.values())
        expected = {}
        for row in built["map_rows"]:
            expected[row["orthogroup_id"]] = expected.get(row["orthogroup_id"], 0.0) + reads[row["transcript_id"]]
        for row in matrix:
            assert abs(float(row[sample]) - expected[row["orthogroup_id"]] / total * 1e6) < 5e-6
        # counted once: the column still sums to what salmon normalised it to
        assert abs(sum(float(row[sample]) for row in matrix) - 1e6) < 0.05
    assert summary["max_abs_column_sum_deviation_from_1e6"] < 0.05
    assert summary["n_ortholog_pairs"] == pairs and summary["n_pav_m82"] == summary["n_pav_la0716"] == parent_specific


def test_sly_indexed_matrix_has_the_shape_the_coexpression_loader_reads(built, tmp_path):
    pd = pytest.importorskip("pandas")
    samples = ["M82_rep1", "IL_rep1"]
    summary = quantify(built, tmp_path, samples)
    matrix = {row["orthogroup_id"]: row for row in _read_tsv(summary["_result"] / quant.MATRIX_NAME)}
    path = summary["_result"] / quant.MATRIX_SLY_NAME

    # the call PhytoAnchor's co-expression engine makes on a TPM matrix
    frame = pd.read_csv(path, sep="\t", index_col=0)
    assert list(frame.columns) == samples and frame.index.name == "gene_id"
    assert len(frame) == len(CHROMOSOMES) * N_PAIRS // 2
    for sly_id, values in frame.iterrows():
        source = next(row for row in matrix.values() if row["sly_id"] == sly_id)
        for sample in samples:
            assert float(values[sample]) == float(source[sample])
    assert summary["sly_bridge"]["sly_indexed_matrix_written"]


def test_allelic_ratio_table(built, tmp_path):
    summary = quantify(built, tmp_path, ["IL_rep1"])
    ratios = [row for row in _read_tsv(summary["_result"] / quant.RATIO_NAME) if row["sample_id"] == "IL_rep1"]
    assert all(float(row["total_reads"]) >= 10 for row in ratios)
    assert not any(row["orthogroup_id"] == _orthogroup(*IL_LOW_READ_GENE) for row in ratios)

    row = next(row for row in ratios if row["orthogroup_id"] == _orthogroup(IL_BB_BLOCK[0], IL_BB_BLOCK[1]))
    assert (float(row["m82_reads"]), float(row["la_reads"]), float(row["la_frac"])) == (0.0, 100.0, 1.0)
    assert (row["m82_gene_id"], row["la_gene_id"], row["m82_chr"]) == ("M82_chr04_05", "LA_chr04_05", "chr04")
    assert (row["m82_start"], row["m82_end"]) == (str(_gene_position(5)[0]), str(_gene_position(5)[1]))

    same = next(row for row in ratios if row["orthogroup_id"] == _orthogroup(*IDENTICAL_ALLELE))
    assert same["segment_callable"] == "0"                    # salmon cannot separate identical alleles
    assert summary["samples"]["IL_rep1"]["n_ratio_genes"] == len(ratios)


# ---------------------------------------------------------------------------
# AA/AB/BB segments
# ---------------------------------------------------------------------------
def test_breakpoints_recover_the_simulated_introgression(built, tmp_path):
    summary = quantify(built, tmp_path, ["IL_rep1"])
    result = summary["_result"]
    segments = [row for row in _read_tsv(result / quant.SEGMENTS_NAME) if row["sample_id"] == "IL_rep1"]
    by_key = {(row["m82_chr"], row["state"]): row for row in segments}

    bb, ab = by_key[("chr04", "BB")], by_key[("chr01", "AB")]
    assert (int(bb["m82_start"]), int(bb["m82_end"])) == (_gene_position(IL_BB_BLOCK[1])[0],
                                                          _gene_position(IL_BB_BLOCK[2])[1])
    assert (int(ab["m82_start"]), int(ab["m82_end"])) == (_gene_position(IL_AB_BLOCK[1])[0],
                                                          _gene_position(IL_AB_BLOCK[2])[1])
    assert bb["left_flank_end"] == str(_gene_position(IL_BB_BLOCK[1] - 1)[1])
    assert bb["right_flank_start"] == str(_gene_position(IL_BB_BLOCK[2] + 1)[0])
    assert [row["state"] for row in segments if row["m82_chr"] == "chr04"] == ["AA", "BB", "AA"]
    assert [row["state"] for row in segments if row["m82_chr"] == "chr01"] == ["AA", "AB", "AA"]
    # the noisy gene was overruled and the gene without reads did not split the block
    assert (bb["n_genes"], bb["hard_calls_overruled"]) == ("5", "1")
    # nothing besides the two designed blocks is called introgressed
    assert {(row["m82_chr"], row["state"]) for row in segments if row["state"] != "AA"} == {
        ("chr04", "BB"), ("chr01", "AB")}
    assert summary["samples"]["IL_rep1"]["segments_by_state"] == {"AA": 4, "AB": 1, "BB": 1}
    assert [seg["state"] for seg in summary["samples"]["IL_rep1"]["introgressed_segments"]] == ["AB", "BB"]

    bed = [line.split("\t") for line in (result / quant.BED_NAME).read_text(encoding="utf-8").splitlines()]
    assert len(bed) == len(segments) and all(len(line) == 9 for line in bed)
    line = next(line for line in bed if line[3] == "IL_rep1|BB")
    assert line[:5] == ["chr04", str(int(bb["m82_start"]) - 1), bb["m82_end"], "IL_rep1|BB", "5"]
    assert line[8] == "86,180,233"


def test_pure_m82_control_has_no_false_introgression(built, tmp_path):
    summary = quantify(built, tmp_path, ["M82_rep1", "M82_rep2", "LA0716_rep1"])
    for sample in ("M82_rep1", "M82_rep2"):
        report = summary["samples"][sample]
        assert report["segments_by_state"] == {"AA": 2, "AB": 0, "BB": 0}      # one AA segment per chromosome
        assert report["introgressed_segments"] == []
        assert report["frac_callable_genes_BB"] == report["frac_callable_genes_AB"] == 0.0
    assert summary["samples"]["LA0716_rep1"]["segments_by_state"] == {"AA": 0, "AB": 0, "BB": 2}


def test_a_short_run_is_absorbed_and_a_single_odd_gene_is_smoothed(built, tmp_path):
    summary = quantify(built, tmp_path, ["IL_rep1"])
    chr01 = [row for row in _read_tsv(summary["_result"] / quant.SEGMENTS_NAME)
             if row["sample_id"] == "IL_rep1" and row["m82_chr"] == "chr01"]
    # three LA0716-homozygous genes at the chromosome end are below --min-genes
    assert [row["state"] for row in chr01] == ["AA", "AB", "AA"]
    assert int(chr01[-1]["m82_end"]) == _gene_position(IL_SHORT_ISLAND[2])[1]


def test_state_thresholds_and_caller_edge_cases():
    assert quant.hard_state(0.15, 0.15, 0.85) == "AA" and quant.hard_state(0.85, 0.15, 0.85) == "BB"
    assert quant.hard_state(0.150001, 0.15, 0.85) == "AB" == quant.hard_state(0.849999, 0.15, 0.85)
    assert quant.viterbi(["AA", "AA", "BB", "AA", "AA"]) == ["AA"] * 5
    assert quant.merge_short_runs(["AA"] * 6 + ["BB"] * 4 + ["AA"] * 6, 5) == ["AA"] * 16
    assert quant.merge_short_runs(["BB"] * 4, 5) is None               # too few genes to call anything
    genes = [{"la_frac": 1.0, "m82_chr": "chr01", "m82_start": str(index + 1), "m82_end": str(index + 10),
              "orthogroup_id": f"G{index}"} for index in range(4)]
    assert quant.call_segments(genes) == []
    assert quant.call_segments(genes, min_genes=4)[0]["n_genes"] == 4
    with pytest.raises(quant.QuantError):
        quant.call_segments(genes, min_genes=4, aa_max=0.9)
    with pytest.raises(quant.QuantError):
        quant.call_segments(genes, min_genes=4, switch_rate=0.0)


# ---------------------------------------------------------------------------
# explicit samplesheet and strandedness
# ---------------------------------------------------------------------------
def test_the_samplesheet_is_explicit_and_must_match_the_index(built, tmp_path):
    map_path = tmp_path / "pan" / builder.MAP_NAME
    good = tmp_path / "good.sf"
    write_quant(good, built["map_rows"], "M82")
    sheet, result = tmp_path / "sheet.csv", tmp_path / "result"

    def fails(text: str, match: str) -> None:
        sheet.write_text(text, encoding="utf-8")
        with pytest.raises(quant.QuantError, match=match):
            quant.run(sheet, map_path, result, log=_quiet)

    fails("sample_id,group,replicate\nA,M82,1\n", "quant_sf_path")
    fails("sample_id,quant_sf_path,group,replicate\nA,,M82,1\n", "no quant_sf_path")
    fails(f"sample_id,quant_sf_path,group,replicate\nA,{good},M82,1\nA,{good},M82,2\n", "appears twice")
    fails("sample_id,quant_sf_path,group,replicate\nA,nowhere.sf,M82,1\n", "cannot read")

    foreign = tmp_path / "foreign.sf"
    foreign.write_text("Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
                       + (good.read_text(encoding="utf-8").splitlines()[1] + "\n")
                       + "NOT_IN_THE_INDEX\t300\t245\t5.0\t3.0\n", encoding="utf-8")
    fails(f"sample_id,quant_sf_path,group,replicate\nA,{foreign},M82,1\n", "does not match the index map")
    assert not result.exists()


def test_strandedness_check(tmp_path):
    def salmon_output(expected: str, bias: float, library_types=None, ratio: float = 1.0) -> dict:
        aux = tmp_path / f"{expected}_{bias}_{library_types}" / "aux_info"
        aux.mkdir(parents=True)
        (aux / "lib_format_counts.json").write_text(json.dumps({
            "expected_format": expected, "compatible_fragment_ratio": ratio, "strand_mapping_bias": bias,
            expected: 1000, "IU": 20}), encoding="utf-8")
        (aux / "meta_info.json").write_text(json.dumps({"library_types": library_types or [expected]}),
                                            encoding="utf-8")
        return quant.check_strandedness(aux.parent)

    assert salmon_output("ISR", 0.02)["verdict"] == "stranded_consistent"
    assert salmon_output("ISF", 0.99)["verdict"] == "stranded_consistent"
    assert salmon_output("IU", 0.49)["verdict"] == "unstranded_consistent"
    assert salmon_output("U", 0.5)["stranded_library"] is False
    weak = salmon_output("SR", 0.15)
    assert weak["verdict"] == "weakly_stranded" and weak["messages"] == []
    wrong = salmon_output("IU", 0.97)
    assert wrong["verdict"] == "inconsistent_strand_bias" and wrong["messages"]
    # what -l A settled on (meta_info.json) is authoritative over the counts file
    assert salmon_output("IU", 0.03, library_types=["ISR"])["expected_format"] == "ISR"
    assert salmon_output("IU", 0.5, ratio=0.3)["messages"]
    with pytest.raises(quant.QuantError, match="lib_format_counts.json"):
        quant.check_strandedness(tmp_path / "not_a_salmon_directory")


# ---------------------------------------------------------------------------
# the shell runner
# ---------------------------------------------------------------------------
def _find_bash() -> tuple[str | None, str]:
    """Prefer Git Bash on Windows; do not feed C:/ paths to the WSL launcher."""
    if os.name != "nt":
        found = shutil.which("bash")
        return found, "bash is not installed"
    candidates = []
    local = os.environ.get("LOCALAPPDATA")
    for base in (os.environ.get("ProgramFiles"), os.environ.get("ProgramFiles(x86)"),
                 os.environ.get("ProgramW6432")):
        if base:
            candidates.extend([Path(base) / "Git" / "bin" / "bash.exe",
                               Path(base) / "Git" / "usr" / "bin" / "bash.exe"])
    if local:
        candidates.extend([Path(local) / "Programs" / "Git" / "bin" / "bash.exe",
                           Path(local) / "Programs" / "Git" / "usr" / "bin" / "bash.exe"])
    for candidate in candidates:
        if candidate.is_file():
            return str(candidate), ""
    found = shutil.which("bash")
    if found:
        normalized = str(Path(found)).replace("/", "\\").lower()
        if not normalized.endswith("windows\\system32\\bash.exe"):
            return found, ""
        return None, ("only the WSL system32 bash launcher was found; it rejects "
                      "the C:/ paths used by these tests. Install Git Bash or put "
                      "Git\\bin on PATH.")
    return None, "bash is not installed (on Windows this suite needs Git Bash)"


BASH, _BASH_SKIP_REASON = _find_bash()
requires_bash = pytest.mark.skipif(BASH is None, reason=_BASH_SKIP_REASON)


def _portable(path: Path) -> str:
    """A path that bash and a native Windows Python both understand."""
    return str(path).replace("\\", "/")


@requires_bash
def test_runner_passes_the_syntax_check_and_uses_lf():
    script = IL_PAN_DIR / "run_il_pan_salmon.sh"
    assert b"\r" not in script.read_bytes()
    subprocess.run([BASH, "-n", _portable(script)], check=True)


@requires_bash
def test_runner_quantifies_an_explicit_samplesheet_end_to_end(built, tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    stub = bin_dir / "salmon"
    stub.write_text(STUB_SALMON, encoding="utf-8", newline="\n")
    stub.chmod(0o755)
    paired = ("S26F2148_rep1_1_URNA.R1.fq.gz", "S26F2148_rep1_2_URNA.R2.fq.gz")
    single = "IL4-1, leaf a.fq.gz"
    for name in paired + (single,):
        (tmp_path / name).write_text("", encoding="utf-8")
    sheet = tmp_path / "samplesheet.csv"
    sheet.write_text(
        "sample_id,r1,r2,group,replicate\n"
        f"S26F2148_rep1,{_portable(tmp_path / paired[0])},{_portable(tmp_path / paired[1])},M82,1\n"
        f'IL4-1_leaf_a,"{_portable(tmp_path / single)}",,IL,1\n', encoding="utf-8")
    log = tmp_path / "stub.log"
    log.write_text("", encoding="utf-8")
    env = dict(os.environ, PATH=str(bin_dir) + os.pathsep + os.environ.get("PATH", ""),
               STUB_LOG=_portable(log), IL_PAN_PYTHON=_portable(sys.executable),
               PYTHONDONTWRITEBYTECODE="1")
    out = tmp_path / "run"
    command = [BASH, _portable(IL_PAN_DIR / "run_il_pan_salmon.sh"), "--samplesheet", _portable(sheet),
               "--pantranscriptome", _portable(built["pan"] / builder.FASTA_NAME),
               "--map", _portable(built["pan"] / builder.MAP_NAME), "--out-dir", _portable(out),
               "--threads", "2", "--min-genes", "5"]

    def run_runner() -> None:
        done = subprocess.run(command, capture_output=True, text=True, env=env)
        assert done.returncode == 0, f"runner failed:\n{done.stdout}\n{done.stderr}"

    run_runner()
    # the stub writes one argument per line, which keeps names containing spaces intact
    calls = log.read_text(encoding="utf-8").split("\n--\n")
    index_call = calls[0].split("\n")
    quant_calls = [call.split("\n") for call in calls[1:] if call.startswith("quant")]

    assert index_call[0] == "index" and index_call[index_call.index("-k") + 1] == "31"
    assert len(quant_calls) == 2                                  # exactly the samples in the sheet
    for call in quant_calls:
        assert call[:2] == ["quant", "-i"] and call[call.index("-l") + 1] == "A"
        assert {"--validateMappings", "--gcBias", "--seqBias"} <= set(call)
    r1, r2, se = (quant_calls[0][quant_calls[0].index("-1") + 1], quant_calls[0][quant_calls[0].index("-2") + 1],
                  quant_calls[1][quant_calls[1].index("-r") + 1])
    assert (r1, r2) == tuple(_portable(tmp_path / name) for name in paired)
    assert "-1" not in quant_calls[1] and "-2" not in quant_calls[1] and se == _portable(tmp_path / single)

    checks = [json.loads(line) for line in (out / "strandedness_check.jsonl").read_text(encoding="utf-8").splitlines()]
    assert len(checks) == 2 and {check["verdict"] for check in checks} == {"stranded_consistent"}
    with open(out / "samplesheet.quant.csv", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert [(row["sample_id"], row["group"], row["replicate"]) for row in rows] == [
        ("S26F2148_rep1", "M82", "1"), ("IL4-1_leaf_a", "IL", "1")]
    matrix = _read_tsv(out / quant.MATRIX_NAME)
    assert list(matrix[0]) == ["orthogroup_id", "sly_id", "S26F2148_rep1", "IL4-1_leaf_a"]
    assert len(matrix) == len(CHROMOSOMES) * N_PAIRS + 2 * len(CHROMOSOMES) * N_PAV
    assert (out / quant.BED_NAME).is_file() and (out / quant.SUMMARY_NAME).is_file()

    # a second run resumes: the index is reused and finished samples are not quantified again
    run_runner()
    again = log.read_text(encoding="utf-8").split("\n--\n")
    assert sum(1 for call in again if call.startswith(("index", "quant"))) == 3


# ---------------------------------------------------------------------------
# the 260-sample audit and figure 6
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def aws260() -> dict:
    return audit.audit()


def test_rank_tests_agree_with_scipy():
    stats = pytest.importorskip("scipy.stats")
    rng = random.Random(3)
    for _ in range(30):
        first, second = rng.randint(3, 9), rng.randint(3, 12)
        pooled = rng.sample(range(100000), first + second)       # no ties: SciPy's exact method applies
        x, y = pooled[:first], pooled[first:]
        ours = audit.mann_whitney(x, y)
        theirs = stats.mannwhitneyu(x, y, alternative="two-sided", method="exact")
        assert ours["method"] == "exact" and ours["U"] == theirs.statistic
        assert abs(ours["p"] - theirs.pvalue) < 1e-12
        tied_x = [rng.randint(0, 9) for _ in range(15)]
        tied_y = [rng.randint(0, 9) for _ in range(18)]
        assert abs(audit.mann_whitney(tied_x, tied_y)["p"]
                   - stats.mannwhitneyu(tied_x, tied_y, alternative="two-sided",
                                        method="asymptotic").pvalue) < 1e-12
        groups = {"a": x + [x[0], x[0]], "b": y, "c": [rng.randint(0, 4) for _ in range(6)]}
        ours, theirs = audit.kruskal_wallis(groups), stats.kruskal(*groups.values())
        assert abs(ours["H"] - theirs.statistic) < 1e-9 and abs(ours["p"] - theirs.pvalue) < 1e-12
        degrees = rng.randint(1, 9)
        assert abs(audit.chi2_sf(12.3, degrees) - stats.chi2.sf(12.3, degrees)) < 1e-12


def test_exact_mann_whitney_handles_ties_and_counts_every_labeling():
    assert audit.self_check()["passed"]
    x, y = [1, 3, 3, 5], [2, 3, 4]                # the larger group first, with ties
    assert sum(audit._labeling_counts(x, y).values()) == math.comb(7, 4)
    pooled = x + y
    tail = Counter(sum(1 for i in chosen for j in range(7) if j not in chosen and pooled[i] > pooled[j])
                   for chosen in itertools.combinations(range(7), 4))
    observed = sum(1 for a in x for b in y if a > b)
    below = sum(count for u, count in tail.items() if u <= observed) / 35
    above = sum(count for u, count in tail.items() if u >= observed) / 35
    assert audit.mann_whitney(x, y)["p"] == pytest.approx(min(1.0, 2.0 * min(below, above)))


def test_aws260_audit_reconciles_the_pilot_tables(aws260):
    completion = aws260["completion"]
    assert (completion["manifest_gsms"], completion["queued_gsms"], completion["pass_gsms"],
            completion["missing_gsms"]) == (284, 272, 260, 12)
    assert completion["queued_equals_pass_plus_missing"] and completion["all_pass_rows_are_in_the_queued_set"]
    assert completion["unresolved_gsms_without_run_accession"] == {"GSE139405": 4, "GSE245528": 6, "GSE296870": 2}
    assert {gse: row["missing"] for gse, row in completion["missing_by_study"].items()} == {
        "GSE68500": 1, "GSE117733": 1, "GSE148887": 4, "GSE38028": 6}
    assert {row["gsm"] for row in completion["missing_samples"]} == {
        "GSM1673890", "GSM3307878", "GSM4485162", "GSM4485163", "GSM4485164", "GSM4485165",
        "GSM932558", "GSM932559", "GSM932560", "GSM932562", "GSM932563", "GSM932564"}

    protocol = aws260["protocol"]
    assert protocol["counts"] == {"polyA_likely": 185, "rRNA_depleted_likely": 75}
    assert protocol["labels_follow_the_rule"]                    # the label is computed from the two shares

    bias = aws260["reference_bias"]
    assert sum(group["n"] for group in bias["groups"].values()) == 260
    assert bias["groups"]["Heinz 1706"]["n"] == 4 and bias["groups"]["Heinz 1706"]["n_studies"] == 1
    assert bias["confounding"]["wild_species_samples"] == 0
    assert {contrast["gse"] for contrast in bias["within_study_contrasts"]} == {"GSE206365", "GSE255611"}

    projections = {(row["samples"], row["per_sample_seconds"]): row for row in aws260["scaling"]["projections"]}
    assert set(projections) == {(n, s) for n in (260, 1000, 3206) for s in ("mean", "median", "p95")}
    walls = [sample["wall"] for sample in audit.load_samples()["samples"]]
    assert len(walls) == 260
    assert projections[(1000, "mean")]["worker_hours"] == pytest.approx(1000 * statistics.fmean(walls) / 3600, abs=0.1)
    assert projections[(3206, "mean")]["instance_hours"] == pytest.approx(
        projections[(3206, "mean")]["worker_hours"] / aws260["scaling"]["configuration"]["parallel_workers"], abs=0.1)


def test_figure6_keeps_the_journal_width_and_the_font_floor(aws260, tmp_path, monkeypatch):
    pytest.importorskip("matplotlib")
    pytest.importorskip("PIL")
    from scripts.sandbox.viz import t16_make_fig6 as figure

    summary = tmp_path / "aws260_audit_summary.json"
    summary.write_text(json.dumps(aws260), encoding="utf-8")
    monkeypatch.setattr(figure, "AUDIT", summary)
    assert figure.main(["--out-dir", str(tmp_path)]) == 0
    check = json.loads((tmp_path / "width_check_fig6.json").read_text(encoding="utf-8"))
    assert check["all_files_are_journal_width"] and check["png_is_300_dpi"]
    assert check["meets_font_floor"] and check["smallest_font_pt_at_journal_width"] >= 6.5
    assert set(check["files"]) == {"png", "pdf", "svg"}
    assert all((tmp_path / check["files"][kind]["path"]).stat().st_size > 1000 for kind in check["files"])


# ---------------------------------------------------------------------------
# T21: three-tier homolog grouping, counts, subsampling and two-pass cropping
# ---------------------------------------------------------------------------
def _linked_build(root: Path) -> tuple:
    """Build the toy pan-transcriptome with one M82 + two LA0716 homolog copies."""
    inputs = make_inputs(root)
    ortho_rows = [dict(row) for row in inputs["ortho_rows"]]
    ortho_rows.append({"m82_id": "M82PAV_chr01_0", "la_id": "", "chr": "chr01",
                       "start": "50000", "end": "50299", "tier": "HIGH"})
    _write_table(root / "ortho_m82only.tsv", ortho_rows)
    _write_table(root / "homolog_links.tsv", [
        {"la_id": "LAPAV_chr01_0", "m82_id": "M82PAV_chr01_0", "ident": "78", "cov": "0.81"},
        {"la_id": "LAPAV_chr01_1", "m82_id": "M82PAV_chr01_0", "ident": "74", "cov": "0.78"},
    ])
    summary = build_inputs(root, ortho=root / "ortho_m82only.tsv",
                           homolog_links=root / "homolog_links.tsv")
    return summary, quant.read_map(root / "pan" / builder.MAP_NAME)


def test_homolog_links_three_tier_grouping(tmp_path):
    root = tmp_path / "linked"
    root.mkdir()
    summary, map_rows = _linked_build(root)
    linked = [row for row in map_rows
              if row["gene_id"] in {"M82PAV_chr01_0", "LAPAV_chr01_0", "LAPAV_chr01_1"}]
    assert len(linked) == 3
    assert len({row["orthogroup_id"] for row in linked}) == 1
    assert {row["parent"] for row in linked} == {"M82", "LA0716"}
    assert all(row["is_pav"] == 0 and row["tier"] == "HOMOLOG_LINKED"
               and row["allele_resolvable"] == 0
               and row["homology_tier"] == "HOMOLOG_LINKED" for row in linked)
    assert all(row["m82_chr"] == "chr01" for row in linked)
    assert summary["orthogroup_pairs"] == len(CHROMOSOMES) * N_PAIRS
    assert summary["m82_pav"] == len(CHROMOSOMES) * N_PAV - 1
    assert summary["la0716_pav"] == len(CHROMOSOMES) * N_PAV - 2
    assert summary["homolog_linked_groups"] == 1
    assert summary["homology_tier_group_counts"]["HOMOLOG_LINKED"] == 1
    assert summary["homology_tier_group_counts"]["ORTHO_1TO1"] == len(CHROMOSOMES) * N_PAIRS
    assert summary["homology_tier_counts"]["HOMOLOG_LINKED"] == 3
    strict = [row for row in map_rows if row["homology_tier"] == "ORTHO_1TO1"]
    assert len(strict) == 2 * len(CHROMOSOMES) * N_PAIRS
    assert all(row["is_pav"] == 0 for row in strict)
    assert any(row["allele_resolvable"] == 1 for row in strict)
    true_pav = [row for row in map_rows if row["homology_tier"] == "TRUE_PAV"]
    assert len(true_pav) == summary["m82_pav"] + summary["la0716_pav"]
    # The linked LA0716 genes are no longer present as PAV rows.
    pav_ids = {row["gene_id"] for row in true_pav}
    assert {"LAPAV_chr01_0", "LAPAV_chr01_1"}.isdisjoint(pav_ids)


def test_homolog_linked_reads_are_summed_and_do_not_contaminate_breakpoints(tmp_path):
    root = tmp_path / "linked"
    root.mkdir()
    summary, map_rows = _linked_build(root)
    built_linked = {"pan": root / "pan", "map_rows": map_rows}
    samples = ["M82_rep1", "IL_rep1", "LA0716_rep1"]
    result_summary = quantify(built_linked, tmp_path, samples)
    result = result_summary["_result"]
    orthogroup = next(row["orthogroup_id"] for row in map_rows
                      if row["gene_id"] == "M82PAV_chr01_0")
    counts = {row["orthogroup_id"]: row for row in _read_tsv(result / quant.COUNTS_NAME)}
    for sample in samples:
        transcript_values = transcript_reads(map_rows, sample)
        expected = sum(transcript_values[row["transcript_id"]] for row in map_rows
                       if row["orthogroup_id"] == orthogroup)
        assert float(counts[orthogroup][sample]) == pytest.approx(expected, abs=1e-6)
        assert float(counts[orthogroup][sample]) > 0
    ratios = [row for row in _read_tsv(result / quant.RATIO_NAME)
              if row["orthogroup_id"] == orthogroup]
    assert ratios and all(row["segment_callable"] == "0" for row in ratios)
    # one identical allele and one low-read IL gene are not callable; the
    # homolog-linked group must not add another callable gene.
    assert result_summary["samples"]["IL_rep1"]["n_callable_genes"] == (
        len(CHROMOSOMES) * N_PAIRS - 2)
    segments = _read_tsv(result / quant.SEGMENTS_NAME)
    assert all(row["first_gene"] != orthogroup and row["last_gene"] != orthogroup
               for row in segments)
    assert result_summary["n_ortholog_pairs"] == len(CHROMOSOMES) * N_PAIRS


def test_native_unified_gene_counts_and_indexed_views(built, tmp_path):
    samples = ["M82_rep1", "IL_rep1"]
    summary = quantify(built, tmp_path, samples)
    result = summary["_result"]
    tpm_rows = _read_tsv(result / quant.MATRIX_NAME)
    counts_rows = _read_tsv(result / quant.COUNTS_NAME)
    assert list(counts_rows[0]) == list(tpm_rows[0])
    assert [row["orthogroup_id"] for row in counts_rows] == [
        row["orthogroup_id"] for row in tpm_rows]

    for sample in samples:
        transcript_values = transcript_reads(built["map_rows"], sample)
        expected = {}
        for row in built["map_rows"]:
            expected[row["orthogroup_id"]] = expected.get(row["orthogroup_id"], 0.0) + \
                transcript_values[row["transcript_id"]]
        for row in counts_rows:
            assert float(row[sample]) == pytest.approx(expected[row["orthogroup_id"]], abs=1e-6)

    sly_rows = _read_tsv(result / quant.COUNTS_SLY_NAME)
    assert list(sly_rows[0]) == ["gene_id"] + samples
    sly_by_orthogroup = {row["orthogroup_id"]: row["sly_id"] for row in built["map_rows"]
                         if row["sly_id"]}
    base_by_orthogroup = {row["orthogroup_id"]: row for row in counts_rows}
    for row in sly_rows:
        members = [orthogroup for orthogroup, sly_id in sly_by_orthogroup.items()
                   if sly_id == row["gene_id"]]
        assert members
        for sample in samples:
            expected = sum(float(base_by_orthogroup[orthogroup][sample]) for orthogroup in members)
            assert float(row[sample]) == pytest.approx(expected, abs=1e-6)

    m82_rows = _read_tsv(result / quant.COUNTS_M82_NAME)
    assert list(m82_rows[0]) == ["m82_gene_id"] + samples
    assert len(m82_rows) == len(counts_rows)
    m82_by_key = {row["m82_gene_id"]: row for row in m82_rows}
    strict = next(row for row in counts_rows if row["orthogroup_id"] == "OG00001")
    first_m82 = next(row["gene_id"] for row in built["map_rows"]
                     if row["orthogroup_id"] == "OG00001" and row["parent"] == "M82")
    for sample in samples:
        assert float(m82_by_key[first_m82][sample]) == pytest.approx(float(strict[sample]))
    pav_la = next(row for row in counts_rows if row["orthogroup_id"].startswith("PAV_LA_"))
    assert pav_la["orthogroup_id"] in m82_by_key
    assert quant.COUNTS_NAME in summary["outputs"]
    assert quant.COUNTS_M82_NAME in summary["outputs"]
    assert quant.COUNTS_SLY_NAME in summary["outputs"]


def test_counts_exports_without_a_sly_bridge(tmp_path):
    root = tmp_path / "no_bridge"
    root.mkdir()
    make_inputs(root)
    build_inputs(root, sly_map=None)
    built = {"pan": root / "pan", "map_rows": quant.read_map(root / "pan" / builder.MAP_NAME)}
    summary = quantify(built, tmp_path, ["M82_rep1"])
    result = summary["_result"]
    assert (result / quant.COUNTS_NAME).is_file()
    assert (result / quant.COUNTS_M82_NAME).is_file()
    assert not (result / quant.COUNTS_SLY_NAME).exists()
    assert summary["sly_bridge"]["sly_indexed_matrix_written"] is False


def _write_fastq(path: Path, read_ids: list, offset: int = 0) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        for number, read_id in enumerate(read_ids):
            handle.write(f"@{read_id}\nACGTACGT\n+\nIIIIIIII\n")


def _fastq_headers(path: Path) -> list:
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    return [lines[position][1:] for position in range(0, len(lines), 4)]


def test_algorithm_r_subsampling_is_uniform_and_pair_synced(tmp_path):
    read_ids = [f"read{number:03d}" for number in range(20)]
    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    o1, o2 = tmp_path / "out1.fq", tmp_path / "out2.fq"
    _write_fastq(r1, read_ids)
    _write_fastq(r2, read_ids)
    selected = quant.reservoir_sample_indices(len(read_ids), 5, seed=20261217)
    result = quant.subsample_fastq_files([r1, r2], [o1, o2], 5, seed=20261217)
    assert result["selected_indices"] == selected
    assert _fastq_headers(o1) == [read_ids[index] for index in selected]
    assert _fastq_headers(o2) == _fastq_headers(o1)
    # Deterministic with the same seed, and a different seed moves the sample.
    first_o1, first_o2 = o1.read_bytes(), o2.read_bytes()
    quant.subsample_fastq_files([r1, r2], [o1, o2], 5, seed=20261217)
    assert o1.read_bytes() == first_o1 and o2.read_bytes() == first_o2
    other = quant.reservoir_sample_indices(len(read_ids), 5, seed=20261218)
    assert other != selected
    # Algorithm R gives every input index a chance (loose uniformity check).
    observed = Counter(index for seed in range(300)
                       for index in quant.reservoir_sample_indices(len(read_ids), 5, seed))
    assert set(observed) == set(range(len(read_ids)))
    assert min(observed.values()) > 20 and max(observed.values()) < 140


def test_two_pass_transcript_cropping_logic(built, tmp_path):
    segments = [
        {"sample_id": "S1", "state": "AA", "m82_chr": "chr01",
         "m82_start": str(_gene_position(0)[0]), "m82_end": str(_gene_position(0)[1])},
        {"sample_id": "S1", "state": "BB", "m82_chr": "chr04",
         "m82_start": str(_gene_position(0)[0]), "m82_end": str(_gene_position(0)[1])},
        {"sample_id": "S1", "state": "AB", "m82_chr": "chr01",
         "m82_start": str(_gene_position(1)[0]), "m82_end": str(_gene_position(1)[1])},
    ]
    selected = quant.select_transcripts_for_two_pass(built["map_rows"], segments, "S1")
    # AA keeps only M82, BB keeps only LA0716, AB keeps both.
    assert (f"OG00001|M82|M82_chr01_00" in selected) is True
    assert ("OG00001|LA0716|LA_chr01_00" in selected) is False
    assert ("OG00019|M82|M82_chr04_00" in selected) is False
    assert ("OG00019|LA0716|LA_chr04_00" in selected) is True
    assert ("OG00002|M82|M82_chr01_01" in selected) is True
    assert ("OG00002|LA0716|LA_chr01_01" in selected) is True
    # A true LA0716-only PAV has no M82 interval and is retained.
    assert any(transcript.startswith("PAV_LA_") for transcript in selected)
    # A different sample's segments must not affect this sample.
    selected_other = quant.select_transcripts_for_two_pass(built["map_rows"], segments, "S2")
    assert selected_other == {row["transcript_id"] for row in built["map_rows"]}

    segments_path = tmp_path / "segments.tsv"
    _write_table(segments_path, [dict(row) for row in segments])
    out_fa, out_map = tmp_path / "ref.fa", tmp_path / "ref.map.tsv"
    summary = quant.crop_two_pass_reference(
        built["pan"] / builder.FASTA_NAME, built["pan"] / builder.MAP_NAME,
        segments_path, "S1", out_fa, out_map)
    headers = [line[1:] for line in out_fa.read_text(encoding="utf-8").splitlines()
               if line.startswith(">")]
    assert set(headers) == selected
    assert summary["n_transcripts_selected"] == len(selected)
    assert {row["transcript_id"] for row in _read_tsv(out_map)} == selected


@requires_bash
def test_runner_subsample_reads_falls_back_to_algorithm_r_and_keeps_pairs_synced(built, tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    stub = bin_dir / "salmon"
    stub.write_text(STUB_SALMON, encoding="utf-8", newline="\n")
    stub.chmod(0o755)
    paired_ids = [f"pair{number:02d}" for number in range(12)]
    single_ids = [f"single{number:02d}" for number in range(8)]
    r1, r2, single = tmp_path / "paired.R1.fq", tmp_path / "paired.R2.fq", tmp_path / "single.fq"
    _write_fastq(r1, paired_ids)
    _write_fastq(r2, paired_ids)
    _write_fastq(single, single_ids)
    sheet = tmp_path / "samplesheet.csv"
    sheet.write_text(
        "sample_id,r1,r2,group,replicate\n"
        f"S26F2148_rep1,{_portable(r1)},{_portable(r2)},M82,1\n"
        f'IL4-1_leaf_a,"{_portable(single)}",,IL,1\n', encoding="utf-8")
    log = tmp_path / "stub.log"
    log.write_text("", encoding="utf-8")
    env = dict(os.environ,
               PATH=str(bin_dir) + os.pathsep + os.environ.get("PATH", ""),
               STUB_LOG=_portable(log), IL_PAN_PYTHON=_portable(sys.executable),
               PYTHONDONTWRITEBYTECODE="1", SEQTK_BIN="")
    out = tmp_path / "run"
    command = [BASH, _portable(IL_PAN_DIR / "run_il_pan_salmon.sh"),
               "--samplesheet", _portable(sheet),
               "--pantranscriptome", _portable(built["pan"] / builder.FASTA_NAME),
               "--map", _portable(built["pan"] / builder.MAP_NAME),
               "--out-dir", _portable(out), "--threads", "2", "--min-genes", "5",
               "--subsample-reads", "5"]
    done = subprocess.run(command, capture_output=True, text=True, env=env)
    assert done.returncode == 0, f"runner failed:\n{done.stdout}\n{done.stderr}"
    sampled = out / "subsample" / "N5_s42"
    headers_r1 = _fastq_headers(sampled / "S26F2148_rep1.R1.fq")
    headers_r2 = _fastq_headers(sampled / "S26F2148_rep1.R2.fq")
    assert len(headers_r1) == len(headers_r2) == 5
    assert headers_r1 == headers_r2
    assert set(headers_r1).issubset(set(paired_ids))
    assert len(_fastq_headers(sampled / "IL4-1_leaf_a.R1.fq")) == 5
    calls = log.read_text(encoding="utf-8").split("\n--\n")
    quant_calls = [call.split("\n") for call in calls if call.startswith("quant")]
    assert len(quant_calls) == 2
    assert all("/subsample/N5_s42/" in " ".join(call) for call in quant_calls)


@requires_bash
def test_runner_subsample_prefers_seqtk_and_passes_the_configured_seed(built, tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    stub = bin_dir / "salmon"
    stub.write_text(STUB_SALMON, encoding="utf-8", newline="\n")
    stub.chmod(0o755)
    seqtk = tmp_path / "fake_seqtk"
    seqtk.write_text(
        "#!/usr/bin/env bash\n"
        "printf '%s\\n' \"$@\" >> \"$SEQTK_LOG\"\n"
        "echo '--' >> \"$SEQTK_LOG\"\n"
        "cat \"$3\"\n", encoding="utf-8", newline="\n")
    seqtk.chmod(0o755)
    ids = [f"m{number}" for number in range(6)]
    r1, r2 = tmp_path / "p.R1.fq", tmp_path / "p.R2.fq"
    _write_fastq(r1, ids)
    _write_fastq(r2, ids)
    sheet = tmp_path / "sheet.csv"
    sheet.write_text(
        "sample_id,r1,r2,group,replicate\n"
        f"S26F2148_rep1,{_portable(r1)},{_portable(r2)},M82,1\n", encoding="utf-8")
    seqtk_log = tmp_path / "seqtk.log"
    seqtk_log.write_text("", encoding="utf-8")
    salmon_log = tmp_path / "salmon.log"
    salmon_log.write_text("", encoding="utf-8")
    env = dict(os.environ,
               PATH=str(bin_dir) + os.pathsep + os.environ.get("PATH", ""),
               STUB_LOG=_portable(salmon_log), IL_PAN_PYTHON=_portable(sys.executable),
               PYTHONDONTWRITEBYTECODE="1", SEQTK_BIN=_portable(seqtk),
               SEQTK_LOG=_portable(seqtk_log))
    out = tmp_path / "run"
    command = [BASH, _portable(IL_PAN_DIR / "run_il_pan_salmon.sh"),
               "--samplesheet", _portable(sheet),
               "--pantranscriptome", _portable(built["pan"] / builder.FASTA_NAME),
               "--map", _portable(built["pan"] / builder.MAP_NAME),
               "--out-dir", _portable(out), "--threads", "2", "--min-genes", "5",
               "--subsample-reads", "3", "--subsample-seed", "77"]
    done = subprocess.run(command, capture_output=True, text=True, env=env)
    assert done.returncode == 0, f"runner failed:\n{done.stdout}\n{done.stderr}"
    # The fake log contains one argument per line; inspect the two mate invocations.
    seqtk_invocations = seqtk_log.read_text(encoding="utf-8").split("\n--\n")
    seqtk_invocations = [call.splitlines() for call in seqtk_invocations if call.strip()]
    assert len(seqtk_invocations) == 2
    for call in seqtk_invocations:
        assert call[0] == "sample" and call[1] == "-s77" and call[3] == "3"
    assert {call[2] for call in seqtk_invocations} == {_portable(r1), _portable(r2)}
    sampled = out / "subsample" / "N3_s77"
    assert len(_fastq_headers(sampled / "S26F2148_rep1.R1.fq")) == 6


@requires_bash
def test_runner_two_pass_writes_two_pass_counts_and_tpm(built, tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    stub = bin_dir / "salmon"
    stub.write_text(STUB_SALMON, encoding="utf-8", newline="\n")
    stub.chmod(0o755)
    r1, r2 = tmp_path / "p.R1.fq", tmp_path / "p.R2.fq"
    r1.write_text("", encoding="utf-8")
    r2.write_text("", encoding="utf-8")
    sheet = tmp_path / "sheet.csv"
    sheet.write_text(
        "sample_id,r1,r2,group,replicate\n"
        f"S26F2148_rep1,{_portable(r1)},{_portable(r2)},M82,1\n", encoding="utf-8")
    log = tmp_path / "salmon.log"
    log.write_text("", encoding="utf-8")
    env = dict(os.environ,
               PATH=str(bin_dir) + os.pathsep + os.environ.get("PATH", ""),
               STUB_LOG=_portable(log), IL_PAN_PYTHON=_portable(sys.executable),
               PYTHONDONTWRITEBYTECODE="1")
    out = tmp_path / "run"
    command = [BASH, _portable(IL_PAN_DIR / "run_il_pan_salmon.sh"),
               "--samplesheet", _portable(sheet),
               "--pantranscriptome", _portable(built["pan"] / builder.FASTA_NAME),
               "--map", _portable(built["pan"] / builder.MAP_NAME),
               "--out-dir", _portable(out), "--threads", "2", "--min-genes", "5",
               "--two-pass"]
    done = subprocess.run(command, capture_output=True, text=True, env=env)
    assert done.returncode == 0, f"runner failed:\n{done.stdout}\n{done.stderr}"
    two = out / "two_pass"
    assert (two / quant.COUNTS_NAME).is_file()
    assert (two / quant.MATRIX_NAME).is_file()
    assert (two / quant.COUNTS_M82_NAME).is_file()
    assert (two / "refs" / "S26F2148_rep1.fa").is_file()
    assert (two / "refs" / "S26F2148_rep1.map.tsv").is_file()
    calls = log.read_text(encoding="utf-8").split("\n--\n")
    quant_calls = [call for call in calls if call.startswith("quant")]
    index_calls = [call for call in calls if call.startswith("index")]
    assert len(quant_calls) == 2 and len(index_calls) == 2
    assert any("/two_pass/quant/" in call for call in quant_calls)
    denom_path = two / "pass2_denominators.tsv"
    assert denom_path.is_file()
    denom_rows = _read_tsv(denom_path)
    assert denom_rows and {"sample_id", "n_kept_transcripts", "n_removed_transcripts",
                           "ref_length_bp"} <= set(denom_rows[0])
    assert all(int(row["n_kept_transcripts"]) > 0 and int(row["ref_length_bp"]) > 0
               for row in denom_rows)
    assert "WARNING: Pass-2 custom references" in done.stderr


# ---------------------------------------------------------------------------
# T25a: Two-Pass-b symmetric PAV conditioning, generalized parents and hygiene
# ---------------------------------------------------------------------------
def test_two_pass_b_retains_unpaired_parent_a_pav_in_bb_strict_drops_it(tmp_path):
    inputs = make_inputs(tmp_path)
    rows = [dict(row) for row in inputs["ortho_rows"]]
    # Give one true M82 PAV a Parent-A interval inside a BB block.  It has no
    # Parent-B ortholog (no la_id) and must survive Two-Pass-b in BB.
    rows.append({"m82_id": "M82PAV_chr01_0", "la_id": "", "chr": "chr01",
                 "start": "50000", "end": "50299", "tier": "HIGH"})
    _write_table(tmp_path / "ortho_extra.tsv", rows)
    build_inputs(tmp_path, ortho=tmp_path / "ortho_extra.tsv")
    map_rows = quant.read_map(tmp_path / "pan" / builder.MAP_NAME)
    pav_a = next(row for row in map_rows if row["gene_id"] == "M82PAV_chr01_0")
    assert pav_a["is_pav"] == 1 and pav_a["parent"] == "M82"
    assert pav_a["m82_chr"] == "chr01" and pav_a["m82_start"] == "50000"
    segments = [{"sample_id": "S1", "state": "BB", "m82_chr": "chr01",
                 "m82_start": "49000", "m82_end": "51000"}]
    two_b = quant.select_transcripts_for_two_pass(map_rows, segments, "S1")
    strict = quant.select_transcripts_for_two_pass(
        map_rows, segments, "S1", mode="strict_pass2")
    assert pav_a["transcript_id"] in two_b
    assert pav_a["transcript_id"] not in strict
    # This is a true PAV, so no other transcript of the orthogroup should be
    # selected in the strict arm.
    assert not any(row["orthogroup_id"] == pav_a["orthogroup_id"]
                   and row["transcript_id"] in strict for row in map_rows)


def test_two_pass_b_state_uses_parent_a_interval_not_parent_b_gene_prefix():
    rows = [
        {"transcript_id": "OG1|M82|M82_chr12x", "orthogroup_id": "OG1",
         "parent": "M82", "is_pav": 0, "m82_chr": "chr12",
         "m82_start": "100", "m82_end": "300"},
        {"transcript_id": "OG1|LA0716|LA_chr02x", "orthogroup_id": "OG1",
         "parent": "LA0716", "is_pav": 0, "m82_chr": "chr12",
         "m82_start": "100", "m82_end": "300"},
    ]
    segments = [{"sample_id": "S1", "state": "BB", "m82_chr": "chr12",
                 "m82_start": "1", "m82_end": "500"}]
    selected = quant.select_transcripts_for_two_pass(rows, segments, "S1")
    # Parent-B is the BB allele even though its gene-id prefix says chr02; the
    # Parent-A ortholog is still correctly dropped in BB.
    assert "OG1|LA0716|LA_chr02x" in selected
    assert "OG1|M82|M82_chr12x" not in selected


def test_two_pass_b_aa_and_ab_crop_parent_b_pavs_and_keep_a_pavs():
    rows = [
        {"transcript_id": "A_PAV", "orthogroup_id": "PAV_A", "parent": "M82",
         "is_pav": 1, "m82_chr": "chrAA", "m82_start": "100", "m82_end": "200"},
        {"transcript_id": "B_PAV", "orthogroup_id": "PAV_B", "parent": "LA0716",
         "is_pav": 1, "m82_chr": "chrAA", "m82_start": "100", "m82_end": "200"},
        {"transcript_id": "A_ORTHO", "orthogroup_id": "OG1", "parent": "M82",
         "is_pav": 0, "m82_chr": "chrAA", "m82_start": "100", "m82_end": "200"},
        {"transcript_id": "B_ORTHO", "orthogroup_id": "OG1", "parent": "LA0716",
         "is_pav": 0, "m82_chr": "chrAA", "m82_start": "100", "m82_end": "200"},
    ]
    segments = [{"sample_id": "S1", "state": "AA", "m82_chr": "chrAA",
                 "m82_start": "1", "m82_end": "500"}]
    selected = quant.select_transcripts_for_two_pass(rows, segments, "S1")
    assert "A_PAV" in selected and "A_ORTHO" in selected
    assert "B_PAV" not in selected and "B_ORTHO" not in selected
    ab = [{"sample_id": "S1", "state": "AB", "m82_chr": "chrAA",
           "m82_start": "1", "m82_end": "500"}]
    assert {row["transcript_id"] for row in rows} <= quant.select_transcripts_for_two_pass(
        rows, ab, "S1")


def test_crop_two_pass_b_reports_denominator_fields_and_warning(built, tmp_path):
    segments = [{"sample_id": "S1", "state": "AA", "m82_chr": "chr01",
                 "m82_start": "1", "m82_end": "2000"},
                {"sample_id": "S1", "state": "BB", "m82_chr": "chr04",
                 "m82_start": "1", "m82_end": "2000"}]
    segments_path = tmp_path / "segments_denom.tsv"
    _write_table(segments_path, segments)
    out_fa = tmp_path / "denom.fa"
    summary = quant.crop_two_pass_reference(
        built["pan"] / builder.FASTA_NAME, built["pan"] / builder.MAP_NAME,
        segments_path, "S1", out_fa)
    assert summary["mode"] == "two_pass_b"
    assert summary["n_kept_transcripts"] == summary["n_transcripts_selected"]
    assert summary["n_removed_transcripts"] == (
        summary["n_transcripts_total"] - summary["n_kept_transcripts"])
    assert summary["ref_length_bp"] > 0
    assert "TPM" in summary["denominator_warning"] and "NumReads" in summary["denominator_warning"]
    assert out_fa.is_file() and summary["n_removed_transcripts"] > 0


def test_is_pav_strict_validation_rejects_malformed_values(built, tmp_path):
    bad = [dict(row) for row in built["map_rows"]]
    bad[0]["is_pav"] = "2"
    bad_path = tmp_path / "bad_map.tsv"
    _write_table(bad_path, bad)
    with pytest.raises(quant.QuantError, match="is_pav"):
        quant.read_map(bad_path)
    bad[0]["is_pav"] = "?"
    _write_table(bad_path, bad)
    with pytest.raises(quant.QuantError, match="is_pav"):
        quant.read_map(bad_path)


def test_generalized_parent_a_parent_b_rice_names(tmp_path):
    make_inputs(tmp_path)
    summary = build_inputs(tmp_path, parent_a="Nipponbare", parent_b="93-11")
    assert summary["parent_a"] == "Nipponbare" and summary["parent_b"] == "93-11"
    map_path = tmp_path / "pan" / builder.MAP_NAME
    rows = quant.read_map(map_path)
    assert {row["parent"] for row in rows} == {"Nipponbare", "93-11"}
    assert any(row["transcript_id"].startswith("PAV_Nipponbare_") for row in rows)
    assert any(row["transcript_id"].startswith("PAV_93-11_") for row in rows)
    assert any("|Nipponbare|" in row["transcript_id"] for row in rows)
    # quant.run accepts the same labels and validates the index against them.
    quant_path = tmp_path / "rice_quant.sf"
    tpm = 1_000_000.0 / len(rows)
    with open(quant_path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("Name\tLength\tEffectiveLength\tTPM\tNumReads\n")
        for row in rows:
            handle.write(f"{row['transcript_id']}\t300\t245.0\t{tpm:.6f}\t100.0\n")
    sheet = tmp_path / "rice_samples.csv"
    with open(sheet, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["sample_id", "quant_sf_path", "group", "replicate"])
        writer.writerow(["rice1", str(quant_path), "Nipponbare", 1])
    result = quant.run(sheet, map_path, tmp_path / "rice_result", log=_quiet,
                       parent_a="Nipponbare", parent_b="93-11")
    assert result["parent_a"] == "Nipponbare" and result["parent_b"] == "93-11"
    assert result["n_pav_parent_a"] == summary["m82_pav"]
    assert result["n_pav_parent_b"] == summary["la0716_pav"]
