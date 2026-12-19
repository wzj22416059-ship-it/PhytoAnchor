#!/usr/bin/env python
"""Unified gene expression, allelic ratios and AA/AB/BB segments from salmon output.

Every sample's ``quant.sf`` is named in a samplesheet, never discovered by a glob, so
file names are free-form and a missing or duplicated sample is an error instead of a
silently shorter matrix.  All outputs go to --out-dir:

il_unified_gene_tpm.tsv              genes x samples TPM.  A 1:1 ortholog contributes
                                     the sum of its M82 and LA0716 allele, a
                                     presence/absence gene contributes itself.  Every
                                     gene is therefore counted once and each column
                                     sums to 1e6.  Rows are indexed by orthogroup_id
                                     and carry the Solyc bridge in sly_id.
il_unified_gene_tpm_sly_indexed.tsv  the same matrix restricted to orthogroups with a
                                     Solyc bridge and keyed by Solyc gene id: the
                                     shape PhytoAnchor's co-expression loader reads.
                                     Only written when the map has a bridge.
il_unified_gene_counts.tsv            the same orthogroup-by-sample layout in raw
                                     salmon NumReads (summed per orthogroup); the
                                     count and TPM matrices are built from the same
                                     ``reads[orthogroup]`` pass.
il_unified_gene_counts_sly_indexed.tsv  counts keyed by Solyc id (only when a bridge
                                     exists), with the same row sums as the base matrix.
il_unified_gene_counts_m82_indexed.tsv  counts keyed by M82 T2T gene id (LA-only true
                                     PAVs fall back to their orthogroup id).
il_allelic_ratio_by_gene.tsv         long table with la_frac = LA0716 reads / (M82 +
                                     LA0716 reads) for every 1:1 ortholog with at
                                     least --min-reads reads in that sample.
il_breakpoints.bed                   AA/AB/BB segments of all samples (BED9)
il_segments.tsv                      the same segments with the flanking markers
il_introgression_summary.json        per-sample introgression summary and parameters

The segment caller is deterministic.  A callable gene is called from its la_frac
(AA <= --aa-max, BB >= --bb-min, otherwise AB), a Viterbi pass removes isolated
disagreements, and runs shorter than --min-genes are absorbed by a neighbour.  A gene
is callable when it has M82 coordinates, enough reads, and salmon can in principle
tell its two alleles apart.  Orthologs whose alleles have the same CDS, or whose CDS
is repeated elsewhere in the index, are left out: they would look heterozygous in
every sample.

``strandedness`` is a separate check: it reads a salmon output directory and reports
the library type salmon settled on and the strand mapping bias behind it, so that
``-l A`` is verified and not just assumed.

Standard library only.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import random
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.il_pan import build_dual_parent_pantranscriptome as builder  # noqa: E402

PARENT_M82, PARENT_LA = "M82", "LA0716"
STATES = ("AA", "AB", "BB")
BED_COLORS = {"AA": "150,150,150", "AB": "230,159,0", "BB": "86,180,233"}
SAMPLE_COLUMNS = ("sample_id", "quant_sf_path", "group", "replicate")
MAP_COLUMNS = ("transcript_id", "orthogroup_id", "parent", "gene_id", "sly_id", "m82_chr",
               "m82_start", "m82_end", "is_pav")
MATRIX_NAME = "il_unified_gene_tpm.tsv"
MATRIX_SLY_NAME = "il_unified_gene_tpm_sly_indexed.tsv"
COUNTS_NAME = "il_unified_gene_counts.tsv"
COUNTS_SLY_NAME = "il_unified_gene_counts_sly_indexed.tsv"
COUNTS_M82_NAME = "il_unified_gene_counts_m82_indexed.tsv"
RATIO_NAME = "il_allelic_ratio_by_gene.tsv"
BED_NAME = "il_breakpoints.bed"
SEGMENTS_NAME = "il_segments.tsv"
SUMMARY_NAME = "il_introgression_summary.json"
LIB_TYPES = ("U", "SF", "SR", "IU", "ISF", "ISR", "MU", "MSF", "MSR", "OU", "OF", "OR")
RATIO_COLUMNS = ("sample_id", "group", "replicate", "orthogroup_id", "m82_gene_id", "la_gene_id",
                 "sly_id", "m82_chr", "m82_start", "m82_end", "m82_reads", "la_reads",
                 "total_reads", "la_frac", "segment_callable")
SEGMENT_COLUMNS = ("sample_id", "group", "replicate", "state", "m82_chr", "m82_start", "m82_end",
                   "n_genes", "mean_la_frac", "left_flank_end", "right_flank_start", "first_gene",
                   "last_gene", "hard_calls_overruled")
QUANT_HEADER = ["Name", "Length", "EffectiveLength", "TPM", "NumReads"]


class QuantError(Exception):
    """Inputs that do not fit together; nothing is written for the run."""


def natural_key(text: str) -> tuple:
    """Sort key that orders chr2 before chr10 and still compares unrelated names."""
    return tuple((0, int(part), "") if part.isdigit() else (1, 0, part)
                 for part in re.split(r"(\d+)", text)) + ((1, 0, text),)


def _table(path: Path, required: tuple, delimiter: str = "\t") -> list:
    """(row, line number) pairs of a delimited text table, with lower-case column names."""
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        names = [(name or "").strip().lower() for name in (reader.fieldnames or [])]
        missing = [column for column in required if column not in names]
        if missing:
            raise QuantError(f"{path.name}: need the column(s) {missing}")
        actual = {name.strip().lower(): name for name in reader.fieldnames}
        return [({column.lower(): (row.get(actual[column.lower()]) or "").strip() for column in actual},
                 line_no) for line_no, row in enumerate(reader, 2)]


def read_map(path: Path) -> list:
    """Rows of pantranscriptome_index_map.tsv, in file order."""
    rows = [row for row, _line_no in _table(path, MAP_COLUMNS) if row.get("transcript_id")]
    if not rows:
        raise QuantError(f"{path.name}: no transcripts")
    # a hand-made map without the column is taken to contain resolvable orthologs
    has_resolvable = "allele_resolvable" in rows[0]
    for row in rows:
        raw_pav = str(row.get("is_pav", "")).strip()
        if raw_pav not in {"0", "1"}:
            raise QuantError(
                f"{path.name}: is_pav must be exactly 0 or 1, got {raw_pav!r} "
                f"({row.get('transcript_id', '?')})")
        try:
            row["is_pav"] = int(raw_pav)
            resolvable = int(row.get("allele_resolvable") or 0) if has_resolvable else 1
        except ValueError:
            raise QuantError(f"{path.name}: is_pav and allele_resolvable must be 0 or 1 "
                             f"({row['transcript_id']})") from None
        if row["is_pav"] not in (0, 1) or resolvable not in (0, 1):
            raise QuantError(f"{path.name}: is_pav and allele_resolvable must be 0 or 1 "
                             f"({row['transcript_id']})")
        row["allele_resolvable"] = 0 if row["is_pav"] else resolvable
    return rows


def read_samplesheet(path: Path) -> list:
    """Samples in file order.  The four columns are required and sample_id is unique."""
    samples, seen = [], set()
    for row, line_no in _table(path, SAMPLE_COLUMNS, delimiter=","):
        sample = {column: row[column] for column in SAMPLE_COLUMNS}
        if not any(sample.values()):
            continue
        sample_id = sample["sample_id"]
        if not sample_id:
            raise QuantError(f"{path.name} line {line_no}: empty sample_id")
        if not sample["quant_sf_path"]:
            raise QuantError(f"{path.name} line {line_no}: {sample_id} has no quant_sf_path; "
                             "name every salmon output explicitly")
        if sample_id in seen:
            raise QuantError(f"{path.name} line {line_no}: sample_id {sample_id} appears twice")
        if re.search(r"\s|\|", sample_id):
            raise QuantError(f"{path.name} line {line_no}: sample_id '{sample_id}' must not contain "
                             "spaces or '|'")
        seen.add(sample_id)
        samples.append(sample)
    if not samples:
        raise QuantError(f"{path.name}: no samples")
    return samples


def read_quant_sf(path: Path) -> dict:
    """transcript name -> (TPM, NumReads) of one salmon quant.sf."""
    quant = {}
    with open(path, encoding="utf-8") as handle:
        if handle.readline().rstrip("\r\n").split("\t")[:5] != QUANT_HEADER:
            raise QuantError(f"{path}: not a salmon quant.sf (unexpected header)")
        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 5:
                raise QuantError(f"{path}: malformed line '{line[:60].strip()}'")
            quant[fields[0]] = (float(fields[3]), float(fields[4]))
    if not quant:
        raise QuantError(f"{path}: no transcripts")
    return quant


def _pan_index(map_rows: list, parent_a: str = PARENT_M82,
               parent_b: str = PARENT_LA) -> dict:
    """Orthogroups in map order, alleles per parent, and transcript -> orthogroup.

    A non-PAV orthogroup has at least one M82 and at least one LA0716 transcript.
    T21 multi-copy/homolog-linked groups may have several alleles of one parent;
    they are kept as lists so their reads are summed exactly once.  Groups marked
    ``HOMOLOG_LINKED`` (or with more than one allele on a side) are listed in
    ``homolog`` and are never used for allelic-ratio breakpoints.
    """
    order, pair, pav, by_name = [], {}, set(), {}
    for row in map_rows:
        orthogroup = row["orthogroup_id"]
        by_name[row["transcript_id"]] = orthogroup
        if row["is_pav"]:
            fresh = orthogroup not in pav and orthogroup not in pair
            pav.add(orthogroup)
        else:
            fresh = orthogroup not in pair and orthogroup not in pav
            pair.setdefault(orthogroup, {}).setdefault(row["parent"], []).append(row)
        if fresh:
            order.append(orthogroup)
    broken = [orthogroup for orthogroup, alleles in pair.items()
              if set(alleles) != {parent_a, parent_b}]
    if broken:
        raise QuantError(f"the index map has {len(broken)} orthogroup(s) without a {parent_a} "
                         f"and a {parent_b} allele, e.g. {broken[:3]}")
    if pav & set(pair):
        raise QuantError("the index map uses one orthogroup id for both a pair and a presence/absence gene")
    homolog = set()
    for orthogroup, alleles in pair.items():
        rows = [row for parent_rows in alleles.values() for row in parent_rows]
        if any(len(parent_rows) != 1 for parent_rows in alleles.values()):
            homolog.add(orthogroup)
            continue
        if any((row.get("homology_tier", "").upper() == "HOMOLOG_LINKED"
                or row.get("tier", "").upper() == "HOMOLOG_LINKED") for row in rows):
            homolog.add(orthogroup)
    return {"order": order, "pair": pair, "by_name": by_name, "names": set(by_name),
            "pav": pav, "homolog": homolog,
            "strict": set(pair) - homolog,
            "parent_a": parent_a, "parent_b": parent_b}


def hard_state(la_frac: float, aa_max: float, bb_min: float) -> str:
    """AA when la_frac <= aa_max, BB when la_frac >= bb_min, otherwise AB."""
    if la_frac <= aa_max:
        return "AA"
    return "BB" if la_frac >= bb_min else "AB"


def viterbi(hard: list, switch_rate: float = 0.01, emission_error: float = 0.05) -> list:
    """Most likely state path behind the per-gene calls; ties go to the earlier state."""
    if not hard:
        return []
    stay, switch = math.log(1.0 - 2.0 * switch_rate), math.log(switch_rate)
    wrong = math.log(emission_error) - math.log(1.0 - emission_error)
    size = len(STATES)
    score = [[0.0] * size for _ in hard]
    back = [[0] * size for _ in hard]
    for position, call in enumerate(hard):
        for state in range(size):
            emission = 0.0 if STATES[state] == call else wrong
            if position == 0:
                score[0][state] = emission                     # the uniform start is a constant
                continue
            best, best_value = 0, float("-inf")
            for previous in range(size):
                value = score[position - 1][previous] + (stay if previous == state else switch)
                if value > best_value:
                    best, best_value = previous, value
            score[position][state] = emission + best_value
            back[position][state] = best
    path = [max(range(size), key=lambda state: (score[-1][state], -state))]
    for position in range(len(hard) - 1, 0, -1):
        path.append(back[position][path[-1]])
    path.reverse()
    return [STATES[state] for state in path]


def runs_of(states: list) -> list:
    """[state, first index, index after the last] of each maximal run of equal states."""
    runs = []
    for position, state in enumerate(states):
        if runs and runs[-1][0] == state:
            runs[-1][2] = position + 1
        else:
            runs.append([state, position, position + 1])
    return runs


def merge_short_runs(states: list, min_genes: int):
    """Absorb every run shorter than min_genes into its longer neighbour (ties: the left one).

    Returns None when the whole sequence is shorter than min_genes: nothing can be called.
    """
    if len(states) < min_genes:
        return None
    states = list(states)
    while True:
        runs = runs_of(states)
        short = [number for number, run in enumerate(runs) if run[2] - run[1] < min_genes]
        if not short or len(runs) == 1:
            return states
        number = short[0]
        if number == 0:
            target = runs[1][0]
        elif number == len(runs) - 1:
            target = runs[-2][0]
        else:
            left, right = runs[number - 1], runs[number + 1]
            target = left[0] if left[2] - left[1] >= right[2] - right[1] else right[0]
        states[runs[number][1]:runs[number][2]] = [target] * (runs[number][2] - runs[number][1])


def call_segments(genes: list, min_genes: int = 5, aa_max: float = 0.15, bb_min: float = 0.85,
                  switch_rate: float = 0.01, emission_error: float = 0.05) -> list:
    """AA/AB/BB segments of one sample on one chromosome.

    ``genes`` are the callable genes sorted by M82 start, each with la_frac, m82_chr,
    m82_start, m82_end and orthogroup_id.  Fewer than min_genes callable genes gives
    no segment.
    """
    _check_params({"min_reads": 0, "min_genes": min_genes, "aa_max": aa_max, "bb_min": bb_min,
                   "switch_rate": switch_rate, "emission_error": emission_error})
    if len(genes) < min_genes:
        return []
    hard = [hard_state(gene["la_frac"], aa_max, bb_min) for gene in genes]
    states = merge_short_runs(viterbi(hard, switch_rate, emission_error), min_genes)
    segments = []
    for state, first, last in runs_of(states):
        block = genes[first:last]
        segments.append({
            "state": state, "m82_chr": block[0]["m82_chr"], "n_genes": len(block),
            "m82_start": min(int(gene["m82_start"]) for gene in block),
            "m82_end": max(int(gene["m82_end"]) for gene in block),
            "mean_la_frac": sum(gene["la_frac"] for gene in block) / len(block),
            # the crossover lies between the flanking marker and the segment's outer gene
            "left_flank_end": genes[first - 1]["m82_end"] if first else "",
            "right_flank_start": genes[last]["m82_start"] if last < len(genes) else "",
            "first_gene": block[0]["orthogroup_id"], "last_gene": block[-1]["orthogroup_id"],
            "hard_calls_overruled": sum(1 for position in range(first, last) if hard[position] != state),
        })
    return segments


def quantify_sample(sample: dict, index: dict, min_reads: int,
                    allow_missing_transcripts: bool = False) -> tuple:
    """(orthogroup TPM, orthogroup reads, allelic-ratio rows) of one sample.

    ``allow_missing_transcripts`` is used by the two-pass runner, whose sample-
    specific reference intentionally omits alleles that do not match the inferred
    genotype; omitted transcripts contribute zero.
    """
    try:
        quant = read_quant_sf(Path(sample["quant_sf_path"]))
    except OSError as exc:
        raise QuantError(f"{sample['sample_id']}: cannot read {sample['quant_sf_path']} "
                         f"({exc.strerror or exc})") from None
    except ValueError as exc:
        raise QuantError(f"{sample['sample_id']}: {exc}") from None
    expected = index["names"]
    unknown_set, absent_set = set(quant) - expected, expected - set(quant)
    if unknown_set or (absent_set and not allow_missing_transcripts):
        unknown, absent = sorted(set(quant) - expected), sorted(expected - set(quant))
        raise QuantError(
            f"{sample['sample_id']}: quant.sf does not match the index map ({len(unknown)} unknown and "
            f"{len(absent)} missing transcripts, e.g. {unknown[:2]} {absent[:2]}); was it quantified against "
            "this pan-transcriptome?")
    tpm = {orthogroup: 0.0 for orthogroup in index["order"]}
    reads = dict(tpm)
    parent_a = index.get("parent_a", PARENT_M82)
    parent_b = index.get("parent_b", PARENT_LA)
    for name, (value, count) in quant.items():
        orthogroup = index["by_name"][name]
        tpm[orthogroup] += value
        reads[orthogroup] += count
    ratios = []
    for orthogroup, alleles in index["pair"].items():
        m82_rows, la_rows = alleles[parent_a], alleles[parent_b]
        m82 = m82_rows[0]
        m82_reads = sum(quant.get(row["transcript_id"], (0.0, 0.0))[1] for row in m82_rows)
        la_reads = sum(quant.get(row["transcript_id"], (0.0, 0.0))[1] for row in la_rows)
        total = m82_reads + la_reads
        if total < min_reads:
            continue
        is_homolog = orthogroup in index.get("homolog", set())
        segment_callable = int(
            not is_homolog and len(m82_rows) == 1 and len(la_rows) == 1
            and bool(m82["m82_chr"]) and bool(m82["allele_resolvable"]))
        joined = lambda rows, key: ";".join(row[key] for row in rows)  # noqa: E731
        ratios.append({
            "sample_id": sample["sample_id"], "group": sample["group"], "replicate": sample["replicate"],
            "orthogroup_id": orthogroup, "m82_gene_id": joined(m82_rows, "gene_id"),
            "la_gene_id": joined(la_rows, "gene_id"),
            "sly_id": m82["sly_id"], "m82_chr": m82["m82_chr"], "m82_start": m82["m82_start"],
            "m82_end": m82["m82_end"], "m82_reads": m82_reads, "la_reads": la_reads, "total_reads": total,
            "la_frac": la_reads / total,
            "segment_callable": segment_callable,
        })
    return tpm, reads, ratios


def summarize_sample(sample: dict, ratios: list, params: dict) -> tuple:
    """(per-sample summary, segment rows) over the callable genes of every chromosome."""
    by_chromosome = {}
    for row in ratios:
        if row["segment_callable"]:
            by_chromosome.setdefault(row["m82_chr"], []).append(row)
    segments, too_few = [], []
    for chromosome in sorted(by_chromosome, key=natural_key):
        genes = sorted(by_chromosome[chromosome],
                       key=lambda row: (int(row["m82_start"]), int(row["m82_end"]), row["orthogroup_id"]))
        if len(genes) < params["min_genes"]:
            too_few.append({"m82_chr": chromosome, "n_callable_genes": len(genes)})
            continue
        for segment in call_segments(genes, params["min_genes"], params["aa_max"], params["bb_min"],
                                     params["switch_rate"], params["emission_error"]):
            segment.update(sample_id=sample["sample_id"], group=sample["group"],
                           replicate=sample["replicate"])
            segments.append(segment)
    span = sum(max(int(row["m82_end"]) for row in rows) - min(int(row["m82_start"]) for row in rows) + 1
               for rows in by_chromosome.values())
    genes_by_state = {state: sum(segment["n_genes"] for segment in segments if segment["state"] == state)
                      for state in STATES}
    summary = {
        "group": sample["group"], "replicate": sample["replicate"], "n_orthogroups_with_reads": None,
        "n_ratio_genes": len(ratios),
        "n_callable_genes": sum(len(rows) for rows in by_chromosome.values()),
        "n_segments": len(segments),
        "segments_by_state": {state: sum(1 for segment in segments if segment["state"] == state)
                              for state in STATES},
        "callable_genes_by_state": genes_by_state,
        "callable_genes_in_called_segments": sum(genes_by_state.values()),
        "span_of_callable_genes_bp": span,
        "bp_by_state": {state: sum(segment["m82_end"] - segment["m82_start"] + 1
                                   for segment in segments if segment["state"] == state)
                        for state in STATES},
        "chromosomes_below_min_genes": too_few,
        "introgressed_segments": [{key: segment[key] for key in
                                   ("m82_chr", "m82_start", "m82_end", "state", "n_genes", "mean_la_frac")}
                                  for segment in segments if segment["state"] != "AA"],
    }
    for state in ("AB", "BB"):
        summary[f"frac_callable_genes_{state}"] = (
            round(genes_by_state[state] / summary["n_callable_genes"], 6)
            if summary["n_callable_genes"] else None)
        summary[f"frac_span_bp_{state}"] = (
            round(summary["bp_by_state"][state] / span, 6) if span else None)
    return summary, segments


def is_stranded_type(name: str) -> bool:
    return name in ("SF", "SR") or (len(name) == 3 and name[1] == "S")


def check_strandedness(quant_dir: Path) -> dict:
    """The library type salmon settled on for one output directory, and whether the strand
    mapping bias behind that choice agrees with it (about 0 or 1 for a stranded library,
    about 0.5 for an unstranded one)."""
    quant_dir = Path(quant_dir)
    counts_path = quant_dir / "lib_format_counts.json"
    if not counts_path.is_file():
        counts_path = quant_dir / "aux_info" / "lib_format_counts.json"
    if not counts_path.is_file():
        raise QuantError(f"{quant_dir}: lib_format_counts.json not found (checked root and aux_info/); not a salmon output "
                         "directory?")
    data = json.loads(counts_path.read_text(encoding="utf-8"))
    nested = data.get("counts") if isinstance(data.get("counts"), dict) else {}
    counts = {name: int(data.get(name, nested.get(name, 0)) or 0) for name in LIB_TYPES}
    meta_path = quant_dir / "aux_info" / "meta_info.json"
    library_types = json.loads(meta_path.read_text(encoding="utf-8")).get("library_types") \
        if meta_path.is_file() else None
    expected = (library_types or [data.get("expected_format")])[0]
    bias, ratio = data.get("strand_mapping_bias"), data.get("compatible_fragment_ratio")
    strong = bias is not None and (bias <= 0.1 or bias >= 0.9)
    middle = bias is not None and 0.2 <= bias <= 0.8
    if expected is None:
        verdict = "no_library_type"
    elif not (strong or middle):
        verdict = "weakly_stranded"
    elif is_stranded_type(expected) == strong:
        verdict = "stranded_consistent" if strong else "unstranded_consistent"
    else:
        verdict = "inconsistent_strand_bias"
    messages = []
    if verdict == "inconsistent_strand_bias":
        messages.append(f"salmon called {expected} but the strand mapping bias is {bias:.3f}; "
                        "check the library before using the quantification")
    if ratio is not None and ratio < 0.5:
        messages.append(f"only {ratio:.1%} of the fragments fit the detected library type")
    return {
        "quant_dir": str(quant_dir), "expected_format": expected,
        "stranded_library": is_stranded_type(expected) if expected else None,
        "strand_mapping_bias": bias, "compatible_fragment_ratio": ratio,
        "fragment_counts_by_type": {name: count for name, count in counts.items() if count},
        "verdict": verdict, "messages": messages,
    }


def _check_params(params: dict) -> None:
    if not 0 <= params["aa_max"] < 0.5 < params["bb_min"] <= 1:
        raise QuantError("need 0 <= --aa-max < 0.5 < --bb-min <= 1")
    if not 0 < params["switch_rate"] < 0.5 or not 0 < params["emission_error"] < 0.5:
        raise QuantError("--switch-rate and --emission-error must lie strictly between 0 and 0.5")
    if params["min_genes"] < 1 or params["min_reads"] < 0:
        raise QuantError("--min-genes must be >= 1 and --min-reads >= 0")


def _write_matrix(path: Path, header: str, row_labels: list, keys: list, columns: list) -> float:
    """TPM matrix with one row per key; returns the largest gap between a column sum and 1e6."""
    totals = [0.0] * len(columns)
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(header + "\n")
        for label, key in zip(row_labels, keys):
            values = ["%.6f" % column[key] for column in columns]
            totals = [total + float(value) for total, value in zip(totals, values)]
            handle.write("\t".join([label] + values) + "\n")
    return max(abs(total - 1e6) for total in totals) if totals else 0.0


def _m82_indexed_labels(index: dict, map_rows: list) -> list:
    """One count-matrix key per orthogroup: M82 gene id, or orthogroup id if LA-only."""
    by_orthogroup: dict[str, list[str]] = {}
    parent_a = index.get("parent_a", PARENT_M82)
    for row in map_rows:
        if row["parent"] == parent_a:
            by_orthogroup.setdefault(row["orthogroup_id"], []).append(row["gene_id"])
    labels = []
    for orthogroup in index["order"]:
        ids = sorted(set(by_orthogroup.get(orthogroup, [])), key=natural_key)
        labels.append(";".join(ids) if ids else orthogroup)
    return labels


def run(samplesheet: Path, map_path: Path, out_dir: Path, min_reads: int = 10, min_genes: int = 5,
        aa_max: float = 0.15, bb_min: float = 0.85, switch_rate: float = 0.01,
        emission_error: float = 0.05, log=print,
        allow_missing_transcripts: bool = False,
        parent_a: str = PARENT_M82, parent_b: str = PARENT_LA) -> dict:
    """Write every output named in the module docstring into out_dir; return the summary.

    Every sample is read and checked before anything is written, so a bad samplesheet
    leaves no partial results behind.
    """
    params = {"min_reads": min_reads, "min_genes": min_genes, "aa_max": aa_max, "bb_min": bb_min,
              "switch_rate": switch_rate, "emission_error": emission_error}
    _check_params(params)
    map_rows = read_map(map_path)
    index = _pan_index(map_rows, parent_a=parent_a, parent_b=parent_b)
    samples = read_samplesheet(samplesheet)

    columns, read_columns, ratio_rows, segment_rows, summaries = [], [], [], [], {}
    for sample in samples:
        tpm, reads, ratios = quantify_sample(sample, index, min_reads,
                                             allow_missing_transcripts=allow_missing_transcripts)
        summary, segments = summarize_sample(sample, ratios, params)
        summary["n_orthogroups_with_reads"] = sum(1 for count in reads.values() if count > 0)
        summaries[sample["sample_id"]] = summary
        columns.append(tpm)
        read_columns.append(reads)
        ratio_rows.extend(ratios)
        segment_rows.extend(segments)
        log(f"{sample['sample_id']}: {summary['n_callable_genes']} callable genes, "
            + ", ".join(f"{state} {summary['segments_by_state'][state]}" for state in STATES) + " segments")

    position = {sample["sample_id"]: number for number, sample in enumerate(samples)}
    ratio_rows.sort(key=lambda row: (position[row["sample_id"]], natural_key(row["m82_chr"]),
                                     int(row["m82_start"] or 0), row["orthogroup_id"]))
    segment_rows.sort(key=lambda row: (position[row["sample_id"]], natural_key(row["m82_chr"]),
                                       row["m82_start"], row["m82_end"]))
    sly = {row["orthogroup_id"]: row["sly_id"] for row in map_rows if row["sly_id"]}
    bridge = {}
    for orthogroup, sly_id in sly.items():
        bridge.setdefault(sly_id, []).append(orthogroup)
    bridge_order = sorted(bridge, key=natural_key)

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    sample_ids = "\t".join(sample["sample_id"] for sample in samples)
    base_labels = [f"{orthogroup}\t{sly.get(orthogroup, '')}" for orthogroup in index["order"]]
    drift = _write_matrix(out_dir / MATRIX_NAME, "orthogroup_id\tsly_id\t" + sample_ids,
                          base_labels, index["order"], columns)
    _write_matrix(out_dir / COUNTS_NAME, "orthogroup_id\tsly_id\t" + sample_ids,
                  base_labels, index["order"], read_columns)
    if bridge_order:
        bridged = [{sly_id: sum(column[orthogroup] for orthogroup in bridge[sly_id])
                    for sly_id in bridge_order} for column in columns]
        _write_matrix(out_dir / MATRIX_SLY_NAME, "gene_id\t" + sample_ids, bridge_order, bridge_order, bridged)
        bridged_counts = [{sly_id: sum(column[orthogroup] for orthogroup in bridge[sly_id])
                           for sly_id in bridge_order} for column in read_columns]
        _write_matrix(out_dir / COUNTS_SLY_NAME, "gene_id\t" + sample_ids, bridge_order,
                      bridge_order, bridged_counts)
    _write_matrix(out_dir / COUNTS_M82_NAME, "m82_gene_id\t" + sample_ids,
                  _m82_indexed_labels(index, map_rows), index["order"], read_columns)

    with open(out_dir / RATIO_NAME, "w", encoding="utf-8", newline="\n") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(RATIO_COLUMNS)
        for row in ratio_rows:
            writer.writerow([
                row["sample_id"], row["group"], row["replicate"], row["orthogroup_id"],
                row["m82_gene_id"], row["la_gene_id"], row["sly_id"], row["m82_chr"], row["m82_start"],
                row["m82_end"], "%.6f" % row["m82_reads"], "%.6f" % row["la_reads"],
                "%.6f" % row["total_reads"], "%.6f" % row["la_frac"], row["segment_callable"]])
    with open(out_dir / SEGMENTS_NAME, "w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(handle, fieldnames=SEGMENT_COLUMNS, delimiter="\t", lineterminator="\n",
                                extrasaction="ignore")
        writer.writeheader()
        for row in segment_rows:
            writer.writerow({**row, "mean_la_frac": "%.6f" % row["mean_la_frac"]})
    with open(out_dir / BED_NAME, "w", encoding="utf-8", newline="\n") as handle:
        for row in sorted(segment_rows, key=lambda row: (natural_key(row["m82_chr"]), row["m82_start"],
                                                         row["m82_end"], row["sample_id"])):
            start, end = row["m82_start"] - 1, row["m82_end"]       # BED starts at 0 and excludes the end
            handle.write(f"{row['m82_chr']}\t{start}\t{end}\t{row['sample_id']}|{row['state']}\t"
                         f"{min(row['n_genes'], 1000)}\t.\t{start}\t{end}\t{BED_COLORS[row['state']]}\n")

    summary = {
        "parameters": params,
        "state_definitions": {"AA": f"la_frac <= {aa_max}", "AB": f"{aa_max} < la_frac < {bb_min}",
                              "BB": f"la_frac >= {bb_min}"},
        "n_samples": len(samples), "n_orthogroups": len(index["order"]),
        "n_ortholog_pairs": len(index.get("strict", index["pair"])),
        "n_homolog_groups": len(index.get("homolog", set())),
        "n_pav_groups": len(index.get("pav", set())),
        "homology_tier_counts": {
            "ORTHO_1TO1": sum(1 for row in map_rows if row.get("homology_tier") == "ORTHO_1TO1"),
            "HOMOLOG_LINKED": sum(1 for row in map_rows if row.get("homology_tier") == "HOMOLOG_LINKED"),
            "TRUE_PAV": sum(1 for row in map_rows if row.get("homology_tier") == "TRUE_PAV"),
        },
        "parent_a": parent_a, "parent_b": parent_b,
        "n_pav_m82": sum(1 for row in map_rows if row["is_pav"] and row["parent"] == parent_a),
        "n_pav_la0716": sum(1 for row in map_rows if row["is_pav"] and row["parent"] == parent_b),
        "n_pav_parent_a": sum(1 for row in map_rows if row["is_pav"] and row["parent"] == parent_a),
        "n_pav_parent_b": sum(1 for row in map_rows if row["is_pav"] and row["parent"] == parent_b),
        "n_ratio_rows": len(ratio_rows),
        "sly_bridge": {
            "n_orthogroups_with_sly_id": len(sly), "n_sly_ids": len(bridge_order),
            "n_sly_ids_summing_several_orthogroups": sum(1 for sly_id in bridge_order if len(bridge[sly_id]) > 1),
            "sly_indexed_matrix_written": bool(bridge_order),
        },
        "max_abs_column_sum_deviation_from_1e6": drift,
        "samples": summaries,
        "outputs": [name for name in (MATRIX_NAME, MATRIX_SLY_NAME, COUNTS_NAME, COUNTS_SLY_NAME,
                                      COUNTS_M82_NAME, RATIO_NAME, SEGMENTS_NAME, BED_NAME,
                                      SUMMARY_NAME) if (out_dir / name).exists()],
        "allow_missing_transcripts": bool(allow_missing_transcripts),
        "two_pass_denominator_warning": (
            "Pass-2 custom references retain different transcript sets per sample; "
            "per-sample TPM columns normalize to different denominators and are not "
            "directly cross-sample comparable. Use NumReads or common-gene cgCPM for "
            "cross-sample comparisons."
            if allow_missing_transcripts else None),
    }
    with open(out_dir / SUMMARY_NAME, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    log(f"{len(samples)} samples, {len(index['order'])} genes -> {out_dir}")
    return summary


def _is_gzip_file(path: Path) -> bool:
    if Path(path).suffix.lower() == ".gz":
        return True
    try:
        with open(path, "rb") as handle:
            return handle.read(2) == b"\x1f\x8b"
    except OSError:
        return False


def _fastq_handle(path: Path, mode: str):
    """Open plain or gzipped FASTQ in text mode; writing uses .gz to choose gzip."""
    path = Path(path)
    gz = _is_gzip_file(path) if "r" in mode else path.suffix.lower() == ".gz"
    if "t" in mode:
        if gz:
            return gzip.open(path, mode, encoding="utf-8", newline="")
        return open(path, mode, encoding="utf-8", newline="")
    return gzip.open(path, mode) if gz else open(path, mode)


def _iter_fastq(path: Path):
    with _fastq_handle(path, "rt") as handle:
        record_number = 0
        while True:
            header = handle.readline()
            if not header:
                return
            record_number += 1
            seq = handle.readline()
            plus = handle.readline()
            qual = handle.readline()
            if not qual:
                raise QuantError(f"{path}: truncated FASTQ record at record {record_number}")
            yield tuple(line.rstrip("\r\n") for line in (header, seq, plus, qual))


def reservoir_sample_indices(total: int, n_reads: int, seed: int = 42) -> list:
    """Deterministic uniform Algorithm-R sample of ``n_reads`` indices from ``total``."""
    if total < 0 or n_reads < 0:
        raise QuantError("FASTQ record counts must be non-negative")
    if n_reads >= total:
        return list(range(max(0, total)))
    if n_reads == 0:
        return []
    rng = random.Random(int(seed))
    reservoir = list(range(n_reads))
    for index in range(n_reads, total):
        choice = rng.randrange(index + 1)
        if choice < n_reads:
            reservoir[choice] = index
    return sorted(reservoir)


def subsample_fastq_files(input_paths: list, output_paths: list, n_reads: int,
                          seed: int = 42) -> dict:
    """Uniformly subsample one read file or a paired set in lockstep.

    Paired R1/R2 files are read together and the same Algorithm-R reservoir is
    applied to complete records, so mates are always retained together.  Output
    order is the original file order (the reservoir stores indices and sorts
    them before writing); no prefix/head truncation is used.
    """
    if len(input_paths) != len(output_paths):
        raise QuantError("subsample needs one output path per input path")
    if not input_paths:
        raise QuantError("subsample needs at least one input FASTQ")
    if n_reads < 0:
        raise QuantError("--subsample-reads must be non-negative")
    input_paths = [Path(path) for path in input_paths]
    output_paths = [Path(path) for path in output_paths]
    for output in output_paths:
        output.parent.mkdir(parents=True, exist_ok=True)
    rng = random.Random(int(seed))
    reservoir: list = []
    readers = [_iter_fastq(path) for path in input_paths]
    n_records = 0
    while True:
        records = []
        for reader in readers:
            try:
                records.append(next(reader))
            except StopIteration:
                records.append(None)
        if all(record is None for record in records):
            break
        if any(record is None for record in records):
            raise QuantError("subsample: paired FASTQ files have different numbers of records")
        if n_reads and n_records < n_reads:
            reservoir.append((n_records, records))
        elif n_reads:
            choice = rng.randrange(n_records + 1)
            if choice < n_reads:
                reservoir[choice] = (n_records, records)
        n_records += 1
    reservoir.sort(key=lambda item: item[0])
    handles = [_fastq_handle(path, "wt") for path in output_paths]
    try:
        for _index, records in reservoir:
            for handle, record in zip(handles, records):
                handle.write("\n".join(record) + "\n")
    finally:
        for handle in handles:
            handle.close()
    return {
        "n_input_records": n_records,
        "n_output_records": len(reservoir),
        "n_reads_requested": int(n_reads),
        "seed": int(seed),
        "selected_indices": [item[0] for item in reservoir],
        "input_files": [str(path) for path in input_paths],
        "output_files": [str(path) for path in output_paths],
    }


def read_segments(path: Path, sample_id: str | None = None) -> list:
    """Read il_segments.tsv, optionally restricted to one sample."""
    required = ("sample_id", "state", "m82_chr", "m82_start", "m82_end")
    rows = [row for row, _line_no in _table(Path(path), required)
            if row.get("sample_id") and row.get("state") in STATES]
    if sample_id is not None:
        rows = [row for row in rows if row["sample_id"] == str(sample_id)]
    return rows


def _transcript_state(row: dict, segments: list):
    """Largest-overlap segment state for a transcript's M82 interval, or None."""
    chrom = str(row.get("m82_chr", "") or "")
    try:
        start, end = int(row.get("m82_start", "")), int(row.get("m82_end", ""))
    except (TypeError, ValueError):
        return None
    if not chrom:
        return None
    overlaps = []
    for segment in segments:
        if str(segment.get("m82_chr", "")) != chrom:
            continue
        try:
            seg_start, seg_end = int(segment["m82_start"]), int(segment["m82_end"])
        except (TypeError, ValueError):
            continue
        overlap = max(0, min(end, seg_end) - max(start, seg_start) + 1)
        if overlap:
            overlaps.append((overlap, -seg_start, segment["state"]))
    if not overlaps:
        return None
    return max(overlaps)[2]


TWO_PASS_MODES = ("two_pass_b", "strict_pass2")


def _normalise_two_pass_mode(mode: str) -> str:
    value = str(mode or "two_pass_b").strip().lower().replace("-", "_")
    if value in {"two_pass_b", "two_passb", "twopassb", "two_pass_b_default"}:
        return "two_pass_b"
    if value in {"strict", "strict_pass2", "strict_pass_2", "pass2_strict",
                 "two_pass_strict", "strict_drop"}:
        return "strict_pass2"
    raise QuantError(f"unknown two-pass mode {mode!r}; choose two_pass_b or strict_pass2")


def _strict_is_pav(row: dict) -> int:
    value = row.get("is_pav")
    if isinstance(value, bool):
        return int(value)
    if isinstance(value, int):
        if value in (0, 1):
            return value
        raise QuantError(f"{row.get('transcript_id', '?')}: is_pav must be 0 or 1")
    text = ("" if value is None else str(value)).strip()
    if text in {"0", "1"}:
        return int(text)
    raise QuantError(f"{row.get('transcript_id', '?')}: is_pav must be exactly 0 or 1")


def select_transcripts_for_two_pass(map_rows: list, segments: list,
                                   sample_id: str | None = None,
                                   mode: str = "two_pass_b",
                                   parent_a: str = PARENT_M82,
                                   parent_b: str = PARENT_LA) -> set:
    """Genotype-conditioned transcript set for one sample.

    ``two_pass_b`` (recommended default): AA keeps parent-A transcripts only;
    BB keeps parent-B orthologs/PAVs and retains unpaired parent-A PAV rows
    (is_pav=1) so true parent-A genes are not zeroed; AB and unsegmented
    regions keep both parents.  State is always looked up through the
    Parent-A (``m82_chr/start/end``) interval shared by an orthogroup, never
    by parsing Parent-B gene-id prefixes, so cross-chromosome orthologs stay
    in their Parent-A block.

    ``strict_pass2`` is the explicit ablation: AA keeps parent A only, BB
    keeps parent B only, and AB/unsegmented keep both (no Parent-A PAV
    retention in BB).
    """
    mode = _normalise_two_pass_mode(mode)
    parent_a, parent_b = str(parent_a), str(parent_b)
    selected = set()
    sample_segments = segments
    if sample_id is not None:
        sample_segments = [segment for segment in segments
                           if str(segment.get("sample_id", "")) == str(sample_id)]
    for row in map_rows:
        transcript = row["transcript_id"]
        is_pav = _strict_is_pav(row)
        parent = row.get("parent")
        state = _transcript_state(row, sample_segments)
        if state is None or state == "AB":
            selected.add(transcript)
        elif state == "AA":
            if parent == parent_a:
                selected.add(transcript)
        elif state == "BB":
            if parent == parent_b:
                selected.add(transcript)
            elif mode == "two_pass_b" and parent == parent_a and is_pav:
                selected.add(transcript)
    return selected


def _read_pan_fasta(path: Path) -> dict:
    """Read a pan-transcriptome FASTA keyed by its full transcript id.

    Unlike the builder's gene-CDS reader, transcript headers contain '|', so
    this local reader deliberately does not apply the builder's gene-id check.
    """
    records, header, chunks = {}, None, []
    with open(path, encoding="utf-8-sig") as handle:
        for line_number, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records[header] = "".join(chunks)
                header = line[1:].strip().split()[0] if line[1:].strip() else ""
                if not header:
                    raise QuantError(f"{path} line {line_number}: empty FASTA header")
                chunks = []
            elif header is None:
                raise QuantError(f"{path} line {line_number}: sequence before first header")
            else:
                chunks.append("".join(line.split()))
    if header is not None:
        records[header] = "".join(chunks)
    if not records:
        raise QuantError(f"{path}: no FASTA records")
    return records


def crop_two_pass_reference(pan_fasta: Path, map_path: Path, segments_path: Path,
                            sample_id: str, out_fasta: Path,
                            out_map: Path | None = None,
                            mode: str = "two_pass_b",
                            parent_a: str = PARENT_M82,
                            parent_b: str = PARENT_LA) -> dict:
    """Write one sample's genotype-matched FASTA (and optionally cropped map)."""
    mode = _normalise_two_pass_mode(mode)
    map_rows = read_map(Path(map_path))
    segments = read_segments(Path(segments_path), sample_id)
    selected = select_transcripts_for_two_pass(
        map_rows, segments, sample_id, mode=mode,
        parent_a=parent_a, parent_b=parent_b)
    fasta_records = _read_pan_fasta(Path(pan_fasta))
    out_fasta = Path(out_fasta)
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    chosen_rows = []
    with open(out_fasta, "w", encoding="utf-8", newline="\n") as handle:
        for row in map_rows:
            transcript = row["transcript_id"]
            if transcript not in selected:
                continue
            if transcript not in fasta_records:
                raise QuantError(f"{pan_fasta}: missing transcript {transcript} selected for {sample_id}")
            sequence = fasta_records[transcript]
            handle.write(f">{transcript}\n")
            for start in range(0, len(sequence), 60):
                handle.write(sequence[start:start + 60] + "\n")
            chosen_rows.append(row)
    if out_map is not None:
        out_map = Path(out_map)
        out_map.parent.mkdir(parents=True, exist_ok=True)
        fieldnames = list(map_rows[0].keys()) if map_rows else []
        with open(out_map, "w", encoding="utf-8", newline="\n") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t",
                                    lineterminator="\n", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(chosen_rows)
    ref_length_bp = sum(len(fasta_records[row["transcript_id"]]) for row in chosen_rows)
    removed = len(map_rows) - len(chosen_rows)
    return {
        "sample_id": sample_id,
        "mode": mode,
        "parent_a": parent_a,
        "parent_b": parent_b,
        "n_segments": len(segments),
        "n_transcripts_selected": len(selected),
        "n_transcripts_total": len(map_rows),
        "n_kept_transcripts": len(chosen_rows),
        "n_removed_transcripts": removed,
        "ref_length_bp": ref_length_bp,
        "total_reference_length_bp": sum(len(seq) for seq in fasta_records.values()),
        "n_m82_selected": sum(1 for row in chosen_rows if row["parent"] == parent_a),
        "n_la0716_selected": sum(1 for row in chosen_rows if row["parent"] == parent_b),
        "n_parent_a_selected": sum(1 for row in chosen_rows if row["parent"] == parent_a),
        "n_parent_b_selected": sum(1 for row in chosen_rows if row["parent"] == parent_b),
        "denominator_warning": (
            "Pass-2 custom references retain different transcript sets per sample; "
            "per-sample TPM columns then sum to 1e6 over different denominators. "
            "Do not compare Pass-2 TPM across samples directly; use NumReads or "
            "common-gene cgCPM for cross-sample comparability."),
        "out_fasta": str(out_fasta),
        "out_map": str(out_map) if out_map is not None else None,
    }


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv and argv[0] == "subsample":
        parser = argparse.ArgumentParser(
            prog="parse_il_pan_quant.py subsample",
            description="Uniform Algorithm-R FASTQ subsampling (paired-end safe).")
        parser.add_argument("--r1", required=True, type=Path)
        parser.add_argument("--r2", type=Path)
        parser.add_argument("--out-r1", required=True, type=Path)
        parser.add_argument("--out-r2", type=Path)
        parser.add_argument("--reads", required=True, type=int)
        parser.add_argument("--seed", type=int, default=42)
        args = parser.parse_args(argv[1:])
        if bool(args.r2) != bool(args.out_r2):
            print("ERROR: --r2 and --out-r2 must be given together", file=sys.stderr)
            return 2
        inputs = [args.r1] + ([args.r2] if args.r2 else [])
        outputs = [args.out_r1] + ([args.out_r2] if args.out_r2 else [])
        try:
            result = subsample_fastq_files(inputs, outputs, args.reads, args.seed)
        except (QuantError, OSError, ValueError) as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 2
        summary = {key: value for key, value in result.items() if key != "selected_indices"}
        print(json.dumps(summary))
        return 0
    if argv and argv[0] == "two-pass-crop":
        parser = argparse.ArgumentParser(
            prog="parse_il_pan_quant.py two-pass-crop",
            description="Crop a genotype-matched pan-transcriptome for one sample.")
        parser.add_argument("--pan-fasta", required=True, type=Path)
        parser.add_argument("--map", required=True, type=Path)
        parser.add_argument("--segments", required=True, type=Path)
        parser.add_argument("--sample-id", required=True)
        parser.add_argument("--out-fasta", required=True, type=Path)
        parser.add_argument("--out-map", type=Path)
        parser.add_argument("--two-pass-mode", "--pass2-mode", dest="mode",
                            default="two_pass_b",
                            choices=list(TWO_PASS_MODES),
                            help="two_pass_b (default; retain parent-A PAVs in BB) "
                                 "or strict_pass2 (strict drop ablation)")
        parser.add_argument("--strict-pass2", dest="strict_pass2", action="store_true",
                            help="shorthand for --two-pass-mode strict_pass2")
        parser.add_argument("--parent-a", default=PARENT_M82,
                            help="label of the Parent-A/m82 side (default M82)")
        parser.add_argument("--parent-b", default=PARENT_LA,
                            help="label of the Parent-B/la side (default LA0716)")
        args = parser.parse_args(argv[1:])
        mode = "strict_pass2" if args.strict_pass2 else args.mode
        try:
            result = crop_two_pass_reference(args.pan_fasta, args.map, args.segments,
                                             args.sample_id, args.out_fasta, args.out_map,
                                             mode=mode, parent_a=args.parent_a,
                                             parent_b=args.parent_b)
        except (QuantError, OSError, builder.BuildError, ValueError) as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 2
        print(json.dumps(result))
        return 0
    if argv and argv[0] == "strandedness":
        parser = argparse.ArgumentParser(
            prog="parse_il_pan_quant.py strandedness",
            description="Report the library type salmon detected for one output directory.")
        parser.add_argument("--quant-dir", required=True, type=Path)
        args = parser.parse_args(argv[1:])
        try:
            print(json.dumps(check_strandedness(args.quant_dir)))
        except (QuantError, OSError, ValueError) as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 2
        return 0

    parser = argparse.ArgumentParser(
        description="Unified TPM, allelic ratios and AA/AB/BB segments from salmon output.")
    parser.add_argument("--samplesheet", required=True, type=Path,
                        help="CSV with sample_id,quant_sf_path,group,replicate")
    parser.add_argument("--map", required=True, type=Path, help="pantranscriptome_index_map.tsv")
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--min-reads", type=int, default=10,
                        help="M82 + LA0716 reads an ortholog needs to enter the ratio table (default 10)")
    parser.add_argument("--min-genes", type=int, default=5,
                        help="callable genes a segment needs (default 5)")
    parser.add_argument("--aa-max", type=float, default=0.15, help="la_frac up to which a gene is AA")
    parser.add_argument("--bb-min", type=float, default=0.85, help="la_frac from which a gene is BB")
    parser.add_argument("--switch-rate", type=float, default=0.01,
                        help="prior probability that a gene starts a new segment")
    parser.add_argument("--emission-error", type=float, default=0.05,
                        help="prior probability that a gene's call contradicts its segment")
    parser.add_argument("--allow-missing-transcripts", action="store_true",
                        help="allow a sample's quant.sf to omit transcripts (two-pass references); omitted alleles count as zero")
    parser.add_argument("--parent-a", default=PARENT_M82,
                        help="label of the Parent-A/m82 side (default M82; e.g. Nipponbare)")
    parser.add_argument("--parent-b", default=PARENT_LA,
                        help="label of the Parent-B/la side (default LA0716; e.g. 93-11)")
    args = parser.parse_args(argv)
    try:
        run(args.samplesheet, args.map, args.out_dir, min_reads=args.min_reads, min_genes=args.min_genes,
            aa_max=args.aa_max, bb_min=args.bb_min, switch_rate=args.switch_rate,
            emission_error=args.emission_error,
            allow_missing_transcripts=args.allow_missing_transcripts,
            parent_a=args.parent_a, parent_b=args.parent_b)
    except (QuantError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
