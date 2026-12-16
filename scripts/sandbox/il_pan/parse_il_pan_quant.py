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
import json
import math
import re
import sys
from pathlib import Path

PARENT_M82, PARENT_LA = "M82", "LA0716"
STATES = ("AA", "AB", "BB")
BED_COLORS = {"AA": "150,150,150", "AB": "230,159,0", "BB": "86,180,233"}
SAMPLE_COLUMNS = ("sample_id", "quant_sf_path", "group", "replicate")
MAP_COLUMNS = ("transcript_id", "orthogroup_id", "parent", "gene_id", "sly_id", "m82_chr",
               "m82_start", "m82_end", "is_pav")
MATRIX_NAME = "il_unified_gene_tpm.tsv"
MATRIX_SLY_NAME = "il_unified_gene_tpm_sly_indexed.tsv"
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
        try:
            row["is_pav"] = int(row["is_pav"] or 0)
            resolvable = int(row.get("allele_resolvable") or 0) if has_resolvable else 1
        except ValueError:
            raise QuantError(f"{path.name}: is_pav and allele_resolvable must be 0 or 1 "
                             f"({row['transcript_id']})") from None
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


def _pan_index(map_rows: list) -> dict:
    """Orthogroups in map order, both alleles of each pair, and transcript name -> orthogroup."""
    order, pair, pav, by_name = [], {}, set(), {}
    for row in map_rows:
        orthogroup = row["orthogroup_id"]
        by_name[row["transcript_id"]] = orthogroup
        if row["is_pav"]:
            fresh = orthogroup not in pav and orthogroup not in pair
            pav.add(orthogroup)
        else:
            fresh = orthogroup not in pair and orthogroup not in pav
            pair.setdefault(orthogroup, {})[row["parent"]] = row
        if fresh:
            order.append(orthogroup)
    broken = [orthogroup for orthogroup, alleles in pair.items() if set(alleles) != {PARENT_M82, PARENT_LA}]
    if broken:
        raise QuantError(f"the index map has {len(broken)} orthogroup(s) without exactly one M82 and one "
                         f"LA0716 allele, e.g. {broken[:3]}")
    if pav & set(pair):
        raise QuantError("the index map uses one orthogroup id for both a pair and a presence/absence gene")
    return {"order": order, "pair": pair, "by_name": by_name, "names": set(by_name)}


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


def quantify_sample(sample: dict, index: dict, min_reads: int) -> tuple:
    """(orthogroup TPM, orthogroup reads, allelic-ratio rows) of one sample."""
    try:
        quant = read_quant_sf(Path(sample["quant_sf_path"]))
    except OSError as exc:
        raise QuantError(f"{sample['sample_id']}: cannot read {sample['quant_sf_path']} "
                         f"({exc.strerror or exc})") from None
    except ValueError as exc:
        raise QuantError(f"{sample['sample_id']}: {exc}") from None
    expected = index["names"]
    if set(quant) != expected:
        unknown, absent = sorted(set(quant) - expected), sorted(expected - set(quant))
        raise QuantError(
            f"{sample['sample_id']}: quant.sf does not match the index map ({len(unknown)} unknown and "
            f"{len(absent)} missing transcripts, e.g. {unknown[:2]} {absent[:2]}); was it quantified against "
            "this pan-transcriptome?")
    tpm = {orthogroup: 0.0 for orthogroup in index["order"]}
    reads = dict(tpm)
    for name, (value, count) in quant.items():
        orthogroup = index["by_name"][name]
        tpm[orthogroup] += value
        reads[orthogroup] += count
    ratios = []
    for orthogroup, alleles in index["pair"].items():
        m82, la = alleles[PARENT_M82], alleles[PARENT_LA]
        m82_reads = quant[m82["transcript_id"]][1]
        la_reads = quant[la["transcript_id"]][1]
        total = m82_reads + la_reads
        if total < min_reads:
            continue
        ratios.append({
            "sample_id": sample["sample_id"], "group": sample["group"], "replicate": sample["replicate"],
            "orthogroup_id": orthogroup, "m82_gene_id": m82["gene_id"], "la_gene_id": la["gene_id"],
            "sly_id": m82["sly_id"], "m82_chr": m82["m82_chr"], "m82_start": m82["m82_start"],
            "m82_end": m82["m82_end"], "m82_reads": m82_reads, "la_reads": la_reads, "total_reads": total,
            "la_frac": la_reads / total,
            "segment_callable": int(bool(m82["m82_chr"]) and bool(m82["allele_resolvable"])),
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


def run(samplesheet: Path, map_path: Path, out_dir: Path, min_reads: int = 10, min_genes: int = 5,
        aa_max: float = 0.15, bb_min: float = 0.85, switch_rate: float = 0.01,
        emission_error: float = 0.05, log=print) -> dict:
    """Write every output named in the module docstring into out_dir; return the summary.

    Every sample is read and checked before anything is written, so a bad samplesheet
    leaves no partial results behind.
    """
    params = {"min_reads": min_reads, "min_genes": min_genes, "aa_max": aa_max, "bb_min": bb_min,
              "switch_rate": switch_rate, "emission_error": emission_error}
    _check_params(params)
    map_rows = read_map(map_path)
    index = _pan_index(map_rows)
    samples = read_samplesheet(samplesheet)

    columns, ratio_rows, segment_rows, summaries = [], [], [], {}
    for sample in samples:
        tpm, reads, ratios = quantify_sample(sample, index, min_reads)
        summary, segments = summarize_sample(sample, ratios, params)
        summary["n_orthogroups_with_reads"] = sum(1 for count in reads.values() if count > 0)
        summaries[sample["sample_id"]] = summary
        columns.append(tpm)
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
    drift = _write_matrix(out_dir / MATRIX_NAME, "orthogroup_id\tsly_id\t" + sample_ids,
                          [f"{orthogroup}\t{sly.get(orthogroup, '')}" for orthogroup in index["order"]],
                          index["order"], columns)
    if bridge_order:
        bridged = [{sly_id: sum(column[orthogroup] for orthogroup in bridge[sly_id])
                    for sly_id in bridge_order} for column in columns]
        _write_matrix(out_dir / MATRIX_SLY_NAME, "gene_id\t" + sample_ids, bridge_order, bridge_order, bridged)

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
        "n_ortholog_pairs": len(index["pair"]),
        "n_pav_m82": sum(1 for row in map_rows if row["is_pav"] and row["parent"] == PARENT_M82),
        "n_pav_la0716": sum(1 for row in map_rows if row["is_pav"] and row["parent"] == PARENT_LA),
        "n_ratio_rows": len(ratio_rows),
        "sly_bridge": {
            "n_orthogroups_with_sly_id": len(sly), "n_sly_ids": len(bridge_order),
            "n_sly_ids_summing_several_orthogroups": sum(1 for sly_id in bridge_order if len(bridge[sly_id]) > 1),
            "sly_indexed_matrix_written": bool(bridge_order),
        },
        "max_abs_column_sum_deviation_from_1e6": drift,
        "samples": summaries,
        "outputs": [name for name in (MATRIX_NAME, MATRIX_SLY_NAME, RATIO_NAME, SEGMENTS_NAME, BED_NAME,
                                      SUMMARY_NAME) if (out_dir / name).exists()],
    }
    with open(out_dir / SUMMARY_NAME, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    log(f"{len(samples)} samples, {len(index['order'])} genes -> {out_dir}")
    return summary


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else list(argv)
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
    args = parser.parse_args(argv)
    try:
        run(args.samplesheet, args.map, args.out_dir, min_reads=args.min_reads, min_genes=args.min_genes,
            aa_max=args.aa_max, bb_min=args.bb_min, switch_rate=args.switch_rate,
            emission_error=args.emission_error)
    except (QuantError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
