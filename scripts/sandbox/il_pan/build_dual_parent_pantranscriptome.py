#!/usr/bin/env python
"""Build the M82 x LA0716 dual-parent pan-transcriptome and its index map.

Both parents go into one CDS fasta, so every library is quantified against the same
reference and neither parent is "the reference".  A 1:1 ortholog pair becomes two
transcripts that share an orthogroup id::

    >OG00001|M82|<m82_id>
    >OG00001|LA0716|<la_id>

and a gene without a partner keeps a presence/absence id of its own::

    >PAV_M82_0001|M82|<m82_id>
    >PAV_LA_0001|LA0716|<la_id>

``parse_il_pan_quant.py`` later sums the two alleles of an orthogroup into one
gene-level value, so every gene is counted exactly once.

Inputs
------
--m82-cds, --la-cds  nucleotide fasta, one record per gene.  The gene id is the first
                     whitespace-delimited word of the header, or the first capture
                     group of --id-regex.
--ortho              tab-separated table with the columns m82_id, la_id, chr, start,
                     end, tier (HIGH or MEDIUM).  chr/start/end are the M82
                     coordinates of the pair.  A row whose la_id is empty only gives
                     an M82-only gene its coordinates.
--sly-map            optional table with the columns m82_id, sly_id: the bridge from
                     the M82 T2T gene id to the ITAG / Solyc id.

Outputs, written to --out-dir
-----------------------------
m82_la0716_pantranscriptome.fa        the merged CDS fasta
pantranscriptome_index_map.tsv        one row per fasta record
pantranscriptome_build_summary.json   counts, parameters and output checksums

The build stops on a duplicate gene id, an id containing '|', a gene named in two
ortholog rows, a CDS shorter than --min-cds-bp, and an ortholog row naming a gene
that is not usable (absent from its fasta).  --skip-missing and --drop-short make
the last case a conversion: the allele that is usable is kept as a
presence/absence gene.  Orthogroup ids follow the M82 coordinates, so the same
inputs always give the same ids; presence/absence ids follow fasta order.

Standard library only.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from pathlib import Path

PARENT_M82, PARENT_LA = "M82", "LA0716"
DEFAULT_TIERS = ("HIGH", "MEDIUM")
IUPAC = set("ACGTNRYKMSWBDHV")
FASTA_NAME = "m82_la0716_pantranscriptome.fa"
MAP_NAME = "pantranscriptome_index_map.tsv"
SUMMARY_NAME = "pantranscriptome_build_summary.json"
MAP_COLUMNS = (
    "transcript_id", "orthogroup_id", "parent", "gene_id", "sly_id", "m82_chr", "m82_start",
    "m82_end", "is_pav", "tier", "length_bp", "allele_resolvable", "duplicate_sequence",
)


class BuildError(Exception):
    """An input problem that has to be fixed before an index is built."""


def natural_key(text: str) -> tuple:
    """Sort key that orders chr2 before chr10 and still compares unrelated names."""
    return tuple((0, int(part), "") if part.isdigit() else (1, 0, part)
                 for part in re.split(r"(\d+)", text)) + ((1, 0, text),)


def _check_gene_id(gene_id: str, where: str) -> None:
    if not gene_id:
        raise BuildError(f"{where}: empty gene id")
    if "|" in gene_id:
        raise BuildError(
            f"{where}: gene id '{gene_id}' contains '|', which separates fields in the "
            "pan-transcriptome header; pick the id part with --id-regex")


def read_fasta(path: Path, id_regex: str = r"^(\S+)") -> list:
    """(gene_id, sequence) of every record in file order; the sequence is upper case."""
    try:
        pattern = re.compile(id_regex)
    except re.error as exc:
        raise BuildError(f"--id-regex is not a valid regular expression: {exc}") from None
    records, seen = [], {}
    state = {"header": None, "chunks": [], "line": 0}

    def store() -> None:
        header = state["header"]
        if header is None:
            return
        match = pattern.match(header)
        if not match:
            raise BuildError(f"{path.name} line {state['line']}: no gene id in '>{header[:60]}'")
        gene_id = match.group(1) if pattern.groups else match.group(0)
        where = f"{path.name}: {gene_id}"
        _check_gene_id(gene_id, where)
        if gene_id in seen:
            raise BuildError(f"{where}: duplicate gene id (lines {seen[gene_id]} and {state['line']})")
        seen[gene_id] = state["line"]
        seq = "".join(state["chunks"]).upper()
        if not seq:
            raise BuildError(f"{where}: empty sequence")
        odd = set(seq) - IUPAC
        if odd:
            raise BuildError(f"{where}: {sorted(odd)} are not nucleotide codes")
        records.append((gene_id, seq))

    with open(path, encoding="utf-8-sig") as handle:
        for line_no, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                store()
                state.update(header=line[1:].strip(), chunks=[], line=line_no)
            elif state["header"] is None:
                raise BuildError(f"{path.name} line {line_no}: sequence before the first header")
            else:
                state["chunks"].append("".join(line.split()))
    store()
    if not records:
        raise BuildError(f"{path.name}: no fasta records")
    return records


def read_table(path: Path, required: tuple) -> list:
    """Rows of a tab-separated table; column names are matched ignoring case and blanks."""
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        names = [(name or "").strip().lower() for name in (reader.fieldnames or [])]
        missing = [column for column in required if column not in names]
        if missing:
            raise BuildError(f"{path.name}: missing column(s) {missing}")
        return [{(key or "").strip().lower(): (value or "").strip() for key, value in row.items()}
                for row in reader if any((value or "").strip() for value in row.values())]


def _coordinates(chrom: str, start: str, end: str, where: str):
    """(chr, start, end) as 1-based closed coordinates, or None when the row has none."""
    if not (chrom or start or end):
        return None
    if not (chrom and start and end):
        raise BuildError(f"{where}: chr, start and end must be given together")
    try:
        first, last = int(start), int(end)
    except ValueError:
        raise BuildError(f"{where}: start and end must be integers") from None
    if first < 1 or last < first:
        raise BuildError(f"{where}: need 1 <= start <= end, got {first}-{last}")
    return chrom, first, last


def _wrap(seq: str, width: int) -> str:
    return "\n".join(seq[pos:pos + width] for pos in range(0, len(seq), width))


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def build(m82_cds: Path, la_cds: Path, ortho: Path, out_dir: Path, sly_map: Path = None,
          tiers: tuple = DEFAULT_TIERS, min_cds_bp: int = 90, id_regex: str = r"^(\S+)",
          skip_missing: bool = False, drop_short: bool = False, line_width: int = 60,
          log=print) -> dict:
    """Write the fasta, the map and the summary; return the summary dict."""
    if min_cds_bp < 1:
        raise BuildError("--min-cds-bp must be positive")
    if not tiers:
        raise BuildError("at least one tier is needed")
    m82_records, la_records = read_fasta(m82_cds, id_regex), read_fasta(la_cds, id_regex)
    m82_seq, la_seq = dict(m82_records), dict(la_records)
    short = {gene_id for gene_id, seq in m82_records + la_records if len(seq) < min_cds_bp}
    if short and not drop_short:
        shown = ", ".join(sorted(short)[:10]) + (" ..." if len(short) > 10 else "")
        raise BuildError(f"{len(short)} CDS shorter than {min_cds_bp} bp ({shown}); "
                         "fix the annotation or use --drop-short")

    sly = {}
    if sly_map is not None:
        for row in read_table(sly_map, ("m82_id", "sly_id")):
            gene_id, sly_id = row["m82_id"], row["sly_id"]
            if gene_id in sly and sly[gene_id] != sly_id:
                raise BuildError(f"{sly_map.name}: {gene_id} maps to both {sly[gene_id]} and {sly_id}")
            sly[gene_id] = sly_id

    lenient = skip_missing or drop_short
    pairs, m82_coords, pair_m82, pair_la = [], {}, {}, {}
    skipped_tier, no_coords, reduced = {}, 0, 0
    columns = ("m82_id", "la_id", "chr", "start", "end", "tier")
    for line_no, row in enumerate(read_table(ortho, columns), 2):
        where = f"{ortho.name} line {line_no}"
        m82_id, la_id, tier = row["m82_id"], row["la_id"], row["tier"].upper()
        coords = _coordinates(row["chr"], row["start"], row["end"], where)
        _check_gene_id(m82_id, where)
        m82_ok = m82_id in m82_seq and m82_id not in short
        if not la_id:                                   # coordinates for an M82-only gene
            if not m82_ok and m82_id not in short:
                if not lenient:
                    raise BuildError(f"{where}: {m82_id} is not in the M82 fasta; use --skip-missing")
            elif m82_ok:
                m82_coords[m82_id] = coords
            continue
        _check_gene_id(la_id, where)
        if tier not in tiers:
            skipped_tier[tier] = skipped_tier.get(tier, 0) + 1
            continue
        if m82_id in pair_m82 or la_id in pair_la:
            raise BuildError(f"{where}: {m82_id} or {la_id} is already in another pair; orthology must be 1:1")
        la_ok = la_id in la_seq and la_id not in short
        if not (m82_ok and la_ok):
            if not lenient:
                absent = m82_id if m82_id not in m82_seq else (la_id if la_id not in la_seq else "")
                if not absent:
                    raise BuildError(f"{where}: an allele of {m82_id} / {la_id} is shorter than "
                                     f"{min_cds_bp} bp; use --drop-short to keep the usable allele")
                raise BuildError(f"{where}: {absent} is not in its fasta; use --skip-missing to keep the other allele")
            reduced += 1
            if m82_ok:
                m82_coords[m82_id] = coords
            continue
        pair_m82[m82_id], pair_la[la_id] = True, True
        if coords is None:
            no_coords += 1
        pairs.append({"m82_id": m82_id, "la_id": la_id, "tier": tier, "coords": coords})

    def pair_order(pair: dict) -> tuple:
        chrom, start, end = pair["coords"] or ("", 0, 0)
        return (pair["coords"] is None, natural_key(chrom), start, end, pair["m82_id"])

    pairs.sort(key=pair_order)
    pav_m82 = [(gene_id, m82_coords.get(gene_id)) for gene_id, _seq in m82_records
               if gene_id not in pair_m82 and gene_id not in short]
    pav_la = [gene_id for gene_id, _seq in la_records if gene_id not in pair_la and gene_id not in short]

    # every transcript: (orthogroup_id, parent, gene_id, tier, is_pav, coords, sequence)
    transcripts = []
    for number, pair in enumerate(pairs, 1):
        og, coords = f"OG{number:05d}", pair["coords"] or ("", "", "")
        transcripts.append((og, PARENT_M82, pair["m82_id"], pair["tier"], 0, coords, m82_seq[pair["m82_id"]]))
        transcripts.append((og, PARENT_LA, pair["la_id"], pair["tier"], 0, coords, la_seq[pair["la_id"]]))
    for number, (gene_id, coords) in enumerate(pav_m82, 1):
        transcripts.append((f"PAV_M82_{number:04d}", PARENT_M82, gene_id, "", 1, coords or ("", "", ""),
                            m82_seq[gene_id]))
    for number, gene_id in enumerate(pav_la, 1):
        transcripts.append((f"PAV_LA_{number:04d}", PARENT_LA, gene_id, "", 1, ("", "", ""), la_seq[gene_id]))

    fingerprint = {gene_id: hashlib.md5(seq.encode()).hexdigest() for gene_id, seq in m82_records + la_records}
    copies = {}
    for _og, _parent, gene_id, *_rest in transcripts:
        copies[fingerprint[gene_id]] = copies.get(fingerprint[gene_id], 0) + 1
    partner = {pair["m82_id"]: la_seq[pair["la_id"]] for pair in pairs}
    partner.update({pair["la_id"]: m82_seq[pair["m82_id"]] for pair in pairs})

    rows = []
    for og, parent, gene_id, tier, is_pav, (chrom, start, end), seq in transcripts:
        own, repeated = fingerprint[gene_id], copies[fingerprint[gene_id]] > 1
        if is_pav:
            resolvable = ""
        else:
            # salmon cannot tell identical CDS apart: every sample would look heterozygous
            resolvable = int(hashlib.md5(partner[gene_id].encode()).hexdigest() != own and not repeated)
        rows.append({
            "transcript_id": f"{og}|{parent}|{gene_id}", "orthogroup_id": og, "parent": parent,
            "gene_id": gene_id, "sly_id": sly.get(gene_id, "") if parent == PARENT_M82 else "",
            "m82_chr": chrom, "m82_start": start, "m82_end": end, "is_pav": is_pav, "tier": tier,
            "length_bp": len(seq), "allele_resolvable": resolvable, "duplicate_sequence": int(repeated),
        })

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    fasta_path, map_path = out_dir / FASTA_NAME, out_dir / MAP_NAME
    with open(fasta_path, "w", encoding="utf-8", newline="\n") as handle:
        for row, transcript in zip(rows, transcripts):
            handle.write(f">{row['transcript_id']}\n{_wrap(transcript[6], line_width)}\n")
    with open(map_path, "w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(handle, fieldnames=MAP_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    summary = {
        "m82_genes": len(m82_records), "la0716_genes": len(la_records),
        "orthogroup_pairs": len(pairs),
        "pairs_by_tier": {tier: sum(1 for pair in pairs if pair["tier"] == tier) for tier in sorted(tiers)},
        "m82_pav": len(pav_m82), "la0716_pav": len(pav_la),
        "transcripts_in_index": len(rows), "genes_in_index": len(pairs) + len(pav_m82) + len(pav_la),
        "pairs_without_coordinates": no_coords,
        "pairs_unresolvable_for_allelic_ratio": len({row["orthogroup_id"] for row in rows
                                                     if row["allele_resolvable"] == 0}),
        "transcripts_with_duplicated_sequence": sum(row["duplicate_sequence"] for row in rows),
        "pav_m82_with_coordinates": sum(1 for _gene_id, coords in pav_m82 if coords),
        "m82_genes_with_sly_id": sum(bool(row["sly_id"]) for row in rows),
        "lengths_not_multiple_of_three": sum(1 for _gene_id, seq in m82_records + la_records if len(seq) % 3),
        "pairs_skipped_by_tier": skipped_tier, "pairs_reduced_to_pav": reduced,
        "cds_below_min_length": len(short),
        "parameters": {"tiers": list(tiers), "min_cds_bp": min_cds_bp, "id_regex": id_regex,
                       "skip_missing": skip_missing, "drop_short": drop_short},
        "inputs": {"m82_cds": Path(m82_cds).name, "la_cds": Path(la_cds).name, "ortho": Path(ortho).name,
                   "sly_map": Path(sly_map).name if sly_map is not None else ""},
        "outputs": {"fasta": {"path": FASTA_NAME, "sha256": _sha256(fasta_path)},
                    "map": {"path": MAP_NAME, "sha256": _sha256(map_path)}},
    }
    with open(out_dir / SUMMARY_NAME, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")

    if no_coords:
        log(f"WARNING: {no_coords} ortholog pairs have no M82 coordinates; they stay out of segment calling")
    if summary["transcripts_with_duplicated_sequence"]:
        log(f"WARNING: {summary['transcripts_with_duplicated_sequence']} transcripts share their exact CDS with "
            "another transcript; those orthologs are not used for allelic ratios")
    log(f"{len(pairs)} 1:1 ortholog pairs ({', '.join(f'{k} {v}' for k, v in summary['pairs_by_tier'].items())}), "
        f"{len(pav_m82)} M82-only and {len(pav_la)} LA0716-only genes -> {len(rows)} transcripts in {fasta_path.name}")
    return summary


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Build the M82 x LA0716 dual-parent pan-transcriptome.")
    parser.add_argument("--m82-cds", required=True, type=Path, help="CDS fasta of M82")
    parser.add_argument("--la-cds", required=True, type=Path, help="CDS fasta of LA0716")
    parser.add_argument("--ortho", required=True, type=Path,
                        help="table with m82_id, la_id, chr, start, end, tier")
    parser.add_argument("--sly-map", type=Path, help="table with m82_id, sly_id (M82 T2T -> Solyc)")
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--tiers", default=",".join(DEFAULT_TIERS),
                        help="ortholog tiers treated as 1:1 pairs (default HIGH,MEDIUM)")
    parser.add_argument("--min-cds-bp", type=int, default=90, help="shortest CDS kept (default 90)")
    parser.add_argument("--id-regex", default=r"^(\S+)", help="how to read the gene id from a fasta header")
    parser.add_argument("--skip-missing", action="store_true",
                        help="keep the usable allele of a pair as a presence/absence gene")
    parser.add_argument("--drop-short", action="store_true",
                        help="drop CDS below --min-cds-bp instead of stopping (same conversion as --skip-missing)")
    parser.add_argument("--line-width", type=int, default=60)
    args = parser.parse_args(argv)
    try:
        build(args.m82_cds, args.la_cds, args.ortho, args.out_dir, sly_map=args.sly_map,
              tiers=tuple(tier.strip().upper() for tier in args.tiers.split(",") if tier.strip()),
              min_cds_bp=args.min_cds_bp, id_regex=args.id_regex, skip_missing=args.skip_missing,
              drop_short=args.drop_short, line_width=args.line_width)
    except (BuildError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
