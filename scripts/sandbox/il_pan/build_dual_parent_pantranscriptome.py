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

An optional ``--homolog-links`` table promotes non-1:1 homology hits into a
three-tier grouping.  Strict 1:1 RBH pairs are ``ORTHO_1TO1`` and remain usable
for allelic-ratio breakpoints; genes linked only by a homolog hit are
``HOMOLOG_LINKED`` and share one orthogroup id with their M82 partner (reads are
summed, but the group is not used for breakpoints); genes in neither input are
the true presence/absence genes (``TRUE_PAV``).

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
--homolog-links      optional table with the columns la_id, m82_id, ident, cov:
                     non-1:1 homology hits (ident/cov are recorded but not
                     thresholded here).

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
ORTHO_TIER = "ORTHO_1TO1"
HOMOLOG_TIER = "HOMOLOG_LINKED"
TRUE_PAV_TIER = "TRUE_PAV"
IUPAC = set("ACGTNRYKMSWBDHV")
FASTA_NAME = "m82_la0716_pantranscriptome.fa"
MAP_NAME = "pantranscriptome_index_map.tsv"
SUMMARY_NAME = "pantranscriptome_build_summary.json"
MAP_COLUMNS = (
    "transcript_id", "orthogroup_id", "parent", "gene_id", "sly_id", "m82_chr", "m82_start",
    "m82_end", "is_pav", "tier", "length_bp", "allele_resolvable", "duplicate_sequence",
    "homology_tier",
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
          log=print, homolog_links: Path = None,
          parent_a: str = PARENT_M82, parent_b: str = PARENT_LA) -> dict:
    """Write the fasta, the map and the summary; return the summary dict."""
    parent_a, parent_b = str(parent_a).strip(), str(parent_b).strip()
    for flag, value in (("--parent-a", parent_a), ("--parent-b", parent_b)):
        if not value or "|" in value or any(char.isspace() for char in value):
            raise BuildError(f"{flag} must be a non-empty label without whitespace or '|'")
    if parent_a == parent_b:
        raise BuildError("--parent-a and --parent-b must be different labels")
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
    for number, pair in enumerate(pairs, 1):
        pair["og"] = f"OG{number:05d}"
    strict_by_m82 = {pair["m82_id"]: pair for pair in pairs}
    strict_by_la = {pair["la_id"]: pair for pair in pairs}

    # Tier-2 homology links.  The table is intentionally NOT a second 1:1 RBH
    # table: several LA0716 paralogs may share one M82 orthogroup, while a
    # single LA0716 gene is not allowed to point at two M82 genes (that would
    # make its orthogroup id ambiguous).  Links that repeat a strict 1:1 pair
    # are ignored; strict pairs keep their original OG numbers.
    homolog_links = Path(homolog_links) if homolog_links is not None else None
    link_by_m82: dict[str, list[str]] = {}
    link_la_to_m82: dict[str, str] = {}
    links_read = 0
    links_skipped_missing = 0
    links_redundant = 0
    if homolog_links is not None:
        for line_no, row in enumerate(read_table(homolog_links, ("la_id", "m82_id")), 2):
            where = f"{homolog_links.name} line {line_no}"
            m82_id, la_id = row["m82_id"], row["la_id"]
            _check_gene_id(m82_id, where)
            _check_gene_id(la_id, where)
            links_read += 1
            m82_ok = m82_id in m82_seq and m82_id not in short
            la_ok = la_id in la_seq and la_id not in short
            if not (m82_ok and la_ok):
                if not lenient:
                    absent = m82_id if m82_id not in m82_seq else (la_id if la_id not in la_seq else "")
                    if not absent:
                        raise BuildError(
                            f"{where}: an allele of {m82_id} / {la_id} is shorter than "
                            f"{min_cds_bp} bp; use --drop-short to skip this homolog link")
                    raise BuildError(
                        f"{where}: {absent} is not in its fasta; use --skip-missing to skip this homolog link")
                links_skipped_missing += 1
                continue
            if la_id in strict_by_la:
                if strict_by_la[la_id]["m82_id"] == m82_id:
                    links_redundant += 1
                    continue
                raise BuildError(
                    f"{where}: {la_id} is already the LA0716 allele of the 1:1 pair with "
                    f"{strict_by_la[la_id]['m82_id']} and cannot also link to {m82_id}")
            prior_m82 = link_la_to_m82.get(la_id)
            if prior_m82 is not None:
                if prior_m82 != m82_id:
                    raise BuildError(
                        f"{where}: {la_id} is linked to both {prior_m82} and {m82_id}; "
                        "a homolog-linked LA0716 gene must have one M82 orthogroup")
                links_redundant += 1
                continue
            link_by_m82.setdefault(m82_id, []).append(la_id)
            link_la_to_m82[la_id] = m82_id
    for m82_id in list(link_by_m82):
        link_by_m82[m82_id] = sorted(set(link_by_m82[m82_id]), key=natural_key)

    link_only_m82s = [m82_id for m82_id in link_by_m82 if m82_id not in strict_by_m82]

    def link_group_order(m82_id: str) -> tuple:
        coords = m82_coords.get(m82_id)
        chrom, start, end = coords or ("", 0, 0)
        return (coords is None, natural_key(chrom), start, end, m82_id)

    link_only_m82s.sort(key=link_group_order)
    link_only_groups = []
    next_og = len(pairs) + 1
    for m82_id in link_only_m82s:
        link_only_groups.append({
            "og": f"OG{next_og:05d}", "m82_id": m82_id,
            "la_ids": link_by_m82[m82_id], "coords": m82_coords.get(m82_id),
        })
        next_og += 1
    extra_la_by_og = {
        strict_by_m82[m82_id]["og"]: link_by_m82[m82_id]
        for m82_id in link_by_m82 if m82_id in strict_by_m82
    }
    mixed_ogs = set(extra_la_by_og)
    homolog_linked_m82 = set(link_by_m82)
    homolog_linked_la = set(link_la_to_m82)

    pav_m82 = [(gene_id, m82_coords.get(gene_id)) for gene_id, _seq in m82_records
               if gene_id not in pair_m82 and gene_id not in homolog_linked_m82
               and gene_id not in short]
    pav_la = [gene_id for gene_id, _seq in la_records
              if gene_id not in pair_la and gene_id not in homolog_linked_la
              and gene_id not in short]

    # every transcript: (orthogroup_id, parent, gene_id, tier, is_pav, coords, sequence,
    #                    homology_tier)
    transcripts = []
    pav_a_prefix = "PAV_M82" if parent_a == PARENT_M82 else f"PAV_{parent_a}"
    pav_b_prefix = "PAV_LA" if parent_b == PARENT_LA else f"PAV_{parent_b}"
    for pair in pairs:
        og, coords = pair["og"], pair["coords"] or ("", "", "")
        transcripts.append((og, parent_a, pair["m82_id"], pair["tier"], 0, coords,
                            m82_seq[pair["m82_id"]], ORTHO_TIER))
        transcripts.append((og, parent_b, pair["la_id"], pair["tier"], 0, coords,
                            la_seq[pair["la_id"]], ORTHO_TIER))
        for la_id in extra_la_by_og.get(og, []):
            transcripts.append((og, parent_b, la_id, HOMOLOG_TIER, 0, coords,
                                la_seq[la_id], HOMOLOG_TIER))
    for group in link_only_groups:
        og, coords = group["og"], group["coords"] or ("", "", "")
        transcripts.append((og, parent_a, group["m82_id"], HOMOLOG_TIER, 0, coords,
                            m82_seq[group["m82_id"]], HOMOLOG_TIER))
        for la_id in group["la_ids"]:
            transcripts.append((og, parent_b, la_id, HOMOLOG_TIER, 0, coords,
                                la_seq[la_id], HOMOLOG_TIER))
    for number, (gene_id, coords) in enumerate(pav_m82, 1):
        transcripts.append((f"{pav_a_prefix}_{number:04d}", parent_a, gene_id, "", 1,
                            coords or ("", "", ""), m82_seq[gene_id], TRUE_PAV_TIER))
    for number, gene_id in enumerate(pav_la, 1):
        transcripts.append((f"{pav_b_prefix}_{number:04d}", parent_b, gene_id, "", 1,
                            ("", "", ""), la_seq[gene_id], TRUE_PAV_TIER))

    fingerprint = {gene_id: hashlib.md5(seq.encode()).hexdigest() for gene_id, seq in m82_records + la_records}
    copies = {}
    for _og, _parent, gene_id, *_rest in transcripts:
        copies[fingerprint[gene_id]] = copies.get(fingerprint[gene_id], 0) + 1
    partner = {pair["m82_id"]: la_seq[pair["la_id"]] for pair in pairs}
    partner.update({pair["la_id"]: m82_seq[pair["m82_id"]] for pair in pairs})

    rows = []
    for og, parent, gene_id, tier, is_pav, (chrom, start, end), seq, homology_tier in transcripts:
        own, repeated = fingerprint[gene_id], copies[fingerprint[gene_id]] > 1
        if is_pav:
            resolvable = ""
        elif homology_tier == HOMOLOG_TIER or og in mixed_ogs:
            resolvable = 0
        else:
            # salmon cannot tell identical CDS apart: every sample would look heterozygous
            resolvable = int(hashlib.md5(partner[gene_id].encode()).hexdigest() != own and not repeated)
        rows.append({
            "transcript_id": f"{og}|{parent}|{gene_id}", "orthogroup_id": og, "parent": parent,
            "gene_id": gene_id, "sly_id": sly.get(gene_id, "") if parent == parent_a else "",
            "m82_chr": chrom, "m82_start": start, "m82_end": end, "is_pav": is_pav, "tier": tier,
            "length_bp": len(seq), "allele_resolvable": resolvable, "duplicate_sequence": int(repeated),
            "homology_tier": homology_tier,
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

    homolog_groups_without_coordinates = sum(
        1 for m82_id in link_by_m82
        if (strict_by_m82[m82_id]["coords"] if m82_id in strict_by_m82
            else m82_coords.get(m82_id)) is None
    )
    homology_tier_counts = {
        ORTHO_TIER: sum(1 for row in rows if row["homology_tier"] == ORTHO_TIER),
        HOMOLOG_TIER: sum(1 for row in rows if row["homology_tier"] == HOMOLOG_TIER),
        TRUE_PAV_TIER: sum(1 for row in rows if row["homology_tier"] == TRUE_PAV_TIER),
    }
    summary = {
        "parent_a": parent_a, "parent_b": parent_b,
        "m82_genes": len(m82_records), "la0716_genes": len(la_records),
        "orthogroup_pairs": len(pairs),
        "pairs_by_tier": {tier: sum(1 for pair in pairs if pair["tier"] == tier) for tier in sorted(tiers)},
        "m82_pav": len(pav_m82), "la0716_pav": len(pav_la),
        "transcripts_in_index": len(rows),
        "genes_in_index": len(pairs) + len(link_only_groups) + len(pav_m82) + len(pav_la),
        "non_pav_groups": len(pairs) + len(link_only_groups),
        "ortholog_1to1_pairs": len(pairs),
        "ortholog_1to1_groups": len(pairs) - len(mixed_ogs),
        "homolog_linked_groups": len(link_by_m82),
        "homolog_linked_m82_genes": len(homolog_linked_m82),
        "homolog_linked_la_genes": len(homolog_linked_la),
        "true_pav_groups": len(pav_m82) + len(pav_la),
        "true_pav_m82": len(pav_m82), "true_pav_la0716": len(pav_la),
        "homology_tier_counts": homology_tier_counts,
        "homology_tier_group_counts": {
            ORTHO_TIER: len(pairs) - len(mixed_ogs),
            HOMOLOG_TIER: len(link_by_m82),
            TRUE_PAV_TIER: len(pav_m82) + len(pav_la),
        },
        "homolog_links_read": links_read,
        "homolog_links_skipped_missing": links_skipped_missing,
        "homolog_links_redundant": links_redundant,
        "pairs_without_coordinates": no_coords,
        "homolog_groups_without_coordinates": homolog_groups_without_coordinates,
        "pairs_unresolvable_for_allelic_ratio": len({row["orthogroup_id"] for row in rows
                                                     if row["allele_resolvable"] == 0}),
        "transcripts_with_duplicated_sequence": sum(row["duplicate_sequence"] for row in rows),
        "pav_m82_with_coordinates": sum(1 for _gene_id, coords in pav_m82 if coords),
        "m82_genes_with_sly_id": sum(bool(row["sly_id"]) for row in rows),
        "lengths_not_multiple_of_three": sum(1 for _gene_id, seq in m82_records + la_records if len(seq) % 3),
        "pairs_skipped_by_tier": skipped_tier, "pairs_reduced_to_pav": reduced,
        "cds_below_min_length": len(short),
        "parameters": {"tiers": list(tiers), "min_cds_bp": min_cds_bp, "id_regex": id_regex,
                       "skip_missing": skip_missing, "drop_short": drop_short,
                       "homolog_links": homolog_links.name if homolog_links is not None else "",
                       "parent_a": parent_a, "parent_b": parent_b},
        "inputs": {"m82_cds": Path(m82_cds).name, "la_cds": Path(la_cds).name, "ortho": Path(ortho).name,
                   "sly_map": Path(sly_map).name if sly_map is not None else "",
                   "homolog_links": homolog_links.name if homolog_links is not None else ""},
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
        f"{len(link_by_m82)} homolog-linked groups, "
        f"{len(pav_m82)} true M82-only and {len(pav_la)} true LA0716-only genes "
        f"-> {len(rows)} transcripts in {fasta_path.name}")
    return summary


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Build the M82 x LA0716 dual-parent pan-transcriptome.")
    parser.add_argument("--m82-cds", required=True, type=Path, help="CDS fasta of M82")
    parser.add_argument("--la-cds", required=True, type=Path, help="CDS fasta of LA0716")
    parser.add_argument("--ortho", required=True, type=Path,
                        help="table with m82_id, la_id, chr, start, end, tier")
    parser.add_argument("--sly-map", type=Path, help="table with m82_id, sly_id (M82 T2T -> Solyc)")
    parser.add_argument("--homolog-links", type=Path,
                        help="optional la_id/m82_id/ident/cov table for non-1:1 homolog groups")
    parser.add_argument("--parent-a", default=PARENT_M82,
                        help="label for the m82-side/parent-A CDS (default M82; e.g. Nipponbare)")
    parser.add_argument("--parent-b", default=PARENT_LA,
                        help="label for the la-side/parent-B CDS (default LA0716; e.g. 93-11)")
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
              homolog_links=args.homolog_links,
              tiers=tuple(tier.strip().upper() for tier in args.tiers.split(",") if tier.strip()),
              min_cds_bp=args.min_cds_bp, id_regex=args.id_regex, skip_missing=args.skip_missing,
              drop_short=args.drop_short, line_width=args.line_width,
              parent_a=args.parent_a, parent_b=args.parent_b)
    except (BuildError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
