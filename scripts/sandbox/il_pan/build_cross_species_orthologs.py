#!/usr/bin/env python3
r"""Build a Track-A compatible 1:1 ortholog table for two parents of any species.

Track A (``build_dual_parent_pantranscriptome.py``) reads an ``orthologs.tsv`` whose first six
columns are ``m82_id, la_id, chr, start, end, tier`` and insists that orthology is 1:1.  The
column names are that script's contract, so they stay whatever the parents are: ``m82_id``
holds the gene of ``--cds-a`` and ``la_id`` the gene of ``--cds-b``.  The first T25b target is
rice Nipponbare x 93-11.

    python build_cross_species_orthologs.py \
        --cds-a GCF_034140825.1_ASM3414082v1_cds_from_genomic.fna.gz \
        --cds-b GCA_000004655.2_ASM465v1_cds_from_genomic.fna.gz \
        --parent-a Nipponbare --parent-b 93-11 \
        --minimap2 minimap2 --out rice_orthologs.tsv

Pairs are reciprocal best hits.  With ``--minimap2`` the hits come from two PAF runs whose
default flags, best-hit score, alignment-length floor and tier rule are those of the M82 x
LA0716 table (``run_trackA_real_il_pan.sh``), so the two tables are comparable:

    minimap2 -k 11 -w 5 -n 2 -m 20          aligned length >= 120
    best hit  = most matching bases x min(query coverage, target coverage)
    HIGH      = identity >= 0.85 and coverage >= 0.70 and the same chromosome
    MEDIUM    = identity >= 0.75 and coverage >= 0.55

Without ``--minimap2`` a built-in k-mer scorer is used: it needs no external tool, is meant
for small inputs and the offline unit test, and refuses large ones.  ``--dry-run`` builds the
table for a synthetic mini-FASTA pair and prints the schema.

Columns after the six Track-A columns:

    orthogroup_id     OG000001 ... for 1:1 pairs, PAVA_000001 ... for parent-A-only genes
    CDS_length_bp     length of the parent-A CDS (alias of cds_length_a_bp)
    cds_length_a_bp    length of the parent-A CDS
    cds_length_b_bp    length of the parent-B CDS, empty for parent-A-only genes
    is_pav            1 when the row has no parent-B partner, else 0
    la_chr, la_start, la_end   parent-B coordinates (empty when the header has none)
    same_chromosome   1 / 0 synteny flag used by the HIGH tier, empty when unknown
    a_multiplicity    number of parent-B genes the parent-A gene aligns to above the MEDIUM floor
    b_multiplicity    number of parent-A genes that align to the parent-B gene
    identity, a_coverage, b_coverage   of the reciprocal alignment

Parent-B genes without a partner are written to ``<out stem>_parent_b_only.tsv``; Track A
finds them as PAVs from its own CDS file, and a row with an empty ``m82_id`` would break its
reader.  A cross-chromosome pair keeps its Parent-A coordinates: block membership must be
decided from these, never from the parent-B gene id.

Official CDS files (checked with a first-byte request on 2026-12-19, not downloaded here):

    Nipponbare  GCF_034140825.1  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/034/140/825/GCF_034140825.1_ASM3414082v1/GCF_034140825.1_ASM3414082v1_cds_from_genomic.fna.gz
    93-11       GCA_000004655.2  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/004/655/GCA_000004655.2_ASM465v1/GCA_000004655.2_ASM465v1_cds_from_genomic.fna.gz

Gene ids come from the FASTA header.  NCBI ``cds_from_genomic`` headers carry bracketed
qualifiers; ``--id-field auto`` uses the first available of locus_tag, gene, protein_id and
falls back to the first word of the header.  Track A must then read the same ids from the CDS
files, so pass it the matching selector, e.g. ``--id-regex '^.*?\[locus_tag=([^\]]+)\]'``.
``chr/start/end`` are the parent-A coordinates from the ``chromosome`` and ``location``
qualifiers (or from ``id|chr|start|end|...`` headers) and are empty when a record has none.

Standard library only, except for the optional minimap2 call.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

OFFICIAL_CDS = {
    "Nipponbare": {
        "assembly": "GCF_034140825.1", "name": "AGIS1.0",
        "url": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/034/140/825/GCF_034140825.1_ASM3414082v1/"
                "GCF_034140825.1_ASM3414082v1_cds_from_genomic.fna.gz"),
        "gff3_url": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/034/140/825/GCF_034140825.1_ASM3414082v1/"
                     "GCF_034140825.1_ASM3414082v1_genomic.gff.gz"),
        "bytes": 16014888,
    },
    "93-11": {
        "assembly": "GCA_000004655.2", "name": "ASM465v1",
        "url": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/004/655/GCA_000004655.2_ASM465v1/"
                "GCA_000004655.2_ASM465v1_cds_from_genomic.fna.gz"),
        "gff3_url": ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/004/655/GCA_000004655.2_ASM465v1/"
                     "GCA_000004655.2_ASM465v1_genomic.gff.gz"),
        "bytes": 15149665,
    },
}
TRACK_A_COLUMNS = ("m82_id", "la_id", "chr", "start", "end", "tier")
COLUMNS = TRACK_A_COLUMNS + ("orthogroup_id", "CDS_length_bp", "cds_length_a_bp", "cds_length_b_bp", "is_pav",
                             "la_chr", "la_start", "la_end", "same_chromosome", "a_multiplicity", "b_multiplicity",
                             "identity", "a_coverage", "b_coverage")
PARENT_B_ONLY_COLUMNS = ("la_id", "la_chr", "la_start", "la_end", "CDS_length_bp", "b_multiplicity")
ID_FIELDS = ("locus_tag", "gene", "protein_id")
DEFAULT_MINIMAP2_FLAGS = "-k 11 -w 5 -n 2 -m 20"       # the M82 x LA0716 table (run_trackA_real_il_pan.sh)
MIN_ALIGN_LEN = 120                                    # the same script drops shorter alignments
IUPAC = set("ACGTMRWSYKVHDBXN")
QUALIFIER_RE = re.compile(r"\[([A-Za-z0-9_\-]+)=([^\]]*)\]")
NUMBER_RE = re.compile(r"\d+")
BUILTIN_MAX_CELLS = 4_000_000


class OrthologError(Exception):
    """An input the build refuses; the message names the file and record."""


# --------------------------------------------------------------------- reading

def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def natural(text: str) -> tuple:
    return tuple((1, int(part)) if part.isdigit() else (0, part) for part in re.split(r"(\d+)", text or ""))


def chrom_number(name: str) -> int | None:
    match = NUMBER_RE.search(name or "")
    return int(match.group()) if match else None


def accession_of(header: str) -> str:
    """The sequence accession of an NCBI CDS header (``lcl|NC_089035.1_cds_XP_..._1``)."""
    first = header.split()[0] if header.split() else ""
    parts = first.split("|")
    return parts[1].split("_cds_")[0] if len(parts) > 1 and "_cds_" in parts[1] else ""


def coordinates(header: str, accession_map: dict | None = None) -> tuple[str, str, str]:
    """(chr, start, end) from ``id|chr|start|end|strand|length``, NCBI qualifiers or an accession map.

    NCBI ``cds_from_genomic`` headers carry no ``chromosome`` qualifier; the chromosome then
    comes from ``accession_map`` (sequence accession -> chromosome, e.g. from the assembly
    report).  ``location=join(a..b,c..d)`` gives the genomic span ``min(a, c)..max(b, d)``.
    """
    first = header.split()[0] if header.split() else ""
    if "|" in first:
        parts = first.split("|")
        if len(parts) >= 4 and parts[2].isdigit() and parts[3].isdigit():
            return parts[1], parts[2], parts[3]
    quals = dict(QUALIFIER_RE.findall(header))
    chrom = quals.get("chromosome") or quals.get("plasmid-name") or ""
    if not chrom and accession_map:
        chrom = accession_map.get(accession_of(header).split(".")[0], "")
    numbers = [int(n) for n in NUMBER_RE.findall(quals.get("location", "").split("=")[-1])]
    if chrom and numbers:
        return chrom, str(min(numbers)), str(max(numbers))
    return "", "", ""


def gene_id_of(header: str, where: str, id_field: str) -> str:
    first = header.split()[0] if header.split() else ""
    quals = dict(QUALIFIER_RE.findall(header))
    if id_field != "auto":
        if not quals.get(id_field):
            raise OrthologError(f"{where}: header has no [{id_field}=...] (>{header[:70]})")
        return quals[id_field]
    for field in ("gene", "locus_tag", "protein_id"):
        if quals.get(field):
            return quals[field]
    return first.split("|")[0]


def read_accession_map(path: Path | None) -> dict:
    """accession -> chromosome from a two-column TSV (an NCBI assembly report also parses)."""
    if not path:
        return {}
    mapping = {}
    with open(path, encoding="utf-8", newline="") as handle:
        rows = [[cell.strip() for cell in row] for row in csv.reader(handle, delimiter="\t")
                if row and not row[0].startswith("#")]
    report = any(len(cells) >= 10 for cells in rows)       # an assembly report ends with a column legend
    for cells in rows:
        if report:
            # columns: Sequence-Name, Sequence-Role, Assigned-Molecule, ..., GenBank-Accn, Relationship, RefSeq-Accn
            if len(cells) >= 7 and cells[1] in ("assembled-molecule", "unlocalised-scaffold", "unplaced-scaffold") \
                    and cells[6] != "na":
                mapping[cells[6].split(".")[0]] = cells[2]    # assembly report: RefSeq accession -> sequence name
        elif len(cells) == 2 and cells[0]:
            mapping[cells[0].split(".")[0]] = cells[1]        # accession without version
    if not mapping:
        raise OrthologError(f"{path.name}: no accession/chromosome rows")
    return mapping


def collapse_isoforms(records: list[dict]) -> list[dict]:
    """Keep the longest CDS per gene id: NCBI lists every annotated isoform as a record.

    Ties go to the record that comes first, so the result does not depend on the reader.
    """
    best: dict[str, dict] = {}
    for rec in records:
        prior = best.get(rec["id"])
        if prior is None or rec["len"] > prior["len"]:
            best[rec["id"]] = rec
    return [rec for rec in records if best[rec["id"]] is rec]


def read_fasta(path: Path, id_field: str = "auto", accession_map: dict | None = None) -> list[dict]:
    """One record per CDS in file order with its id, sequence, length and coordinates.

    A ``cds_from_genomic`` file holds one record per isoform under the same gene id; the
    caller collapses them with ``collapse_isoforms``.
    """
    opener = gzip.open if path.suffix == ".gz" else open
    records, header, chunks, start_line, line_no = [], None, [], 0, 0

    def store() -> None:
        nonlocal header
        if header is None:
            return
        where = f"{path.name} line {start_line}"
        gene_id = gene_id_of(header, where, id_field)
        if "|" in gene_id or not gene_id:
            raise OrthologError(f"{where}: unusable gene id {gene_id!r} (Track A forbids '|')")
        seq = "".join(chunks).upper()
        if not seq:
            raise OrthologError(f"{where}: empty sequence for {gene_id}")
        odd = set(seq) - IUPAC
        if odd:
            raise OrthologError(f"{where}: {sorted(odd)} are not nucleotide codes in {gene_id}")
        chrom, start, end = coordinates(header, accession_map)
        records.append({"id": gene_id, "seq": seq, "len": len(seq), "chrom": chrom, "start": start, "end": end})

    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                line_no += 1
                if line.startswith(">"):
                    store()
                    header, chunks, start_line = line[1:].strip(), [], line_no
                elif line.strip():
                    if header is None:
                        raise OrthologError(f"{path.name} line {line_no}: sequence before the first header")
                    chunks.append(line.strip())
        store()
    except OSError as exc:
        raise OrthologError(f"cannot read {path} ({exc})") from None
    if not records:
        raise OrthologError(f"{path.name}: no FASTA records")
    return records


# --------------------------------------------------------------------- hits

def kmer_set(seq: str, k: int) -> set:
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def builtin_hits(records_a: list[dict], records_b: list[dict], k: int) -> list[tuple]:
    """(a_id, b_id, identity, a_coverage, b_coverage, matching_bases) for pairs sharing a k-mer.

    Under per-base identity p a k-mer survives with probability p**k, so the containment of
    the smaller k-mer set in the larger estimates p.  The estimate is coarse for divergent or
    recombinant pairs; use minimap2 for real data.
    """
    if len(records_a) * len(records_b) > BUILTIN_MAX_CELLS:
        raise OrthologError(
            f"the built-in scorer would compare {len(records_a)} x {len(records_b)} = "
            f"{len(records_a) * len(records_b)} pairs; pass --minimap2 for real data")
    sets_b = [(rec["id"], rec["len"], kmer_set(rec["seq"], k)) for rec in records_b]
    out = []
    for rec in records_a:
        ka = kmer_set(rec["seq"], k)
        if not ka:
            continue
        for b_id, len_b, kb in sets_b:
            if not kb:
                continue
            shared = len(ka & kb)
            if shared:
                identity = (shared / min(len(ka), len(kb))) ** (1.0 / k)
                aligned = min(rec["len"], len_b)
                out.append((rec["id"], b_id, identity, aligned / rec["len"], aligned / len_b, identity * aligned, aligned))
    return out


def minimap2_hits(minimap2: str, flags: list[str], query: Path, target: Path, min_align_len: int) -> list[tuple]:
    """Parse a minimap2 PAF into (query, target, identity, query coverage, target coverage, matching bases, aligned length)."""
    command = [minimap2, *flags, str(target), str(query)]
    try:
        proc = subprocess.run(command, capture_output=True, text=True, check=False)
    except OSError as exc:
        raise OrthologError(f"cannot run {minimap2!r}: {exc}") from None
    if proc.returncode != 0:
        raise OrthologError(f"minimap2 failed ({proc.returncode}): {proc.stderr.strip()[-400:]}")
    out = []
    for line in proc.stdout.splitlines():
        if not line.strip():
            continue
        f = line.split("\t")
        if len(f) < 12:
            continue
        qlen, tlen, matches, alen = int(f[1]), int(f[6]), int(f[9]), int(f[10])
        if alen < min_align_len or qlen == 0 or tlen == 0:
            continue
        out.append((f[0], f[5], matches / alen, (int(f[3]) - int(f[2])) / qlen, (int(f[8]) - int(f[7])) / tlen,
                    matches, alen))
    return out


def reciprocal_best(hits: list[tuple]) -> dict[str, tuple]:
    """a_id -> the whole PAF record (b_id, identity, a_coverage, b_coverage, matching_bases, aligned_len).

    A hit is one PAF record and is ranked as a whole by (aligned_len, identity, min coverage).
    The same pair can be reported more than once; the winning record keeps all of its own
    fields, so identity and coverage can never come from two different alignments.  Ties on
    the full key keep the first record seen.
    """
    def key(hit: tuple) -> tuple:
        _, _, ident, acov, bcov, _, alen = hit
        return (alen, ident, min(acov, bcov))

    best_a, best_b = {}, {}
    for hit in hits:
        a_id, b_id = hit[0], hit[1]
        if a_id not in best_a or key(hit) > key(best_a[a_id]):
            best_a[a_id] = hit
        if b_id not in best_b or key(hit) > key(best_b[b_id]):
            best_b[b_id] = hit
    pairs = {}
    for a_id, hit in best_a.items():
        if best_b[hit[1]][0] == a_id:
            pairs[a_id] = (hit[1], hit[2], hit[3], hit[4], hit[5], hit[6])
    return pairs


def tier_of(identity: float, coverage: float, same_chromosome: str, high_identity: float, high_coverage: float,
            min_identity: float, min_coverage: float) -> str:
    if identity >= high_identity and coverage >= high_coverage and same_chromosome == "1":
        return "HIGH"
    if identity >= min_identity and coverage >= min_coverage:
        return "MEDIUM"
    return ""


# --------------------------------------------------------------------- build

def build(cds_a: Path, cds_b: Path, out: Path, parent_a: str, parent_b: str, id_field: str = "auto",
          minimap2: str | None = None, minimap2_flags: list[str] | None = None, min_align_len: int = MIN_ALIGN_LEN,
          builtin_k: int = 15, min_identity: float = 0.75, min_coverage: float = 0.55,
          high_identity: float = 0.85, high_coverage: float = 0.70, collapse: bool = True,
          accession_map_a: Path | None = None, accession_map_b: Path | None = None,
          min_cds_bp: int = 90) -> dict:
    raw_a = read_fasta(cds_a, id_field, read_accession_map(accession_map_a))
    raw_b = read_fasta(cds_b, id_field, read_accession_map(accession_map_b))
    multi = len({rec["id"] for rec in raw_a}) != len(raw_a) or len({rec["id"] for rec in raw_b}) != len(raw_b)
    if multi and not collapse:
        raise OrthologError("several records share a gene id (isoforms); drop --no-collapse")
    records_a, records_b = (collapse_isoforms(raw_a), collapse_isoforms(raw_b)) if multi else (raw_a, raw_b)
    n_raw = {"parent_a": len(raw_a), "parent_b": len(raw_b)}
    n_collapsed = {"parent_a": len(records_a), "parent_b": len(records_b)}
    for side, records in (("a", records_a), ("b", records_b)):    # the longest isoform may be the one
        for rec in records:                                         # without a chromosome: take any isoform's
            if not rec["chrom"]:
                rec["chrom"] = next((r["chrom"] for r in (raw_a if side == "a" else raw_b)
                                     if r["id"] == rec["id"] and r["chrom"]), "")
    # Track A refuses a CDS shorter than its --min-cds-bp (90): drop them here, before pairing
    records_a = [rec for rec in records_a if rec["len"] >= min_cds_bp]
    records_b = [rec for rec in records_b if rec["len"] >= min_cds_bp]
    work_a, work_b = out.with_name(out.stem + "_parent_a.cds.fa"), out.with_name(out.stem + "_parent_b.cds.fa")
    out.parent.mkdir(parents=True, exist_ok=True)
    write_fasta(work_a, records_a)      # always: the filtered CDS, plain gene ids for Track A's default regex
    write_fasta(work_b, records_b)
    by_a, by_b = {rec["id"]: rec for rec in records_a}, {rec["id"]: rec for rec in records_b}
    clash = sorted(set(by_a) & set(by_b))
    if clash:
        raise OrthologError(f"{len(clash)} gene ids occur in both parents (e.g. {clash[:3]}); "
                            "gene ids must be unique across the two CDS files")
    if minimap2:
        flags = minimap2_flags if minimap2_flags is not None else DEFAULT_MINIMAP2_FLAGS.split()
        if shutil.which(minimap2) is None:
            raise OrthologError(f"{minimap2!r} is not on PATH; install minimap2 or omit --minimap2 for the built-in scorer")
        forward = minimap2_hits(minimap2, flags, work_a, work_b, min_align_len)
        backward = minimap2_hits(minimap2, flags, work_b, work_a, min_align_len)
        hits = forward + [(a, b, i, bc, ac, m, al) for b, a, i, ac, bc, m, al in backward]
        aligner = {"name": "minimap2", "flags": flags, "min_align_len": min_align_len}
    else:
        hits = builtin_hits(records_a, records_b, builtin_k)
        aligner = {"name": "builtin-kmer", "k": builtin_k}
    # multiplicity counts every partner above the MEDIUM floor, reciprocal or not
    partners_a, partners_b = defaultdict(set), defaultdict(set)
    for a_id, b_id, ident, acov, bcov, *_ in hits:
        if ident >= min_identity and min(acov, bcov) >= min_coverage:
            partners_a[a_id].add(b_id)
            partners_b[b_id].add(a_id)
    pairs = reciprocal_best(hits)

    def order_a(a_id: str) -> tuple:
        rec = by_a[a_id]
        return (not rec["chrom"], natural(rec["chrom"]), int(rec["start"] or 0), a_id)

    rows, kept_pairs = [], {}
    for a_id in sorted(pairs, key=order_a):
        b_id, ident, acov, bcov, _, _ = pairs[a_id]
        rec_a, rec_b = by_a[a_id], by_b[b_id]
        same = ""
        if rec_a["chrom"] and rec_b["chrom"]:
            same = str(int(chrom_number(rec_a["chrom"]) == chrom_number(rec_b["chrom"])))
        tier = tier_of(ident, min(acov, bcov), same, high_identity, high_coverage, min_identity, min_coverage)
        if not tier:
            continue
        kept_pairs[a_id] = b_id
        rows.append({"m82_id": a_id, "la_id": b_id, "chr": rec_a["chrom"], "start": rec_a["start"], "end": rec_a["end"],
                     "tier": tier, "CDS_length_bp": rec_a["len"], "cds_length_a_bp": rec_a["len"],
                     "cds_length_b_bp": rec_b["len"], "is_pav": "0", "la_chr": rec_b["chrom"],
                     "la_start": rec_b["start"], "la_end": rec_b["end"], "same_chromosome": same,
                     "a_multiplicity": len(partners_a[a_id]), "b_multiplicity": len(partners_b[b_id]),
                     "identity": f"{ident:.4f}", "a_coverage": f"{acov:.4f}", "b_coverage": f"{bcov:.4f}"})
    for n, row in enumerate(rows, 1):
        row["orthogroup_id"] = f"OG{n:06d}"
    a_only = [a_id for a_id in sorted(by_a, key=order_a) if a_id not in kept_pairs]
    for n, a_id in enumerate(a_only, 1):
        rec = by_a[a_id]
        rows.append({"m82_id": a_id, "la_id": "", "chr": rec["chrom"], "start": rec["start"], "end": rec["end"],
                     "tier": "", "orthogroup_id": f"PAVA{n:06d}", "CDS_length_bp": rec["len"],
                     "cds_length_a_bp": rec["len"], "cds_length_b_bp": "", "is_pav": "1",
                     "la_chr": "", "la_start": "", "la_end": "", "same_chromosome": "",
                     "a_multiplicity": len(partners_a[a_id]), "b_multiplicity": "",
                     "identity": "", "a_coverage": "", "b_coverage": ""})
    rows.sort(key=lambda r: (r["la_id"] == "", natural(r["chr"]), int(r["start"] or 0), r["m82_id"]))
    paired_b = set(kept_pairs.values())

    def order_b(rec: dict) -> tuple:
        return (not rec["chrom"], natural(rec["chrom"]), int(rec["start"] or 0), rec["id"])

    b_only = [{"la_id": rec["id"], "la_chr": rec["chrom"], "la_start": rec["start"], "la_end": rec["end"],
               "CDS_length_bp": rec["len"], "b_multiplicity": len(partners_b[rec["id"]])}
              for rec in sorted(records_b, key=order_b) if rec["id"] not in paired_b]

    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    b_only_path = out.with_name(out.stem + "_parent_b_only.tsv")
    with open(b_only_path, "w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(handle, fieldnames=PARENT_B_ONLY_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(b_only)
    pair_rows = [r for r in rows if r["la_id"]]
    summary = {
        "parent_a": {"name": parent_a, "cds": cds_a.name, "genes": len(records_a), **(OFFICIAL_CDS.get(parent_a, {}))},
        "parent_b": {"name": parent_b, "cds": cds_b.name, "genes": len(records_b), **(OFFICIAL_CDS.get(parent_b, {}))},
        "columns": list(COLUMNS),
        "track_a_columns": list(TRACK_A_COLUMNS),
        "column_meaning": {
            "m82_id": f"gene id of {parent_a} (parent A)", "la_id": f"gene id of {parent_b} (parent B); empty = parent-A-only gene",
            "chr": "parent-A chromosome (block membership is decided on these coordinates)",
            "orthogroup_id": "OG###### for 1:1 pairs, PAVA_###### for parent-A-only genes",
            "CDS_length_bp": "parent-A CDS length (alias of cds_length_a_bp)",
            "cds_length_a_bp": "parent-A CDS length", "cds_length_b_bp": "parent-B CDS length; empty for parent-A-only genes",
            "same_chromosome": "1 / 0 when both parents carry a chromosome, else empty (required for HIGH)",
            "a_multiplicity": "parent-B genes aligned to the parent-A gene above the MEDIUM floor",
            "b_multiplicity": "parent-A genes aligned to the parent-B gene above the MEDIUM floor",
        },
        "aligner": aligner,
        "records": n_raw,
        "genes_after_isoform_collapse": n_collapsed,
        "genes_dropped_shorter_than_min_cds_bp": {"min_cds_bp": min_cds_bp,
                                                  "parent_a": n_collapsed["parent_a"] - len(records_a),
                                                  "parent_b": n_collapsed["parent_b"] - len(records_b)},
        "genes_used": {"parent_a": len(records_a), "parent_b": len(records_b)},
        "records_without_chromosome": {"parent_a": sum(1 for r in records_a if not r["chrom"]),
                                       "parent_b": sum(1 for r in records_b if not r["chrom"])},
        "collapsed_cds": {"parent_a": work_a.name, "parent_b": work_b.name, "isoform_collapse_needed": multi},
        "cds_length_asymmetry": {
            "pairs_abs_log2_len_b_over_len_a_ge_0.5": sum(1 for r in pair_rows if abs(math.log2(int(r["cds_length_b_bp"]) / int(r["cds_length_a_bp"]))) >= 0.5),
            "pairs_abs_log2_len_b_over_len_a_ge_1": sum(1 for r in pair_rows if abs(math.log2(int(r["cds_length_b_bp"]) / int(r["cds_length_a_bp"]))) >= 1.0)},
        "chromosome_classes": {"pairs_on_organelle_or_unplaced_parent_a": sum(1 for r in pair_rows if not chrom_number(r["chr"])),
                               "parent_a_only_organelle_or_unplaced": sum(1 for r in rows if r["la_id"] == "" and not chrom_number(r["chr"]))},
        "thresholds": {"min_identity": min_identity, "min_coverage": min_coverage, "high_identity": high_identity,
                       "high_coverage": high_coverage, "high_requires_same_chromosome": True},
        "pairs_1to1": len(pair_rows),
        "pairs_by_tier": dict(Counter(r["tier"] for r in pair_rows)),
        "pairs_cross_chromosome": sum(1 for r in pair_rows if r["same_chromosome"] == "0"),
        "pairs_with_paralog_multiplicity": sum(1 for r in pair_rows if int(r["a_multiplicity"]) > 1 or int(r["b_multiplicity"]) > 1),
        "parent_a_only_rows": len(a_only),
        "parent_a_only_without_any_hit": sum(1 for a_id in a_only if not partners_a[a_id]),
        "parent_b_only_genes": len(b_only),
        "parent_b_only_table": b_only_path.name,
        "rows_with_coordinates": sum(1 for r in rows if r["chr"]),
        "input_sha256": {cds_a.name: sha256(cds_a), cds_b.name: sha256(cds_b)},
        "output_sha256": sha256(out),
    }
    out.with_suffix(".summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1) + "\n",
                                                encoding="utf-8", newline="\n")
    return summary


def write_fasta(path: Path, records: list[dict]) -> None:
    """The collapsed CDS with plain ``>gene_id`` headers: what Track A reads with its default regex."""
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        for rec in records:
            handle.write(">" + rec["id"] + "\n")
            for i in range(0, rec["len"], 60):
                handle.write(rec["seq"][i:i + 60] + "\n")


# --------------------------------------------------------------------- offline dry run

def mini_fasta(work: Path) -> tuple[Path, Path]:
    """A synthetic parent pair: HIGH, MEDIUM, cross-chromosome, tandem paralogs, PAVs."""
    rng = __import__("random").Random(7)
    bases = "ACGT"

    def sequence(n: int) -> str:
        return "".join(rng.choice(bases) for _ in range(n))

    def mutate(seq: str, rate: float) -> str:
        return "".join(b if rng.random() >= rate else rng.choice([c for c in bases if c != b]) for b in seq)

    root, distant, cross, tandem = sequence(900), sequence(600), sequence(800), sequence(700)
    a = {"A_high": (1, root), "A_med": (2, distant), "A_cross": (1, cross), "A_tandem1": (3, tandem),
         "A_tandem2": (3, mutate(tandem, 0.10)), "A_only1": (3, sequence(500)), "A_only2": (4, sequence(400))}
    b = {"B_high": (1, mutate(root, 0.02)), "B_med": (2, mutate(distant, 0.17)), "B_cross": (2, mutate(cross, 0.03)),
         "B_tandem": (3, mutate(tandem, 0.05)), "B_only1": (4, sequence(700))}
    work.mkdir(parents=True, exist_ok=True)

    def write(name: str, records: dict) -> Path:
        path = work / name
        with open(path, "w", encoding="utf-8", newline="\n") as handle:
            for gene_id, (chrom, seq) in records.items():
                handle.write(f">lcl|NC_0000{chrom}.1_cds_XP_{gene_id}.1_1 [locus_tag={gene_id}] [chromosome={chrom}] "
                             f"[location=1..{len(seq)}]\n{seq}\n")
        return path

    return write("parent_a.fna", a), write("parent_b.fna", b)


def dry_run(work_dir: Path | None = None, out: Path | None = None) -> dict:
    """Build the table for the synthetic mini pair; no external tool, a few seconds."""
    work = out.parent if out is not None else (work_dir or Path(tempfile.mkdtemp(prefix="ortho_dry_run_")))
    cds_a, cds_b = mini_fasta(work)
    target = out or work / "orthologs.tsv"
    summary = build(cds_a, cds_b, target, "parentA", "parentB")
    with open(target, encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    got = {r["m82_id"]: r for r in rows}
    checks = {
        "schema_has_track_a_columns_first": list(rows[0].keys())[:6] == list(TRACK_A_COLUMNS),
        "is_pav_is_0_or_1": all(r["is_pav"] in ("0", "1") for r in rows),
        "high_pair": got["A_high"]["la_id"] == "B_high" and got["A_high"]["tier"] == "HIGH" and got["A_high"]["same_chromosome"] == "1",
        "medium_pair": got["A_med"]["la_id"] == "B_med" and got["A_med"]["tier"] == "MEDIUM",
        "cross_chromosome_is_medium_with_parent_a_coordinates": (
            got["A_cross"]["tier"] == "MEDIUM" and got["A_cross"]["same_chromosome"] == "0" and got["A_cross"]["chr"] == "1"
            and got["A_cross"]["la_chr"] == "2"),
        "tandem_pair_has_multiplicity_two": got["A_tandem1"]["la_id"] == "B_tandem" and got["A_tandem1"]["a_multiplicity"] == "1"
        and got["A_tandem1"]["b_multiplicity"] == "2",
        "second_tandem_copy_is_a_pav_row_with_a_hit": got["A_tandem2"]["is_pav"] == "1" and got["A_tandem2"]["a_multiplicity"] == "1",
        "true_pav_rows": got["A_only1"]["is_pav"] == "1" and got["A_only1"]["a_multiplicity"] == "0"
        and got["A_only2"]["is_pav"] == "1",
        "cds_length_matches_sequence": got["A_high"]["CDS_length_bp"] == "900" and got["A_only2"]["CDS_length_bp"] == "400",
        "orthogroup_ids_unique": len({r["orthogroup_id"] for r in rows}) == len(rows),
        "one_to_one": len({r["la_id"] for r in rows if r["la_id"]}) == summary["pairs_1to1"],
        "parent_b_only_table": (target.with_name(target.stem + "_parent_b_only.tsv")).exists() and summary["parent_b_only_genes"] == 1,
    }
    summary["dry_run"] = {"checks": checks, "ok": all(checks.values()), "work_dir": str(work), "out": str(target)}
    return summary["dry_run"]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", "--self-test", action="store_true", dest="dry_run",
                    help="build the table for a synthetic mini-FASTA pair and print the schema; no input needed")
    ap.add_argument("--cds-a", type=Path, help="CDS fasta of parent A (may be .gz)")
    ap.add_argument("--cds-b", type=Path, help="CDS fasta of parent B (may be .gz)")
    ap.add_argument("--parent-a", default="", help="name of parent A, e.g. Nipponbare (recorded in the summary)")
    ap.add_argument("--parent-b", default="", help="name of parent B, e.g. 93-11")
    ap.add_argument("--out", type=Path, help="output orthologs.tsv")
    ap.add_argument("--id-field", default="auto", choices=["auto", *ID_FIELDS],
                    help="header field that names a gene (default: first available of locus_tag, gene, protein_id, else first word)")
    ap.add_argument("--minimap2", default=None, help="minimap2 executable; omit for the built-in k-mer scorer")
    ap.add_argument("--minimap2-flags", default=DEFAULT_MINIMAP2_FLAGS, help="quoted list of minimap2 flags")
    ap.add_argument("--min-align-len", type=int, default=MIN_ALIGN_LEN)
    ap.add_argument("--builtin-k", type=int, default=15, help="k-mer length of the built-in scorer")
    ap.add_argument("--min-identity", type=float, default=0.75)
    ap.add_argument("--min-coverage", type=float, default=0.55)
    ap.add_argument("--high-identity", type=float, default=0.85)
    ap.add_argument("--high-coverage", type=float, default=0.70)
    ap.add_argument("--no-collapse", action="store_true", help="keep every isoform instead of the longest CDS per gene")
    ap.add_argument("--accession-map-a", type=Path, default=None,
                    help="accession -> chromosome TSV (or NCBI assembly report) of parent A, for headers without [chromosome=]")
    ap.add_argument("--accession-map-b", type=Path, default=None, help="the same for parent B")
    ap.add_argument("--min-cds-bp", type=int, default=90, help="drop CDS shorter than this before pairing (Track A default: 90)")
    args = ap.parse_args(argv)
    try:
        if args.dry_run:
            result = dry_run(out=args.out)
            print(json.dumps(result, ensure_ascii=False, indent=1))
            return 0 if result["ok"] else 1
        if not (args.cds_a and args.cds_b and args.out):
            ap.error("--cds-a, --cds-b and --out are required (or use --dry-run)")
        summary = build(args.cds_a, args.cds_b, args.out, args.parent_a or "parentA", args.parent_b or "parentB",
                        args.id_field, args.minimap2, args.minimap2_flags.split() if args.minimap2 else None,
                        args.min_align_len, args.builtin_k, args.min_identity, args.min_coverage,
                        args.high_identity, args.high_coverage, not args.no_collapse,
                        args.accession_map_a, args.accession_map_b, args.min_cds_bp)
    except OrthologError as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        return 1
    print(json.dumps({k: summary[k] for k in ("pairs_1to1", "pairs_by_tier", "pairs_cross_chromosome",
                                                 "parent_a_only_rows", "parent_b_only_genes", "rows_with_coordinates",
                                                 "aligner")}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
