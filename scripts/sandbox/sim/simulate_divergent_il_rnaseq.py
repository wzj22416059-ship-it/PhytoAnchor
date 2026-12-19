#!/usr/bin/env python3
"""Deterministic paired-end simulation of RNA-seq from divergent-parent introgression lines.

Implements the ``DEV-SIM-01`` / ``HELDOUT-SIM-01`` generator specification of
``BENCHMARK_PROTOCOL.md`` v1.3-final (section 4.2) from a locked JSON config and a seed, so
that the same config, the same seed and the same version of this file give the same bytes.

World
    Two parents, A (cultivated) and B (wild donor): 1:1 gene families whose alleles differ,
    plus genes that only one parent has (PAV).  Loci come either from the real parent CDS
    files (``gene_families.source = parent_cds``) or from random sequences (``synthetic``,
    for unit tests).  With real parents only the families of one side of a locked
    ``sha256`` parity split are simulated, so DEV and HELDOUT never share a family.
    Three introgression lines carry B segments on the A background: a ``BB`` core with
    ``AB`` boundary blocks, together 10 %-25 % of the genome.

Expression
    Base abundance ~ log-normal with the parameters fitted to the public tomato matrices
    (``fit_empirical_expression.py``), allele shares in ``AB`` loci, 10 % of the expressed
    loci with a 2x-8x Condition-B/A fold change (half of them in ``BB`` blocks, half in the
    ``AA`` background), 50 % of the wild PAVs inside ``BB`` blocks truly silent.
    ``ground_truth_counts.tsv`` holds the planted expectation ``E_count(g, s)`` in read pairs;
    the reads are Poisson-log-normally scattered around it.

Reads
    150 bp paired-end, fragment length Normal(300, 40) clamped to [160, 600], every base
    wrong with probability 0.002, 5,000,000 pairs per library by default.

Reference-mismatch regimes (held-out only)
    M1  an expressed second copy at 92 %-98 % identity that is missing from the reference;
    M2  the true alleles carry 0.5 %-2 % extra SNPs/indels relative to the parent CDS;
    M3  the reference model is truncated (20 %-50 % lost), split or merged;
    M4  30 %-70 % of the reads come from an unannotated retained-intron or exon-skipped
        isoform;
    M5  global bias, switched per run (``--m5 on|off``) because it acts on every transcript:
        fragmentation is 3'-biased (the 3' end is covered five times as densely as the 5'
        end) and a transcript yields reads in proportion to its GC amplification efficiency,
        so GC-rich and GC-poor loci are under-sampled relative to their planted abundance.
    Strata M1-M4 are disjoint per locus and listed in ``ground_truth_strata.tsv``.

Locks
    Reads are only produced from a locked dataset when ``--sim-lock-receipt`` names a
    receipt whose ``locked`` is true and whose SHA-256 values match this file and the
    config; a zero-look config additionally needs ``--rules-lock-receipt``, for ``--plan-only``
    as well, because its truth tables are the answer key.  ``--plan-only`` writes every output
    except the reads.  ``--smoke-pairs N`` runs a development config at N pairs for CI,
    without a receipt, and is flagged everywhere.

Outputs, in ``--out-dir``::

    ground_truth_counts.tsv            gene x library, E_count in read pairs
    ground_truth_haplotype_counts.tsv  per transcript (allele, annotated / hidden / isoform)
    ground_truth_deg.tsv               per gene: condition effect, fold change, block class
    ground_truth_segments.tsv          per line: AB / BB blocks, 1-based closed coordinates
    ground_truth_genotypes.tsv         gene x line: AA, AB, BB, A-, -B or --
    ground_truth_strata.tsv            per gene: M1-M4 or NONE, with the planted parameters
    manifest.tsv                       one row per library (6 Condition A vs 6 Condition B)
    reference/                         parent CDS after M3, orthologs.tsv, reference_models.tsv
    fastq/<sample>_R1.fastq.gz, <sample>_R2.fastq.gz
    sim_manifest.json                  seeds, checksums, counts

Standard library only.

 usage: python simulate_divergent_il_rnaseq.py --config configs/dev_sim_01.json --out-dir out
        python simulate_divergent_il_rnaseq.py --config configs/dev_sim_01.json \
               --cds-a M82_T2T.cds.fa --cds-b LA0716_T2T.cds.fa --orthologs orthologs.tsv \
               --out-dir DEV-SIM-01 --sim-lock-receipt tasks/verified/M2_sim_lock_receipt.json
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import random
import re
import shutil
import sys
from collections import Counter
from pathlib import Path

BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
STRATA_TOKEN = re.compile(r"\bM([1-5])\b")
CONDITIONS = ("CondA", "CondB")
STRATA = ("M1", "M2", "M3", "M4")
NO_CHROMOSOME = 10 ** 6
MIN_MODEL_BP = 150            # Track A drops CDS shorter than 90 bp; keep M3 models above that
TABLE_HEADER = re.compile(r"\[([A-Za-z0-9_\-]+)=([^\]]*)\]")

# values BENCHMARK_PROTOCOL.md v1.3-final locks; a config that departs from them is refused
LOCKED_READS = {"layout": "paired", "read_length": 150, "fragment_mean": 300, "fragment_sd": 40,
                "fragment_min": 160, "fragment_max": 600, "error_rate": 0.002, "reads_per_library": 5_000_000}
LOCKED_DESIGN = {"replicates": 2, "n_introgression_configs": 3, "deg_fraction": 0.10,
                 "deg_fold_min": 2.0, "deg_fold_max": 8.0, "bb_pav_zero_fraction": 0.5}
LOCKED_STRATA = {
    "M1": {"locus_fraction": 0.03, "identity_min": 0.92, "identity_max": 0.98},
    "M2": {"allele_fraction": 0.10, "extra_rate_min": 0.005, "extra_rate_max": 0.02},
    "M3": {"model_fraction": 0.05, "structural_loss_min": 0.20, "structural_loss_max": 0.50},
    "M4": {"locus_fraction": 0.05, "alt_share_min": 0.30, "alt_share_max": 0.70},
}
INTROGRESSED_RANGE = (0.10, 0.25)


class SimError(Exception):
    """A config, an input or a run the generator refuses."""


# --------------------------------------------------------------------- helpers

def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def unit_interval(value: float) -> float:
    """A probability with rounding noise removed (binomialvariate rejects p > 1)."""
    return min(1.0, max(0.0, value))


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def chrom_number(name: str) -> int | None:
    """The chromosome as an integer when its name has one (chr01, 1, Chr1); else None."""
    match = re.search(r"\d+", name or "")
    return int(match.group()) if match else None


def natural_chrom(name: str) -> tuple:
    number = chrom_number(name)
    return (0, number, "") if number is not None else (1, 0, name)


def random_sequence(rng: random.Random, length: int) -> str:
    return "".join(rng.choices(BASES, k=length))


def substitute(seq: str, rate: float, rng: random.Random) -> str:
    """Every base wrong with the given probability (always a different base)."""
    if rate <= 0.0:
        return seq
    return "".join(base if rng.random() >= rate else rng.choice([b for b in BASES if b != base]) for base in seq)


def extra_variants(seq: str, rate: float, rng: random.Random, indel_fraction: float = 0.15,
                   indel_max: int = 6) -> str:
    """SNPs at ``rate`` plus small indels (``indel_fraction`` of the events): the M2 allele."""
    edits, i, n = [], 0, len(seq)
    while i < n:
        if rng.random() < rate:
            if rng.random() < indel_fraction:
                length = min(rng.randint(1, indel_max), n - i)
                if rng.random() < 0.5:
                    edits.append((i, length, ""))
                    i += length
                    continue
                edits.append((i, 0, random_sequence(rng, length)))
            else:
                edits.append((i, 1, rng.choice([b for b in BASES if b != seq[i]])))
        i += 1
    for pos, removed, inserted in reversed(edits):
        seq = seq[:pos] + inserted + seq[pos + removed:]
    return seq


def write_tsv(path: Path, header: list[str], rows) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def read_table(path: Path, columns: tuple[str, ...]) -> list[dict]:
    try:
        with open(path, encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            missing = [name for name in columns if name not in (reader.fieldnames or [])]
            if missing:
                raise SimError(f"{path.name}: missing column(s) {missing}")
            return [row for row in reader if any((value or "").strip() for value in row.values())]
    except OSError as exc:
        raise SimError(f"cannot read {path} ({exc})") from None


# --------------------------------------------------------------------- config

def load_config(path: Path) -> dict:
    try:
        config = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise SimError(f"{path.name}: cannot read the config ({exc})") from None
    for key in ("config_id", "seed", "gene_families", "design", "expression", "reads"):
        if key not in config:
            raise SimError(f"{path.name}: missing {key!r}")
    for key in ("enable_m1_m4", "enable_m5"):
        if not isinstance(config.get(key), bool):
            raise SimError(f"{path.name}: {key!r} must be true or false")
    return config


def strata_in(path: Path) -> list[str]:
    """Mismatch tokens (M1..M5) that occur as words anywhere in the config file."""
    return sorted({f"M{m}" for m in STRATA_TOKEN.findall(path.read_text(encoding="utf-8"))},
                  key=lambda s: int(s[1:]))


def validate_config(config: dict, path: Path) -> dict:
    """Refuse a config that departs from the locked benchmark design; fill defaults."""
    where = path.name
    if not isinstance(config["seed"], int):
        raise SimError(f"{where}: seed must be an integer")
    reads = config["reads"]
    for key, value in LOCKED_READS.items():
        if reads.get(key, value) != value:
            raise SimError(f"{where}: reads.{key} is locked to {value!r} by the benchmark, got {reads.get(key)!r}")
    reads.update(LOCKED_READS)
    design, expression = config["design"], config["expression"]
    if design.get("conditions") != list(CONDITIONS):
        raise SimError(f"{where}: design.conditions must be exactly {list(CONDITIONS)}")
    for key in ("replicates", "n_introgression_configs"):
        if design.get(key) != LOCKED_DESIGN[key]:
            raise SimError(f"{where}: design.{key} is locked to {LOCKED_DESIGN[key]!r} by the benchmark, got {design.get(key)!r}")
    for key in ("deg_fraction", "deg_fold_min", "deg_fold_max", "bb_pav_zero_fraction"):
        if expression.get(key) != LOCKED_DESIGN[key]:
            raise SimError(f"{where}: expression.{key} is locked to {LOCKED_DESIGN[key]!r} by the benchmark, "
                           f"got {expression.get(key)!r}")
    target = design.get("introgressed_fraction_target", 0.15)
    if not INTROGRESSED_RANGE[0] <= target <= INTROGRESSED_RANGE[1]:
        raise SimError(f"{where}: design.introgressed_fraction_target must lie in {INTROGRESSED_RANGE}")
    if not 0.0 < design.get("boundary_fraction", 0.15) < 0.5:
        raise SimError(f"{where}: design.boundary_fraction must lie in (0, 0.5)")
    lines = design.get("introgression_configs") or []
    if len(lines) != LOCKED_DESIGN["n_introgression_configs"]:
        raise SimError(f"{where}: the benchmark locks {LOCKED_DESIGN['n_introgression_configs']} introgression configs")
    names = [line.get("name") for line in lines]
    if len(set(names)) != len(names) or not all(names):
        raise SimError(f"{where}: introgression configs need distinct names")
    if not 0.0 <= expression.get("low_abundance_fraction", 0.0) <= 1.0 or expression.get("low_abundance_shift_log", 0.0) < 0:
        raise SimError(f"{where}: expression.low_abundance_fraction must lie in [0, 1] and low_abundance_shift_log must not be negative")
    for key in ("replicate_log_sd", "nb_dispersion", "allele_log_ratio_sd"):
        if expression.get(key, 0.0) < 0:
            raise SimError(f"{where}: expression.{key} must not be negative")
    if expression.get("base_tpm_log_sd", 0.0) <= 0:
        raise SimError(f"{where}: expression.base_tpm_log_sd must be positive")
    source = config["gene_families"].get("source")
    if source not in ("parent_cds", "synthetic"):
        raise SimError(f"{where}: gene_families.source must be parent_cds or synthetic")
    if source == "parent_cds":
        split = config["gene_families"].get("split") or {}
        if split.get("rule") != "sha256_parity" or not split.get("salt") or split.get("side") not in ("DEV", "HELDOUT"):
            raise SimError(f"{where}: gene_families.split needs rule 'sha256_parity', a salt and side DEV or HELDOUT")
    else:
        gf = config["gene_families"]
        for key in ("n_shared", "n_pav_a", "n_pav_b", "cds_length_min", "cds_length_max"):
            if not isinstance(gf.get(key), int):
                raise SimError(f"{where}: gene_families.{key} must be an integer")
        if gf["cds_length_min"] < MIN_MODEL_BP:
            raise SimError(f"{where}: gene_families.cds_length_min must be at least {MIN_MODEL_BP}")
        if gf["cds_length_min"] > gf["cds_length_max"]:
            raise SimError(f"{where}: need cds_length_min <= cds_length_max")
        if not 0.25 <= gf.get("gc_min", 0.5) <= gf.get("gc_max", 0.5) <= 0.75:
            raise SimError(f"{where}: gene_families.gc_min / gc_max must satisfy 0.25 <= gc_min <= gc_max <= 0.75")
        if not config.get("genome", {}).get("n_chromosomes", 0) >= 3:
            raise SimError(f"{where}: genome.n_chromosomes must be at least 3")

    m1_m4, m5 = config.get("m1_m4") or {}, config.get("m5") or {}
    if str(config["config_id"]).upper().startswith("DEV") or path.name.startswith("dev_"):
        if config["enable_m1_m4"] or config["enable_m5"]:
            raise SimError(f"{where}: a development config must keep enable_m1_m4 and enable_m5 false")
        if m1_m4 or m5 or strata_in(path):
            raise SimError(f"{where}: a development config must not contain a reference mismatch or any of M1-M5")
    elif str(config["config_id"]).upper().startswith("HELDOUT") or path.name.startswith("heldout_"):
        if not (config["enable_m1_m4"] and config["enable_m5"]):
            raise SimError(f"{where}: a held-out config must enable M1-M4 and the M5 switch, the benchmark locks all five regimes")
    if config["enable_m1_m4"]:
        for stratum, locked in LOCKED_STRATA.items():
            for key, value in locked.items():
                got = (m1_m4.get(stratum) or {}).get(key)
                if got != value:
                    raise SimError(f"{where}: m1_m4.{stratum}.{key} is locked to {value!r} by the benchmark, got {got!r}")
    if config["enable_m5"]:
        if m5.get("default_state") not in ("ON", "OFF"):
            raise SimError(f"{where}: m5.default_state must be ON or OFF")
        if not (m5.get("three_prime_to_five_prime_ratio", 0.0) > 1.0 and 0.0 < m5.get("gc_sd", 0.0) < 0.5):
            raise SimError(f"{where}: m5 needs three_prime_to_five_prime_ratio > 1 and 0 < gc_sd < 0.5")
    return config


def resolve_m5(config: dict, requested: str | None) -> str:
    """The global bias state of the run: a development config is always M5-OFF."""
    if not config["enable_m5"]:
        if requested == "on":
            raise SimError(f"{config['config_id']}: enable_m5 is false, --m5 on is refused")
        return "OFF"
    return requested.upper() if requested else config["m5"]["default_state"]


def effective_config(config: dict, smoke_pairs: int | None) -> dict:
    """The config as run: ``--smoke-pairs`` replaces the depth and flags the run."""
    if smoke_pairs is None:
        return config
    out = json.loads(json.dumps(config))
    out["reads"]["reads_per_library"] = smoke_pairs
    out["smoke_run"] = True
    return out


def check_locks(config: dict, config_path: Path, smoke: bool, sim_receipt: Path | None,
                rules_receipt: Path | None) -> dict:
    """Reads come only from locked files; see the module docstring."""
    if smoke:
        return {"mode": "smoke"}
    checks = {}
    if config.get("locked_dataset"):
        if not sim_receipt:
            raise SimError(f"{config['config_id']}: reads need --sim-lock-receipt (a verified "
                           "M2_sim_lock_receipt.json); use --plan-only or --smoke-pairs without it")
        receipt = read_receipt(sim_receipt, "simulator lock")
        files = receipt.get("files") or {}
        if (files.get("generator") or {}).get("sha256") != sha256_file(Path(__file__).resolve()):
            raise SimError(f"{sim_receipt.name}: the generator SHA-256 in the receipt does not match this file")
        entry = (files.get("configs") or {}).get(config["config_id"]) or {}
        if entry.get("sha256") != sha256_file(config_path):
            raise SimError(f"{sim_receipt.name}: the config SHA-256 of {config['config_id']} does not match {config_path.name}")
        checks["sim_lock_receipt"] = {"path": sim_receipt.name, "sha256": sha256_file(sim_receipt),
                                      "locked_commit": receipt.get("commit_sha")}
    if config.get("zero_look"):
        if not rules_receipt:
            raise SimError(f"{config['config_id']}: reads need --rules-lock-receipt (a verified "
                           "M2_rules_lock_receipt.json); a zero-look dataset is a one-shot run")
        receipt = read_receipt(rules_receipt, "rules lock")
        checks["rules_lock_receipt"] = {"path": rules_receipt.name, "sha256": sha256_file(rules_receipt),
                                        "locked_commit": receipt.get("commit_sha")}
    return checks


def read_receipt(path: Path, what: str) -> dict:
    try:
        receipt = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise SimError(f"{path}: cannot read the {what} receipt ({exc})") from None
    if receipt.get("locked") is not True:
        raise SimError(f"{path.name}: the {what} receipt is not locked")
    return receipt


# --------------------------------------------------------------------- loci

def parse_header(header: str) -> tuple[str, str, int | None, int | None]:
    """(gene id, chromosome, start, end) from a CDS header.

    ``id|chr|start|end|strand|length`` (the M82_T2T / LA0716_T2T headers), NCBI bracketed
    qualifiers and plain ids are understood; coordinates are 1-based and closed.
    """
    name = header.split()[0]
    if "|" in name:
        parts = name.split("|")
        if len(parts) >= 4 and parts[2].isdigit() and parts[3].isdigit():
            return parts[0], parts[1], int(parts[2]), int(parts[3])
        return parts[0], "", None, None
    quals = dict(TABLE_HEADER.findall(header))
    numbers = [int(n) for n in re.findall(r"\d+", quals.get("location", ""))]
    chrom = quals.get("chromosome") or ""
    if chrom and numbers:
        return name, chrom, min(numbers), max(numbers)
    return name, "", None, None


def read_cds(path: Path) -> list[dict]:
    """Records of a CDS fasta in file order: id, seq, chrom, start, end."""
    opener = gzip.open if path.suffix == ".gz" else open
    records, seen, header, chunks = [], set(), None, []

    def store() -> None:
        nonlocal header
        if header is None:
            return
        gene_id, chrom, start, end = parse_header(header)
        seq = clean_sequence("".join(chunks))
        if "|" in gene_id or not gene_id or not seq:
            raise SimError(f"{path.name}: unusable record for {gene_id!r}")
        if gene_id in seen:
            raise SimError(f"{path.name}: duplicate gene id {gene_id}")
        seen.add(gene_id)
        records.append({"id": gene_id, "seq": seq, "len": len(seq), "chrom": chrom, "start": start, "end": end})

    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.startswith(">"):
                    store()
                    header, chunks = line[1:].strip(), []
                elif line.strip():
                    chunks.append(line.strip())
        store()
    except OSError as exc:
        raise SimError(f"cannot read {path} ({exc})") from None
    if not records:
        raise SimError(f"{path.name}: no FASTA records")
    return records


def clean_sequence(seq: str) -> str:
    """Upper case, stop marks and gaps dropped, anything but A/C/G/T read as N."""
    return "".join(char if char in "ACGT" else "N" for char in seq.upper() if char.isalpha())


def side_of(family: str, salt: str) -> str:
    """The locked family split: even first byte of SHA-256(salt|family) is DEV, odd is HELDOUT."""
    return "DEV" if hashlib.sha256(f"{salt}|{family}".encode("utf-8")).digest()[0] % 2 == 0 else "HELDOUT"


def new_locus(gene_id: str, kind: str, id_a: str | None, id_b: str | None, seq_a: str | None, seq_b: str | None,
              chrom: str, start: int | None, end: int | None) -> dict:
    return {"id": gene_id, "kind": kind, "id_a": id_a, "id_b": id_b, "seq_a": seq_a, "seq_b": seq_b,
            "len_a": len(seq_a or ""), "len_b": len(seq_b or ""), "chrom": chrom, "start": start, "end": end}


def synthetic_loci(config: dict) -> list[dict]:
    """Random-sequence families: shared, A-only and B-only genes, interleaved along the genome."""
    gf, seed = config["gene_families"], config["seed"]
    rng = random.Random(f"{seed}|{config['config_id']}|synthetic")
    columns = [["shared"] * gf["n_shared"], ["pav_a"] * gf["n_pav_a"], ["pav_b"] * gf["n_pav_b"]]
    kinds = [column[rank] for rank in range(max((len(column) for column in columns), default=0))
             for column in columns if rank < len(column)]
    loci = []
    for index, kind in enumerate(kinds):
        gene_id = f"SIM{index + 1:06d}"
        length = rng.randrange(gf["cds_length_min"], gf["cds_length_max"] + 1) // 3 * 3
        gc = rng.uniform(gf.get("gc_min", 0.5), gf.get("gc_max", 0.5))
        seq = "".join(rng.choices(BASES, cum_weights=[(1 - gc) / 2, 0.5, (1 + gc) / 2, 1.0], k=length))
        if kind == "shared":
            rate = rng.uniform(gf["allele_snp_rate_min"], gf["allele_snp_rate_max"])
            seq_a, seq_b = seq, substitute(seq, rate, rng)
        elif kind == "pav_a":
            seq_a, seq_b = seq, None
        else:
            seq_a, seq_b = None, seq
        loci.append(new_locus(gene_id, kind, f"{gene_id}_A" if seq_a is not None else None,
                              f"{gene_id}_B" if seq_b is not None else None, seq_a, seq_b, "", None, None))
    if not loci:
        raise SimError(f"{config['config_id']}: no gene families")
    per_chrom = math.ceil(len(loci) / config["genome"]["n_chromosomes"])
    for i, locus in enumerate(loci):
        locus["chrom"] = f"chr{i // per_chrom + 1}"
        locus["start"] = 1000 + 3000 * (i % per_chrom)
        locus["end"] = locus["start"] + max(locus["len_a"], locus["len_b"]) - 1
    return loci


def parent_cds_loci(config: dict, cds_a: Path, cds_b: Path, orthologs: Path,
                    homolog_links: Path | None, meta_a: Path | None = None,
                    meta_b: Path | None = None) -> tuple[list[dict], list[dict], list[dict]]:
    """Loci of one side of the family split, from the real parent CDS and the Track-A table."""
    split = config["gene_families"]["split"]
    recs_a, recs_b = read_cds(cds_a), read_cds(cds_b)
    by_a, by_b = {rec["id"]: rec for rec in recs_a}, {rec["id"]: rec for rec in recs_b}
    if set(by_a) & set(by_b):
        raise SimError(f"{cds_a.name} / {cds_b.name}: gene ids occur in both parents")
    rows = read_table(orthologs, ("m82_id", "la_id", "chr", "start", "end", "tier"))
    pairs, a_coords, b_coords = [], {}, {}
    if meta_a:
        for mrow in read_table(meta_a, ("gene_id", "chr", "start", "end")):
            a_coords[mrow["gene_id"].strip()] = (mrow["chr"].strip(), mrow["start"].strip(), mrow["end"].strip())
    if meta_b:
        for mrow in read_table(meta_b, ("gene_id", "chr", "start", "end")):
            b_coords[mrow["gene_id"].strip()] = (mrow["chr"].strip(), mrow["start"].strip(), mrow["end"].strip())
    for row in rows:
        m82_id, la_id = row["m82_id"].strip(), row["la_id"].strip()
        if m82_id and m82_id not in by_a:
            raise SimError(f"{orthologs.name}: {m82_id} is not in {cds_a.name}")
        if la_id and la_id not in by_b:
            raise SimError(f"{orthologs.name}: {la_id} is not in {cds_b.name}")
        if m82_id and la_id:
            pairs.append((m82_id, la_id))
        if m82_id and row["chr"].strip() and row["start"].strip().isdigit() and row["end"].strip().isdigit():
            a_coords[m82_id] = (row["chr"].strip(), row["start"].strip(), row["end"].strip())
    if not pairs:
        raise SimError(f"{orthologs.name}: no 1:1 ortholog pairs")
    if len({a for a, _ in pairs}) != len(pairs) or len({b for _, b in pairs}) != len(pairs):
        raise SimError(f"{orthologs.name}: orthology must be 1:1")
    links = {}
    if homolog_links:
        links = {row["la_id"].strip(): row["m82_id"].strip()
                 for row in read_table(homolog_links, ("la_id", "m82_id"))}
    paired_a, paired_b = {a for a, _ in pairs}, {b for _, b in pairs}

    def located(rec: dict, table: tuple[str, str, str]) -> tuple[str, int, int]:
        if table and table[1].isdigit() and table[2].isdigit():
            chrom, start, end = table[0], int(table[1]), int(table[2])
        else:
            chrom, start, end = rec["chrom"], rec["start"], rec["end"]
        if not chrom or not isinstance(start, int) or not isinstance(end, int):
            raise SimError(f"{rec['id']}: no chromosome coordinates (ortholog table, --meta-a/--meta-b, or CDS header)")
        return chrom, start, end

    candidates = []
    for m82_id, la_id in pairs:
        chrom, start, end = located(by_a[m82_id], a_coords.get(m82_id, ("", "", "")))
        locus = new_locus(m82_id, "shared", m82_id, la_id, by_a[m82_id]["seq"], by_b[la_id]["seq"], chrom, start, end)
        locus["la_chrom"] = by_b[la_id]["chrom"] or b_coords.get(la_id, ("", "", ""))[0]
        candidates.append(locus)
    for rec in recs_a:
        if rec["id"] not in paired_a:
            chrom, start, end = located(rec, a_coords.get(rec["id"], ("", "", "")))
            candidates.append(new_locus(rec["id"], "pav_a", rec["id"], None, rec["seq"], None, chrom, start, end))
    for rec in recs_b:
        if rec["id"] not in paired_b:
            kind = "linked_b" if links.get(rec["id"]) in by_a else "pav_b"
            chrom, start, end = located(rec, b_coords.get(rec["id"], ("", "", "")))
            candidates.append(new_locus(rec["id"], kind, None, rec["id"], None, rec["seq"], chrom, start, end))
    for locus in candidates:
        locus["family"] = links[locus["id"]] if locus["kind"] == "linked_b" else locus["id"]
    loci = [locus for locus in candidates if side_of(locus["family"], split["salt"]) == split["side"]]
    loci.sort(key=lambda l: (natural_chrom(l["chrom"]), l["start"], l["id"]))
    if len(loci) < 30:
        raise SimError(f"{config['config_id']}: only {len(loci)} loci on the {split['side']} side of the split")
    return loci, recs_a, recs_b


def finish_loci(loci: list[dict]) -> None:
    for locus in loci:
        locus.setdefault("family", locus["id"])
        locus["chrom_no"] = chrom_number(locus["chrom"])
        if locus["chrom_no"] is None:
            locus["chrom_no"] = NO_CHROMOSOME       # unplaced: never inside an introgression block
        locus["orthogroup"] = {"shared": f"ORTHO_1TO1:{locus['id']}", "pav_a": f"PAV_A:{locus['id']}",
                               "pav_b": f"PAV_B:{locus['id']}",
                               "linked_b": f"HOMOLOG_LINKED:{locus['family']}"}[locus["kind"]]
        locus["homology_class"] = {"shared": "ONE_TO_ONE", "pav_a": "PAV", "pav_b": "PAV",
                                   "linked_b": "ONE_TO_MANY"}[locus["kind"]]


# --------------------------------------------------------------------- genome layout

def build_lines(config: dict, loci: list[dict]) -> list[dict]:
    """Give every introgression config its BB core and AB boundary blocks.

    A segment is a central span of one chromosome, long enough that the line carries
    ``introgressed_fraction_target`` of the genome (by the coordinate span of its genes).  A
    chromosome too small to reach 10 % gets a second segment on the config's secondary
    chromosome.  The outer ``boundary_fraction`` of each segment on both sides is ``AB``.
    """
    design = config["design"]
    spans: dict[int, list[int]] = {}
    for locus in loci:
        if locus["chrom_no"] == NO_CHROMOSOME:
            continue
        low, high = spans.get(locus["chrom_no"], [locus["start"], locus["start"]])
        spans[locus["chrom_no"]] = [min(low, locus["start"]), max(high, locus["end"])]
    genome_bp = sum(hi - lo + 1 for lo, hi in spans.values())
    if not genome_bp:
        raise SimError(f"{config['config_id']}: no gene coordinates to place introgression blocks")
    target, used, lines = design["introgressed_fraction_target"], set(), []
    for line in design["introgression_configs"]:
        primary, secondary = line.get("primary_chromosome"), line.get("secondary_chromosome")
        if primary not in spans:
            raise SimError(f"{line['name']}: primary_chromosome {primary!r} is not a chromosome of this genome")
        if primary in used:
            raise SimError(f"{line['name']}: primary_chromosome {primary!r} is already used by another config")
        if secondary is not None and (secondary not in spans or secondary in used | {primary}):
            raise SimError(f"{line['name']}: secondary_chromosome {secondary!r} must be another, unused chromosome")
        used.add(primary)
        if secondary is not None:
            used.add(secondary)
        segments, fraction = [], 0.0
        for chrom, need in ((primary, target), (secondary, target - fraction)):
            if chrom is None or need <= 1e-9:
                continue
            lo, hi = spans[chrom]
            span = hi - lo + 1
            cover = min(0.95, need * genome_bp / span)
            first = lo + round((0.5 - cover / 2) * span)
            last = min(hi, first + round(cover * span) - 1)
            segments.append((chrom, first, last))
            fraction += (last - first + 1) / genome_bp
        if not INTROGRESSED_RANGE[0] - 1e-9 <= fraction <= INTROGRESSED_RANGE[1] + 1e-9:
            raise SimError(f"{line['name']}: {fraction:.3f} of the genome introgressed, the benchmark locks 10 %-25 %")
        flank, blocks = design["boundary_fraction"], []
        for chrom, first, last in segments:
            width = last - first + 1
            edge = max(1, int(round(width * flank)))
            blocks += [{"chrom": chrom, "start": first, "end": min(last, first + edge - 1), "zygosity": "AB"},
                       {"chrom": chrom, "start": first + edge, "end": last - edge, "zygosity": "BB"},
                       {"chrom": chrom, "start": max(first, last - edge + 1), "end": last, "zygosity": "AB"}]
        lines.append({"name": line["name"], "blocks": blocks, "introgressed_fraction": fraction})
    return lines


def state_of(locus: dict, line: dict) -> str:
    """AA, AB or BB from the Parent-A block coordinates (never from the gene id string)."""
    for block in line["blocks"]:
        if block["chrom"] == locus["chrom_no"] and block["start"] <= locus["start"] <= block["end"]:
            return block["zygosity"]
    return "AA"


def genotype_label(locus: dict, line: dict) -> str:
    """AA, AB, BB, A- (hemizygous A PAV), -B (hemizygous B PAV) or -- (absent)."""
    state = state_of(locus, line)
    if locus["kind"] == "shared":
        return state
    if locus["kind"] == "pav_a":
        return {"AA": "AA", "AB": "A-", "BB": "--"}[state]
    return {"AA": "--", "AB": "-B", "BB": "BB"}[state]


def allele_shares(locus: dict, line: dict) -> tuple[float, float]:
    """(A share, B share) of the locus dosage in this line; PAVs lose half their dosage in AB."""
    label = genotype_label(locus, line)
    simple = {"--": (0.0, 0.0), "AA": (1.0, 0.0), "BB": (0.0, 1.0), "A-": (0.5, 0.0), "-B": (0.0, 0.5)}
    if label in simple:
        return simple[label]
    ratio = math.exp(locus["allele_log_ratio"])
    return ratio / (1.0 + ratio), 1.0 / (1.0 + ratio)


# --------------------------------------------------------------------- expression and strata

def assign_expression(loci: list[dict], config: dict, lines: list[dict]) -> dict:
    """Base abundance, silent wild PAVs, block class and the condition effect."""
    ex, seed = config["expression"], config["seed"]
    rng = random.Random(f"{seed}|{config['config_id']}|expression")
    for locus in loci:
        # the fitted log-normal is conditional on TPM >= 1; the transcripts below that limit get a
        # lower-abundance component so that the expressed fraction of a library matches the fit
        shift = ex["low_abundance_shift_log"] if rng.random() < ex.get("low_abundance_fraction", 0.0) else 0.0
        locus["base"] = math.exp(rng.gauss(ex["base_tpm_log_mean"] - shift, ex["base_tpm_log_sd"]))
        locus["allele_log_ratio"] = rng.gauss(0.0, ex.get("allele_log_ratio_sd", 0.0)) if locus["kind"] == "shared" else 0.0
        locus["deg_fold"], locus["silent"] = 1.0, False
        states = [state_of(locus, line) for line in lines]
        locus["block_class"] = "BB" if "BB" in states else ("AB" if "AB" in states else "AA")
    # the fitted values are TPM: rescale the draws so they sum to one million over the loci
    factor = 1e6 / sum(locus["base"] for locus in loci)
    for locus in loci:
        locus["base"] *= factor
    bb_pav = [locus for locus in loci if locus["kind"] == "pav_b" and locus["block_class"] == "BB"]
    draw = {locus["id"]: rng.random() for locus in bb_pav}
    n_silent = round(len(bb_pav) * ex["bb_pav_zero_fraction"])
    for locus in sorted(bb_pav, key=lambda l: (draw[l["id"]], l["id"]))[:n_silent]:
        locus["base"], locus["silent"] = 0.0, True
    expressed = [locus for locus in loci if not locus["silent"]]
    n_deg = round(len(expressed) * ex["deg_fraction"])
    bb_pool = [locus for locus in expressed if locus["block_class"] == "BB"]
    aa_pool = [locus for locus in expressed if locus["block_class"] == "AA"]
    n_bb = min(len(bb_pool), n_deg // 2 + n_deg % 2)       # odd count: the extra DEG lies in BB
    n_aa = min(len(aa_pool), n_deg - n_bb)
    n_bb = min(len(bb_pool), n_deg - n_aa)
    chosen = rng.sample(bb_pool, n_bb) + rng.sample(aa_pool, n_aa)
    lo, hi = math.log(ex["deg_fold_min"]), math.log(ex["deg_fold_max"])
    for locus in chosen:
        fold = math.exp(rng.uniform(lo, hi))
        locus["deg_fold"] = fold if rng.random() < 0.5 else 1.0 / fold
    return {"n_bb_pav": len(bb_pav), "n_bb_pav_silent": n_silent, "n_deg": len(chosen),
            "n_deg_bb": sum(l["block_class"] == "BB" for l in chosen),
            "n_deg_aa": sum(l["block_class"] == "AA" for l in chosen)}


def assign_strata(loci: list[dict], config: dict) -> dict:
    """Disjoint M1-M4 strata over the expressed loci; development configs keep NONE."""
    for locus in loci:
        locus["stratum"], locus["role"] = "NONE", ""
        for key in ("identity", "hidden_share", "extra_rate", "alt_share", "loss_fraction"):
            locus[key] = 0.0
        for key in ("loss_end", "split_at", "merge_partner", "merged_into"):
            locus[key] = ""
    counts = {stratum: 0 for stratum in STRATA}
    if not config["enable_m1_m4"]:
        return counts
    spec, seed = config["m1_m4"], config["seed"]
    rng = random.Random(f"{seed}|{config['config_id']}|strata")
    expressed = [locus for locus in loci if not locus["silent"]]
    order = rng.sample(expressed, len(expressed))
    sizes = {"M1": round(len(expressed) * spec["M1"]["locus_fraction"]),
             "M2": round(len(expressed) * spec["M2"]["allele_fraction"]),
             "M3": round(len(expressed) * spec["M3"]["model_fraction"]),
             "M4": round(len(expressed) * spec["M4"]["locus_fraction"])}
    cursor = 0
    for stratum in STRATA:
        for locus in order[cursor:cursor + sizes[stratum]]:
            locus["stratum"] = locus["role"] = stratum
            counts[stratum] += 1
        cursor += sizes[stratum]
    loss_lo, loss_hi = spec["M3"]["structural_loss_min"], spec["M3"]["structural_loss_max"]
    for locus in expressed:
        if locus["stratum"] == "M1":
            locus["identity"] = rng.uniform(spec["M1"]["identity_min"], spec["M1"]["identity_max"])
            locus["hidden_share"] = rng.uniform(0.30, 0.70)
        elif locus["stratum"] == "M2":
            locus["extra_rate"] = rng.uniform(spec["M2"]["extra_rate_min"], spec["M2"]["extra_rate_max"])
        elif locus["stratum"] == "M4":
            locus["alt_share"] = rng.uniform(spec["M4"]["alt_share_min"], spec["M4"]["alt_share_max"])
        elif locus["stratum"] == "M3":
            kind = rng.choices(["truncated", "split", "merged"], [0.5, 0.25, 0.25])[0]
            if kind == "split" and min(length for length in (locus["len_a"], locus["len_b"]) if length) < 2 * MIN_MODEL_BP:
                kind = "truncated"
            locus["role"] = kind
            if kind == "truncated":
                locus["loss_end"] = rng.choice(["5p", "3p"])
                locus["loss_fraction"] = rng.uniform(loss_lo, loss_hi)
            elif kind == "split":
                locus["split_at"] = rng.uniform(0.40, 0.60)
    # a merged model is fused to the nearest untouched shared locus on the same chromosome
    for locus in expressed:
        if locus["role"] != "merged":
            continue
        neighbours = sorted((other for other in loci if other is not locus and other["chrom_no"] == locus["chrom_no"]),
                            key=lambda o: (abs(o["start"] - locus["start"]), o["id"]))
        partner = next((o for o in neighbours if o["kind"] == "shared" and o["stratum"] == "NONE"
                        and not o["merged_into"]), None)
        if partner is None:
            locus["role"], locus["loss_end"] = "truncated", rng.choice(["5p", "3p"])
            locus["loss_fraction"] = rng.uniform(loss_lo, loss_hi)
            continue
        locus["merge_partner"], partner["merged_into"] = partner["id"], locus["id"]
    return counts


def build_transcripts(loci: list[dict], config: dict) -> None:
    """Per allele: the true main transcript, the hidden M1 copy and the M4 isoform."""
    rng = random.Random(f"{config['seed']}|{config['config_id']}|transcripts")
    for locus in loci:
        tx = {}
        for allele in ("a", "b"):
            seq = locus[f"seq_{allele}"]
            if seq is None:
                tx[allele] = None
                continue
            main = extra_variants(seq, locus["extra_rate"], rng) if locus["stratum"] == "M2" else seq
            hidden = substitute(main, 1.0 - locus["identity"], rng) if locus["stratum"] == "M1" else None
            alt = None
            if locus["stratum"] == "M4":
                length = len(main)
                if rng.random() < 0.5 or length < 480:
                    cut = rng.randrange(int(length * 0.25), int(length * 0.75))
                    intron = "GT" + random_sequence(rng, rng.randrange(50, 301) - 2) + "AG"
                    alt, locus["role"] = main[:cut] + intron + main[cut:], "retained_intron"
                else:
                    skip = int(length * rng.uniform(0.10, 0.25))
                    cut = rng.randrange(int(length * 0.2), int(length * 0.8) - skip)
                    alt, locus["role"] = main[:cut] + main[cut + skip:], "exon_skip"
            tx[allele] = {"main": main, "hidden": hidden, "alt": alt}
        locus["tx"] = tx


def reference_models(loci: list[dict]) -> list[tuple[str, str, str, str, str, str]]:
    """(parent, model_id, gene_id, sequence, model_type, partner) of every reference model."""
    by_id = {locus["id"]: locus for locus in loci}
    models = []
    for locus in loci:
        native = [("a", locus["id_a"], locus["seq_a"]), ("b", locus["id_b"], locus["seq_b"])]
        if locus["stratum"] != "M3":
            models += [(parent, model_id, locus["id"], seq, "native", "") for parent, model_id, seq in native if seq]
            continue
        role, partner = locus["role"], by_id.get(locus["merge_partner"])
        for parent, model_id, seq in native:
            if not seq:
                continue
            length = len(seq)
            if role == "truncated":
                loss = int(length * min(locus["loss_fraction"], (length - MIN_MODEL_BP) / length))
                kept = seq[loss:] if locus["loss_end"] == "5p" else seq[:length - loss]
                models.append((parent, model_id, locus["id"], kept, f"truncated_{locus['loss_end']}", ""))
            elif role == "split":
                at = min(max(int(length * locus["split_at"]), MIN_MODEL_BP), length - MIN_MODEL_BP)
                models.append((parent, model_id, locus["id"], seq[:at], "split_part1", ""))
                models.append((parent, model_id + "_M3P2", locus["id"], seq[at:], "split_part2", ""))
            elif role == "merged" and partner is not None:
                tail = partner[f"seq_{parent}"]
                if tail is None:                      # the partner has no allele of this parent: use its other CDS
                    tail = partner["seq_a"] or partner["seq_b"]
                models.append((parent, model_id, locus["id"], seq + tail, "merged", partner["id"]))
            else:
                models.append((parent, model_id, locus["id"], seq, "native", ""))
    return models


# --------------------------------------------------------------------- world

def build_world(config: dict, config_path: Path, cds_a: Path | None = None, cds_b: Path | None = None,
                orthologs: Path | None = None, homolog_links: Path | None = None,
                meta_a: Path | None = None, meta_b: Path | None = None) -> dict:
    """Everything a run needs except reads: loci, lines, strata and the truth counts."""
    records, orthologs_input = None, None
    if config["gene_families"]["source"] == "synthetic":
        loci = synthetic_loci(config)
    else:
        if not (cds_a and cds_b and orthologs):
            raise SimError("a parent_cds config needs --cds-a, --cds-b and --orthologs")
        loci, recs_a, recs_b = parent_cds_loci(config, cds_a, cds_b, orthologs, homolog_links, meta_a, meta_b)
        records, orthologs_input = {"a": recs_a, "b": recs_b}, orthologs
    finish_loci(loci)
    lines = build_lines(config, loci)
    samples = [{"sample": f"{config['config_id']}_{line['name']}_{condition}_r{replicate}",
                "line": line["name"], "condition": condition, "replicate": replicate}
               for line in lines for condition in CONDITIONS for replicate in range(1, config["design"]["replicates"] + 1)]
    counts = assign_expression(loci, config, lines)
    strata = assign_strata(loci, config)
    build_transcripts(loci, config)
    by_name = {line["name"]: line for line in lines}
    truth = {sample["sample"]: expected_counts(loci, config, sample, by_name[sample["line"]]) for sample in samples}
    world = {"config": config, "config_path": config_path, "loci": loci, "lines": lines, "samples": samples,
             "truth": truth, "strata": strata, "records": records, "orthologs_input": orthologs_input, **counts}
    return world


def expected_counts(loci: list[dict], config: dict, sample: dict, line: dict) -> list[tuple[float, float]]:
    """(E_A, E_B) per locus: the planted read pairs of each allele in this library.

    Replicate libraries differ by a log-normal draw that belongs to the truth; only the
    read sampling scatters around it.
    """
    ex, depth, seed = config["expression"], config["reads"]["reads_per_library"], config["seed"]
    rng = random.Random(f"{seed}|{config['config_id']}|{sample['sample']}|E")
    sigma = ex.get("replicate_log_sd", 0.0)
    raw, shares = [], []
    for locus in loci:
        share_a, share_b = allele_shares(locus, line)
        fold = locus["deg_fold"] if sample["condition"] == "CondB" else 1.0
        noise = math.exp(rng.gauss(0.0, sigma)) if sigma > 0 and share_a + share_b > 0 else 1.0
        raw.append(locus["base"] * (share_a + share_b) * fold * noise)
        shares.append((share_a, share_b))
    total = sum(raw)
    scale = depth / total if total else 0.0
    out = []
    for value, (share_a, share_b) in zip(raw, shares):
        dosage = share_a + share_b
        out.append((value * scale * share_a / dosage, value * scale * share_b / dosage) if dosage else (0.0, 0.0))
    return out


def transcript_expectations(locus: dict, e_allele: float) -> list[tuple[str, str, float]]:
    """(transcript_type, role, E_count) of the transcripts of one allele; E in read pairs."""
    if e_allele <= 0.0:
        return []
    hidden_share = locus["hidden_share"] if locus["stratum"] == "M1" else 0.0
    alt_share = locus["alt_share"] if locus["stratum"] == "M4" else 0.0
    annotated = e_allele * (1.0 - hidden_share) * (1.0 - alt_share)
    alt = e_allele * (1.0 - hidden_share) * alt_share
    hidden = e_allele * hidden_share
    return [("annotated", "main", annotated), ("alt_isoform", locus["role"], alt),
            ("hidden_copy", "unannotated_paralog", hidden)]


# --------------------------------------------------------------------- reads

def gc_weight(seq: str, gc_optimum: float, gc_sd: float) -> float:
    """GC amplification efficiency of a transcript (1 at the optimum, 0 far from it)."""
    if not seq:
        return 1.0
    gc = (seq.count("G") + seq.count("C")) / len(seq)
    return math.exp(-((gc - gc_optimum) ** 2) / (2.0 * gc_sd * gc_sd))


def draw_fragment(seq: str, rng: random.Random, three_prime_to_five_prime_ratio: float | None) -> str:
    """One fragment: Normal(300, 40) clamped to [160, 600], uniformly placed, or 3'-biased under M5-ON.

    With a ratio r the start density grows as ``exp(beta * x)`` along the transcript, so the
    3' end is covered r times as densely as the 5' end.
    """
    length = len(seq)
    flen = min(max(round(rng.gauss(LOCKED_READS["fragment_mean"], LOCKED_READS["fragment_sd"])),
                   LOCKED_READS["fragment_min"]), LOCKED_READS["fragment_max"])
    if flen >= length:
        return seq
    span = length - flen + 1
    if three_prime_to_five_prime_ratio is None:
        start = rng.randrange(span)
    else:
        beta = math.log(three_prime_to_five_prime_ratio)
        start = min(span - 1, int(math.log1p(rng.random() * math.expm1(beta)) / beta * span))
    return seq[start:start + flen]


def _draw_binomial(rng: random.Random, n: int, p: float) -> int:
    """Python 3.11+ deterministic binomial draw (uses native 3.12+ binomialvariate when available)."""
    if n <= 0 or p <= 0.0:
        return 0
    if p >= 1.0:
        return n
    if hasattr(rng, "binomialvariate"):
        return rng.binomialvariate(n, p)
    if n <= 64:
        return sum(1 for _ in range(n) if rng.random() < p)
    mu = n * p
    if mu < 10.0 or n * (1.0 - p) < 10.0:
        flip = p > 0.5
        lam = n * (1.0 - p) if flip else mu
        L = math.exp(-lam)
        k, prod = 0, 1.0
        while prod > L:
            k += 1
            prod *= rng.random()
        val = min(n, k - 1)
        return n - val if flip else val
    sd = math.sqrt(mu * (1.0 - p))
    return max(0, min(n, int(round(rng.gauss(mu, sd)))))


def with_errors(seq: str, rng: random.Random) -> str:
    """Every base wrong with probability 0.002 (a different base each time)."""
    n_errors = _draw_binomial(rng, len(seq), LOCKED_READS["error_rate"])
    if not n_errors:
        return seq
    chars = list(seq)
    for pos in rng.sample(range(len(chars)), n_errors):
        chars[pos] = rng.choice([b for b in BASES if b != chars[pos]])
    return "".join(chars)


def simulate_library(world: dict, sample: dict, fastq_dir: Path, m5_state: str) -> dict:
    """Write the two FASTQ files of one library; return read counts and a content hash."""
    config, loci = world["config"], world["loci"]
    line = next(l for l in world["lines"] if l["name"] == sample["line"])
    truth = world["truth"][sample["sample"]]
    seed, name = config["seed"], sample["sample"]
    rng = random.Random(f"{seed}|{config['config_id']}|{name}|reads")
    dispersion = config["expression"].get("nb_dispersion", 0.0)
    sigma = math.sqrt(math.log1p(dispersion)) if dispersion > 0 else 0.0
    m5 = config.get("m5") or {}
    biased = m5_state == "ON"
    ratio = m5["three_prime_to_five_prime_ratio"] if biased else None
    gc_optimum, gc_sd = m5.get("gc_optimum", 0.40), m5.get("gc_sd", 0.10)
    weights, allele_weights = [], []
    for locus, (e_a, e_b) in zip(loci, truth):
        # M5-ON: a transcript yields reads in proportion to its GC amplification efficiency, so
        # GC-rich and GC-poor loci are under-sampled relative to their planted abundance
        w_a = gc_weight((locus["tx"]["a"] or {"main": ""})["main"], gc_optimum, gc_sd) if biased else 1.0
        w_b = gc_weight((locus["tx"]["b"] or {"main": ""})["main"], gc_optimum, gc_sd) if biased else 1.0
        total = e_a * w_a + e_b * w_b
        allele_weights.append((w_a, w_b))
        weights.append(total * (math.exp(rng.gauss(0.0, sigma)) if sigma > 0 and total > 0 else 1.0) if total > 0 else 0.0)
    total_pairs = config["reads"]["reads_per_library"]
    remaining, weight_left = total_pairs, sum(weights)
    read_len = LOCKED_READS["read_length"]
    quality = "I" * read_len
    digest, n_fragments, counter = hashlib.sha256(), 0, 0
    paths = [fastq_dir / f"{name}_{mate}.fastq.gz" for mate in ("R1", "R2")]
    with open(paths[0], "wb") as raw1, open(paths[1], "wb") as raw2, \
            gzip.GzipFile(filename=paths[0].name, mode="wb", fileobj=raw1, mtime=0) as r1, \
            gzip.GzipFile(filename=paths[1].name, mode="wb", fileobj=raw2, mtime=0) as r2:
        for locus, (e_a, e_b), (w_a, w_b), weight in zip(loci, truth, allele_weights, weights):
            if weight <= 0.0 or not remaining:
                continue
            n_gene = _draw_binomial(rng, remaining, unit_interval(weight / weight_left))
            remaining -= n_gene
            weight_left -= weight
            if not n_gene:
                continue
            biased_a = e_a * w_a
            n_a = _draw_binomial(rng, n_gene, unit_interval(biased_a / (biased_a + e_b * w_b))) if e_a > 0 and e_b > 0 \
                else (n_gene if e_a > 0 else 0)
            for allele, n_allele in (("a", n_a), ("b", n_gene - n_a)):
                if not n_allele:
                    continue
                tx = locus["tx"][allele]
                n_hidden = _draw_binomial(rng, n_allele, unit_interval(locus["hidden_share"])) if tx["hidden"] else 0
                n_annotated = n_allele - n_hidden
                n_alt = _draw_binomial(rng, n_annotated, unit_interval(locus["alt_share"])) if tx["alt"] else 0
                for seq, count in ((tx["main"], n_annotated - n_alt), (tx["alt"], n_alt), (tx["hidden"], n_hidden)):
                    for _ in range(count):
                        fragment = draw_fragment(seq, rng, ratio)
                        mate1, mate2 = with_errors(fragment[:read_len], rng), with_errors(revcomp(fragment[-read_len:]), rng)
                        counter += 1
                        for mate_seq, handle in ((mate1, r1), (mate2, r2)):
                            handle.write(f"@{name}:{counter}\n{mate_seq}\n+\n{quality[:len(mate_seq)]}\n".encode("ascii"))
                            digest.update(mate_seq.encode("ascii"))
                    n_fragments += count
    if n_fragments != total_pairs or remaining:
        raise SimError(f"{name}: wrote {n_fragments} of {total_pairs} read pairs")
    return {"sample": name, "n_pairs": n_fragments, "reads_sha256": digest.hexdigest(),
            "r1": f"fastq/{paths[0].name}", "r2": f"fastq/{paths[1].name}"}


# --------------------------------------------------------------------- outputs

def write_fasta(path: Path, records) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        for name, seq in records:
            handle.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                handle.write(seq[i:i + 60] + "\n")


def write_truth(world: dict, out_dir: Path, m5_state: str, libraries: list[dict]) -> dict:
    config, loci, lines, samples = world["config"], world["loci"], world["lines"], world["samples"]
    smoke = bool(config.get("smoke_run"))
    names = [sample["sample"] for sample in samples]
    written = {}

    def done(name: str) -> None:
        written[name] = sha256_file(out_dir / name)

    def gene_count(locus: dict, e_a: float, e_b: float) -> float:
        # E_count covers the gene's own transcripts; an M1 hidden paralog copy is reported apart
        return (e_a + e_b) * (1.0 - locus["hidden_share"]) if locus["stratum"] == "M1" else e_a + e_b

    write_tsv(out_dir / "ground_truth_counts.tsv", ["gene_id"] + names,
              ([locus["id"]] + [f"{gene_count(locus, *world['truth'][name][i]):.6f}" for name in names]
               for i, locus in enumerate(loci)))
    done("ground_truth_counts.tsv")

    haplotype = []
    for sample in samples:
        for locus, (e_a, e_b) in zip(loci, world["truth"][sample["sample"]]):
            for allele, value in (("A", e_a), ("B", e_b)):
                for transcript_type, role, expected in transcript_expectations(locus, value):
                    if expected > 0:
                        haplotype.append([sample["sample"], locus["id"], allele, transcript_type, role,
                                          f"{expected:.6f}", int(transcript_type != "hidden_copy")])
    write_tsv(out_dir / "ground_truth_haplotype_counts.tsv",
              ["sample_id", "gene_id", "allele", "transcript_type", "role", "E_count", "counted_in_gene_truth"], haplotype)
    done("ground_truth_haplotype_counts.tsv")

    write_tsv(out_dir / "ground_truth_deg.tsv",
              ["gene_id", "orthogroup_id", "homology_class", "kind", "chrom", "start", "end", "block_class", "is_deg",
               "fold_change_condb_over_conda", "log2_fold_change", "truly_zero"],
              ([locus["id"], locus["orthogroup"], locus["homology_class"], locus["kind"], locus["chrom"],
                locus["start"], locus["end"], locus["block_class"], int(locus["deg_fold"] != 1.0),
                f"{locus['deg_fold']:.6f}", f"{math.log2(locus['deg_fold']):.6f}", int(locus["silent"])] for locus in loci))
    done("ground_truth_deg.tsv")

    write_tsv(out_dir / "ground_truth_segments.tsv", ["line", "chrom", "start", "end", "zygosity"],
              ([line["name"], block["chrom"], block["start"], block["end"], block["zygosity"]]
               for line in lines for block in sorted(line["blocks"], key=lambda b: (b["chrom"], b["start"]))))
    done("ground_truth_segments.tsv")

    line_names = [line["name"] for line in lines]
    write_tsv(out_dir / "ground_truth_genotypes.tsv", ["gene_id"] + line_names,
              ([locus["id"]] + [genotype_label(locus, line) for line in lines] for locus in loci))
    done("ground_truth_genotypes.tsv")

    write_tsv(out_dir / "ground_truth_strata.tsv",
              ["gene_id", "stratum", "role", "identity", "hidden_copy_share", "extra_variant_rate", "alt_isoform_share",
               "reference_model_change", "merge_partner", "merged_into", "m5_state"],
              ([locus["id"], locus["stratum"], locus["role"],
                f"{locus['identity']:.6f}" if locus["stratum"] == "M1" else "",
                f"{locus['hidden_share']:.6f}" if locus["stratum"] == "M1" else "",
                f"{locus['extra_rate']:.6f}" if locus["stratum"] == "M2" else "",
                f"{locus['alt_share']:.6f}" if locus["stratum"] == "M4" else "",
                (f"{locus['loss_end']}:{locus['loss_fraction']:.4f}" if locus["role"] == "truncated" else
                 f"at:{locus['split_at']:.4f}" if locus["role"] == "split" else "fused" if locus["role"] == "merged" else ""),
                locus["merge_partner"], locus["merged_into"], m5_state] for locus in loci))
    done("ground_truth_strata.tsv")

    by_sample = {lib["sample"]: lib for lib in libraries}
    write_tsv(out_dir / "manifest.tsv",
              ["sample_id", "line", "condition", "replicate", "m5_state", "smoke_run", "read_pairs", "r1", "r2"],
              ([sample["sample"], sample["line"], sample["condition"], sample["replicate"], m5_state, int(smoke),
                by_sample.get(sample["sample"], {}).get("n_pairs", ""), by_sample.get(sample["sample"], {}).get("r1", ""),
                by_sample.get(sample["sample"], {}).get("r2", "")] for sample in samples))
    done("manifest.tsv")
    return written


def write_reference(world: dict, out_dir: Path) -> dict:
    """The parent CDS a quantifier may see (after M3), the ortholog table and a model list."""
    loci, config = world["loci"], world["config"]
    ref_dir = out_dir / "reference"
    ref_dir.mkdir(parents=True, exist_ok=True)
    models = reference_models(loci)
    edited = {(parent, model_id): seq for parent, model_id, _, seq, _, _ in models}
    if world["records"]:                     # real parents: the complete CDS, with the M3 edits
        records = {"a": [(rec["id"], rec["seq"]) for rec in world["records"]["a"]],
                   "b": [(rec["id"], rec["seq"]) for rec in world["records"]["b"]]}
        for parent in ("a", "b"):
            existing = {rec_id for rec_id, _ in records[parent]}
            fresh = [(model_id, seq) for side, model_id, _, seq, _, _ in models
                     if side == parent and model_id not in existing]
            records[parent] = [(rec_id, edited[(parent, rec_id)] if (parent, rec_id) in edited else seq)
                               for rec_id, seq in records[parent]] + fresh
    else:
        records = {"a": [(model_id, seq) for parent, model_id, _, seq, _, _ in models if parent == "a"],
                   "b": [(model_id, seq) for parent, model_id, _, seq, _, _ in models if parent == "b"]}
    for parent in ("a", "b"):
        write_fasta(ref_dir / f"parent_{parent}.cds.fa", records[parent])
    write_tsv(ref_dir / "reference_models.tsv",
              ["model_id", "gene_id", "parent", "model_type", "length_bp", "merge_partner"],
              ([model_id, gene_id, parent.upper(), model_type, len(seq), partner]
               for parent, model_id, gene_id, seq, model_type, partner in models))
    ortho_path = ref_dir / "orthologs.tsv"
    if world["orthologs_input"]:
        shutil.copyfile(world["orthologs_input"], ortho_path)
    else:
        rows = []
        for locus in loci:
            if locus["kind"] == "shared":
                identity = 1.0 - sum(a != b for a, b in zip(locus["seq_a"], locus["seq_b"])) / locus["len_a"]
                tier = "HIGH" if identity >= 0.85 else "MEDIUM"
                rows.append([locus["id_a"], locus["id_b"], locus["chrom"], locus["start"], locus["end"], tier])
            elif locus["kind"] == "pav_a":
                rows.append([locus["id_a"], "", locus["chrom"], locus["start"], locus["end"], ""])
        write_tsv(ortho_path, ["m82_id", "la_id", "chr", "start", "end", "tier"], rows)
    out = {f"parent_{parent}.cds.fa": sha256_file(ref_dir / f"parent_{parent}.cds.fa") for parent in ("a", "b")}
    out.update({name: sha256_file(ref_dir / name) for name in ("orthologs.tsv", "reference_models.tsv")})
    out["n_models"] = {"a": len(records["a"]), "b": len(records["b"]),
                        "m3_edited": sum(1 for _, _, _, _, model_type, _ in models if model_type != "native")}
    out["model_types"] = dict(Counter(model_type for _, _, _, _, model_type, _ in models))
    return out


def summarize(world: dict) -> dict:
    loci, samples, config = world["loci"], world["samples"], world["config"]
    return {
        "loci": len(loci),
        "by_kind": dict(Counter(locus["kind"] for locus in loci)),
        "families": len({locus["family"] for locus in loci}),
        "truly_zero": sum(locus["silent"] for locus in loci),
        "bb_block_wild_pav": world["n_bb_pav"],
        "bb_block_wild_pav_truly_zero": world["n_bb_pav_silent"],
        "deg_loci": world["n_deg"], "deg_in_bb_blocks": world["n_deg_bb"], "deg_in_aa_background": world["n_deg_aa"],
        "block_class": dict(Counter(locus["block_class"] for locus in loci)),
        "strata": dict(world["strata"]),
        "libraries": len(samples),
        "condition_a": sum(sample["condition"] == "CondA" for sample in samples),
        "condition_b": sum(sample["condition"] == "CondB" for sample in samples),
        "introgressed_fraction": {line["name"]: round(line["introgressed_fraction"], 6) for line in world["lines"]},
        "reads_per_library": config["reads"]["reads_per_library"],
    }


def run(config_path: Path, out_dir: Path, smoke_pairs: int | None = None, m5: str | None = None,
        plan_only: bool = False, sim_receipt: Path | None = None, rules_receipt: Path | None = None,
        cds_a: Path | None = None, cds_b: Path | None = None, orthologs: Path | None = None,
        homolog_links: Path | None = None, meta_a: Path | None = None, meta_b: Path | None = None) -> dict:
    config_path, out_dir = Path(config_path), Path(out_dir)
    base = validate_config(load_config(config_path), config_path)
    m5_state = resolve_m5(base, m5)
    smoke = smoke_pairs is not None
    if smoke and not smoke_pairs > 0:
        raise SimError("--smoke-pairs needs a positive number of read pairs")
    if smoke and base.get("zero_look"):
        raise SimError(f"{base['config_id']}: zero-look dataset, no reads before the rules lock (not even a smoke run)")
    config = effective_config(base, smoke_pairs)
    if plan_only:
        if config.get("zero_look"):
            # the truth tables of a zero-look dataset are its answer key: not before the rules lock
            if not rules_receipt:
                raise SimError(f"{config['config_id']}: --plan-only writes the truth tables, so a zero-look dataset "
                               "needs --rules-lock-receipt even without reads; check the design on the development config")
            read_receipt(rules_receipt, "rules lock")
        locks = {"mode": "plan"}
    else:
        locks = check_locks(config, config_path, smoke, sim_receipt, rules_receipt)
    world = build_world(config, config_path, cds_a, cds_b, orthologs, homolog_links, meta_a, meta_b)
    out_dir.mkdir(parents=True, exist_ok=True)
    libraries = []
    if not plan_only:
        fastq_dir = out_dir / "fastq"
        fastq_dir.mkdir(exist_ok=True)
        libraries = [simulate_library(world, sample, fastq_dir, m5_state) for sample in world["samples"]]
    tables = write_truth(world, out_dir, m5_state, libraries)
    reference = write_reference(world, out_dir)
    inputs = {path.name: sha256_file(path) for path in (cds_a, cds_b, orthologs, homolog_links) if path}
    manifest = {
        "config_id": config["config_id"], "seed": config["seed"], "protocol": config.get("protocol"),
        "zero_look": bool(config.get("zero_look")) and not smoke, "smoke_run": smoke, "plan_only": plan_only,
        "m5_state": m5_state, "enable_m1_m4": config["enable_m1_m4"], "enable_m5": config["enable_m5"],
        "locks": locks,
        "generator": "scripts/sandbox/sim/simulate_divergent_il_rnaseq.py",
        "generator_sha256": sha256_file(Path(__file__).resolve()),
        "config_file": config_path.name, "config_sha256": sha256_file(config_path),
        "effective_config_sha256": sha256_text(json.dumps(config, sort_keys=True)),
        "inputs": inputs,
        "reads": dict(config["reads"]),
        "design": {"conditions": list(CONDITIONS), "replicates": config["design"]["replicates"],
                   "introgression_configs": [{"name": line["name"], "introgressed_fraction": round(line["introgressed_fraction"], 6),
                                              "blocks": line["blocks"]} for line in world["lines"]],
                   "libraries": len(world["samples"])},
        "expression": {key: config["expression"][key] for key in
                       ("base_tpm_log_mean", "base_tpm_log_sd", "low_abundance_fraction",
                        "low_abundance_shift_log", "replicate_log_sd", "nb_dispersion",
                        "allele_log_ratio_sd", "deg_fraction", "deg_fold_min", "deg_fold_max", "bb_pav_zero_fraction")
                       if key in config["expression"]},
        "m1_m4": config.get("m1_m4") or {}, "m5": config.get("m5") or {},
        "truth_semantics": {
            "E_count": "planted expected read pairs of the gene's own transcripts (annotated + unannotated isoform); "
                       "a hidden M1 paralog copy is reported separately and not counted",
            "counts_scatter": "realised read pairs are Poisson-log-normal around E_count with nb_dispersion",
        },
        "summary": summarize(world),
        "libraries": libraries, "truth_tables": tables, "reference": reference,
    }
    (out_dir / "sim_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=1) + "\n",
                                               encoding="utf-8", newline="\n")
    return manifest


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", type=Path, required=True, help="locked JSON config")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--smoke-pairs", type=int, default=None, metavar="N",
                    help="CI mode: N read pairs per library instead of the locked depth (outputs are flagged)")
    ap.add_argument("--m5", choices=["on", "off"], default=None, help="global coverage bias state (held-out configs only)")
    ap.add_argument("--plan-only", action="store_true", help="write truth tables and reference, no reads, no receipt needed")
    ap.add_argument("--sim-lock-receipt", type=Path, default=None, help="verified M2_sim_lock_receipt.json (locked datasets)")
    ap.add_argument("--rules-lock-receipt", type=Path, default=None, help="verified M2_rules_lock_receipt.json (zero-look datasets)")
    ap.add_argument("--cds-a", type=Path, default=None, help="parent-A CDS (parent_cds configs; private file, never committed)")
    ap.add_argument("--cds-b", type=Path, default=None, help="parent-B CDS")
    ap.add_argument("--orthologs", type=Path, default=None, help="Track-A orthologs.tsv (m82_id, la_id, chr, start, end, tier)")
    ap.add_argument("--homolog-links", type=Path, default=None, help="optional la_id/m82_id table of paralog links")
    ap.add_argument("--meta-a", type=Path, default=None, help="optional parent-A gene_meta.tsv (gene_id, chr, start, end)")
    ap.add_argument("--meta-b", type=Path, default=None, help="optional parent-B gene_meta.tsv (gene_id, chr, start, end)")
    args = ap.parse_args(argv)
    try:
        manifest = run(args.config, args.out_dir, args.smoke_pairs, args.m5, args.plan_only, args.sim_lock_receipt,
                        args.rules_lock_receipt, args.cds_a, args.cds_b, args.orthologs, args.homolog_links,
                        args.meta_a, args.meta_b)
    except SimError as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        return 1
    print(json.dumps({"config_id": manifest["config_id"], "smoke_run": manifest["smoke_run"],
                      "plan_only": manifest["plan_only"], "m5_state": manifest["m5_state"], **manifest["summary"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
