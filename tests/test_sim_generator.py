"""Tests for the M2 simulation generator and the cross-species ortholog builder (T25b).

The generator is exercised only on tiny synthetic fixtures through ``--smoke-pairs``: a
few dozen random-sequence loci, the locked 3 x 2 x 2 library design and a few thousand read
pairs, so every test runs in seconds.  Nothing here produces development or held-out scale
reads.  The committed DEV-SIM-01 / HELDOUT-SIM-01 configs are validated statically, the
mismatch regimes are exercised on a separate mini fixture, and the tests pin that the
generator refuses to read a zero-look dataset before the rules lock.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import random
import subprocess
from collections import Counter
from pathlib import Path

import pytest

from scripts.sandbox.il_pan import build_cross_species_orthologs as ortho
from scripts.sandbox.il_pan import build_dual_parent_pantranscriptome as track_a
from scripts.sandbox.sim import emit_sim_lock_receipt as receipt
from scripts.sandbox.sim import simulate_divergent_il_rnaseq as sim

SIM_DIR = Path(sim.__file__).resolve().parent
DEV = SIM_DIR / "configs" / "dev_sim_01.json"
HELDOUT = SIM_DIR / "configs" / "heldout_sim_01.json"
TRUTH_TABLES = ("ground_truth_counts.tsv", "ground_truth_haplotype_counts.tsv", "ground_truth_deg.tsv",
                "ground_truth_segments.tsv", "ground_truth_genotypes.tsv", "ground_truth_strata.tsv")
BASES = "ACGT"


# --------------------------------------------------------------------- helpers

def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def read_table(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_fastq(path: Path) -> tuple[list[str], list[str]]:
    names, sequences = [], []
    with gzip.open(path, "rt") as handle:
        for index, line in enumerate(handle):
            if index % 4 == 0:
                names.append(line[1:].strip())
            elif index % 4 == 1:
                sequences.append(line.strip())
    return names, sequences


def fasta_records(path: Path) -> dict[str, str]:
    records, name = {}, None
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            records[name] = ""
        elif name:
            records[name] += line.strip()
    return records


def write_config(path: Path, config_id: str = "MINI-DEV", seed: int = 11, mismatch: bool = False,
                 n_shared: int = 30, n_pav_a: int = 10, n_pav_b: int = 20, gc: tuple = (0.5, 0.5),
                 replicate_log_sd: float = 0.0, nb_dispersion: float = 0.02, **extra) -> Path:
    """A tiny synthetic config that keeps every value the benchmark locks."""
    config = {
        "config_id": config_id, "seed": seed, "protocol": "PA-PROTO-M0 v1.3-final",
        "gene_families": {"source": "synthetic", "n_shared": n_shared, "n_pav_a": n_pav_a, "n_pav_b": n_pav_b,
                          "cds_length_min": 600, "cds_length_max": 1200, "allele_snp_rate_min": 0.01,
                          "allele_snp_rate_max": 0.05, "gc_min": gc[0], "gc_max": gc[1]},
        "genome": {"n_chromosomes": 5},
        "enable_m1_m4": mismatch, "enable_m5": mismatch,
        "design": {"conditions": ["CondA", "CondB"], "replicates": 2, "n_introgression_configs": 3,
                   "introgressed_fraction_target": 0.15, "boundary_fraction": 0.15,
                   "introgression_configs": [{"name": "IL-A", "primary_chromosome": 1},
                                             {"name": "IL-B", "primary_chromosome": 3},
                                             {"name": "IL-C", "primary_chromosome": 5}]},
        "expression": {"base_tpm_log_mean": 1.83, "base_tpm_log_sd": 0.77, "replicate_log_sd": replicate_log_sd,
                       "nb_dispersion": nb_dispersion, "allele_log_ratio_sd": 0.3, "deg_fraction": 0.1,
                       "deg_fold_min": 2.0, "deg_fold_max": 8.0, "bb_pav_zero_fraction": 0.5},
        "reads": {"layout": "paired", "read_length": 150, "fragment_mean": 300, "fragment_sd": 40,
                  "fragment_min": 160, "fragment_max": 600, "error_rate": 0.002, "reads_per_library": 5000000},
    }
    if mismatch:
        config["m1_m4"] = {name: dict(locked) for name, locked in sim.LOCKED_STRATA.items()}
        config["m5"] = {"default_state": "ON", "three_prime_to_five_prime_ratio": 5.0, "gc_optimum": 0.4, "gc_sd": 0.1}
    config.update(extra)
    path.write_text(json.dumps(config, indent=1) + "\n", encoding="utf-8")
    return path


def world_of(config: Path, pairs: int = 1500, **inputs) -> dict:
    effective = sim.effective_config(sim.validate_config(sim.load_config(config), config), pairs)
    return sim.build_world(effective, config, **inputs)


def anchor_index(transcript: str, key: int = 12) -> dict[str, list[int]]:
    index: dict[str, list[int]] = {}
    for i in range(len(transcript) - key + 1):
        index.setdefault(transcript[i:i + key], []).append(i)
    return index


def best_mismatch(seq: str, transcript: str, index: dict[str, list[int]], key: int = 12) -> int | None:
    """Mismatches of the read at its best anchored position, or None when no anchor fits."""
    best = None
    for offset in (0, 30, 60, 90):
        for i in index.get(seq[offset:offset + key], ()):
            j = i - offset
            if j < 0 or j + len(seq) > len(transcript):
                continue
            count = sum(a != b for a, b in zip(seq, transcript[j:j + len(seq)]))
            best = count if best is None else min(best, count)
            if best == 0:
                break
    return best


def map_reads(reads: list[str], transcript: str, max_mismatches: int = 4) -> tuple[int, int]:
    """(reads found in the transcript, their mismatches) by exact k-mer anchors."""
    index = anchor_index(transcript)
    found, mismatches = 0, 0
    for seq in reads:
        best = best_mismatch(seq, transcript, index)
        if best is not None and best <= max_mismatches:
            found, mismatches = found + 1, mismatches + best
    return found, mismatches


def origin_counts(reads: list[str], main: str, hidden: str) -> tuple[int, int]:
    """Reads that clearly come from ``main`` and reads that clearly come from its M1 copy."""
    index_main, index_hidden = anchor_index(main), anchor_index(hidden)
    from_main = from_hidden = 0
    for seq in reads:
        in_main = best_mismatch(seq, main, index_main)
        in_hidden = best_mismatch(seq, hidden, index_hidden)
        in_main = 99 if in_main is None else in_main
        in_hidden = 99 if in_hidden is None else in_hidden
        if in_main <= 2 and in_hidden >= 3:
            from_main += 1
        if in_hidden <= 2 and in_main >= 3:
            from_hidden += 1
    return from_main, from_hidden


def locked_receipt(path: Path, config_path: Path, config_id: str, correct: bool = True) -> Path:
    digest = sha256(Path(sim.__file__).resolve()) if correct else "0" * 64
    path.write_text(json.dumps({"locked": True, "commit_sha": "f" * 40, "files": {
        "generator": {"sha256": digest}, "configs": {config_id: {"sha256": sha256(config_path)}}}}), encoding="utf-8")
    return path


# --------------------------------------------------------------------- locked configs

def test_locked_configs_follow_the_protocol():
    dev = sim.validate_config(sim.load_config(DEV), DEV)
    held = sim.validate_config(sim.load_config(HELDOUT), HELDOUT)
    assert dev["seed"] == 20261218 and held["seed"] == 20270101
    assert dev["enable_m1_m4"] is False and dev["enable_m5"] is False
    assert held["enable_m1_m4"] is True and held["enable_m5"] is True
    assert sim.strata_in(DEV) == []
    assert sorted(held["m1_m4"]) == ["M1", "M2", "M3", "M4"]
    for name, locked in sim.LOCKED_STRATA.items():
        assert held["m1_m4"][name] == locked
    for config in (dev, held):
        reads, design, expression = config["reads"], config["design"], config["expression"]
        assert (reads["layout"], reads["read_length"], reads["reads_per_library"]) == ("paired", 150, 5_000_000)
        assert (reads["fragment_mean"], reads["fragment_sd"], reads["fragment_min"], reads["fragment_max"]) == (300, 40, 160, 600)
        assert reads["error_rate"] == 0.002
        assert design["conditions"] == ["CondA", "CondB"] and design["replicates"] == 2
        assert len(design["introgression_configs"]) == 3
        assert 0.10 <= design["introgressed_fraction_target"] <= 0.25
        assert (expression["deg_fraction"], expression["deg_fold_min"], expression["deg_fold_max"]) == (0.10, 2.0, 8.0)
        assert expression["bb_pav_zero_fraction"] == 0.5
    assert dev["gene_families"]["source"] == held["gene_families"]["source"] == "parent_cds"
    assert dev["gene_families"]["cds_a"] == "M82_T2T.cds.fa" and dev["gene_families"]["cds_b"] == "LA0716_T2T.cds.fa"
    assert dev["gene_families"]["split"]["salt"] == held["gene_families"]["split"]["salt"]
    assert {dev["gene_families"]["split"]["side"], held["gene_families"]["split"]["side"]} == {"DEV", "HELDOUT"}
    assert dev["zero_look"] is False and held["zero_look"] is True
    assert held["m5"]["default_state"] == "ON"
    fit = json.loads((SIM_DIR / "configs" / "empirical_fit.json").read_text(encoding="utf-8"))
    assert fit["base_tpm_log_mean"] == dev["expression"]["base_tpm_log_mean"]
    assert fit["base_tpm_log_sd"] == dev["expression"]["base_tpm_log_sd"]


@pytest.mark.parametrize("which, change", [
    ("dev", lambda c: c["reads"].update(read_length=100)),
    ("dev", lambda c: c["reads"].update(reads_per_library=1_000_000)),
    ("dev", lambda c: c["expression"].update(deg_fraction=0.2)),
    ("dev", lambda c: c["expression"].update(bb_pav_zero_fraction=0.3)),
    ("dev", lambda c: c["design"]["introgression_configs"].pop()),
    ("dev", lambda c: c.update(enable_m1_m4=True)),
    ("dev", lambda c: c.update(note="contains M3")),
    ("heldout", lambda c: c["m1_m4"]["M1"].update(locus_fraction=0.10)),
    ("heldout", lambda c: c["m1_m4"]["M2"].update(extra_rate_max=0.05)),
    ("heldout", lambda c: c.update(enable_m5=False)),
    ("heldout", lambda c: c["m5"].pop("three_prime_to_five_prime_ratio")),
])
def test_configs_that_depart_from_the_lock_are_refused(tmp_path, which, change):
    config = json.loads((DEV if which == "dev" else HELDOUT).read_text(encoding="utf-8"))
    change(config)
    path = tmp_path / f"{which}_sim_01.json"
    path.write_text(json.dumps(config), encoding="utf-8")
    with pytest.raises(sim.SimError):
        sim.validate_config(sim.load_config(path), path)


def test_family_split_is_disjoint_and_complementary():
    keys = [f"OG{n:05d}" for n in range(500)]
    dev = json.loads(DEV.read_text(encoding="utf-8"))["gene_families"]["split"]
    held = json.loads(HELDOUT.read_text(encoding="utf-8"))["gene_families"]["split"]
    sides = [sim.side_of(key, dev["salt"]) for key in keys]
    assert set(sides) == {"DEV", "HELDOUT"} and 0.3 < Counter(sides)["DEV"] / len(keys) < 0.7
    for key in keys:                                   # exactly one of the two configs takes any family
        side = sim.side_of(key, dev["salt"])
        assert (side == dev["side"]) != (side == held["side"])
    assert Counter(sim.side_of(key, "OTHER-SALT") for key in keys[:200])["DEV"] != Counter(sides[:200])["DEV"]


# --------------------------------------------------------------------- locks

def test_zero_look_dataset_refuses_reads_before_the_rules_lock(tmp_path):
    for kwargs in ({}, {"smoke_pairs": 1000}, {"smoke_pairs": 20000, "m5": "off"}, {"plan_only": True}):
        with pytest.raises(sim.SimError):
            sim.run(HELDOUT, tmp_path / "heldout", **kwargs)
    assert not (tmp_path / "heldout" / "fastq").exists()


def test_lock_receipts_gate_full_runs(tmp_path):
    config = write_config(tmp_path / "c.json", "DEV-MINI-LOCK", seed=3, locked_dataset=True)
    with pytest.raises(sim.SimError, match="sim-lock-receipt"):
        sim.check_locks(sim.load_config(config), config, smoke=False, sim_receipt=None, rules_receipt=None)
    unlocked = tmp_path / "draft.json"
    unlocked.write_text(json.dumps({"locked": False, "files": {}}), encoding="utf-8")
    with pytest.raises(sim.SimError, match="not locked"):
        sim.check_locks(sim.load_config(config), config, False, unlocked, None)
    with pytest.raises(sim.SimError, match="does not match"):
        sim.check_locks(sim.load_config(config), config, False,
                        locked_receipt(tmp_path / "wrong.json", config, "DEV-MINI-LOCK", correct=False), None)
    good = locked_receipt(tmp_path / "good.json", config, "DEV-MINI-LOCK")
    checks = sim.check_locks(sim.load_config(config), config, False, good, None)
    assert checks["sim_lock_receipt"]["locked_commit"] == "f" * 40
    assert sim.check_locks(sim.load_config(config), config, True, None, None) == {"mode": "smoke"}

    zero = write_config(tmp_path / "z.json", "HELDOUT-MINI-LOCK", seed=4, mismatch=True, locked_dataset=True,
                        zero_look=True)
    sim_receipt = locked_receipt(tmp_path / "z_sim.json", zero, "HELDOUT-MINI-LOCK")
    with pytest.raises(sim.SimError, match="rules-lock-receipt"):
        sim.check_locks(sim.load_config(zero), zero, False, sim_receipt, None)
    rules = tmp_path / "rules.json"
    rules.write_text(json.dumps({"locked": True, "commit_sha": "a" * 40}), encoding="utf-8")
    checks = sim.check_locks(sim.load_config(zero), zero, False, sim_receipt, rules)
    assert set(checks) == {"sim_lock_receipt", "rules_lock_receipt"}


def test_heldout_style_plan_only_needs_the_rules_lock(tmp_path):
    config = write_config(tmp_path / "c.json", "HELDOUT-MINI", seed=5, mismatch=True, zero_look=True)
    with pytest.raises(sim.SimError, match="rules-lock-receipt"):
        sim.run(config, tmp_path / "plan", plan_only=True)
    assert not (tmp_path / "plan").exists()
    rules = tmp_path / "rules.json"
    rules.write_text(json.dumps({"locked": True, "commit_sha": "a" * 40}), encoding="utf-8")
    out = tmp_path / "plan"
    manifest = sim.run(config, out, plan_only=True, rules_receipt=rules)
    assert manifest["plan_only"] is True and manifest["m5_state"] == "ON"
    assert manifest["locks"] == {"mode": "plan"}
    assert not (out / "fastq").exists()
    assert all((out / name).exists() for name in TRUTH_TABLES + ("manifest.tsv",))
    assert all(row["read_pairs"] == "" for row in read_table(out / "manifest.tsv"))
    with pytest.raises(sim.SimError, match="zero-look"):
        sim.run(config, tmp_path / "reads", smoke_pairs=500, rules_receipt=rules)


def test_lock_receipt_draft_hashes_generator_and_configs(tmp_path):
    out = tmp_path / "M2_sim_lock_receipt.json"
    result = receipt.emit(out)
    assert result["status"] == "draft" and result["locked"] is False and result["ready_to_lock"] is True
    assert result["blocking"] == [] and all(result["rules"].values())
    files = result["files"]
    assert files["generator"]["sha256"] == sha256(SIM_DIR / "simulate_divergent_il_rnaseq.py")
    assert files["configs"]["DEV-SIM-01"]["sha256"] == sha256(DEV)
    assert files["configs"]["HELDOUT-SIM-01"]["sha256"] == sha256(HELDOUT)
    assert result["commit_sha"] is None
    assert result["lock_digest"] == hashlib.sha256("".join(
        [files["generator"]["sha256"], sha256(DEV), sha256(HELDOUT)]).encode()).hexdigest()
    assert result["protocol"]["matches_freeze_receipt"] is True
    assert json.loads(out.read_text(encoding="utf-8"))["locked_design"]["libraries"] == 12


# --------------------------------------------------------------------- generator

def test_deterministic_seed_reproducibility(tmp_path):
    config = write_config(tmp_path / "c.json", seed=11)
    other = write_config(tmp_path / "other.json", seed=12)
    sim.run(config, tmp_path / "a", smoke_pairs=1500)
    sim.run(config, tmp_path / "b", smoke_pairs=1500)
    sim.run(other, tmp_path / "c", smoke_pairs=1500)
    for name in TRUTH_TABLES + ("manifest.tsv",):
        assert sha256(tmp_path / "a" / name) == sha256(tmp_path / "b" / name)
    first = sorted((tmp_path / "a" / "fastq").glob("*.fastq.gz"))
    assert len(first) == 24 and len(list((tmp_path / "c" / "fastq").glob("*.fastq.gz"))) == 24
    for path in first:
        assert sha256(path) == sha256(tmp_path / "b" / "fastq" / path.name)
        assert sha256(path) != sha256(tmp_path / "c" / "fastq" / path.name)
    manifest = json.loads((tmp_path / "a" / "sim_manifest.json").read_text(encoding="utf-8"))
    assert manifest["generator_sha256"] == sha256(SIM_DIR / "simulate_divergent_il_rnaseq.py")
    assert manifest["config_sha256"] == sha256(config) and manifest["m5_state"] == "OFF"


def test_smoke_pairs_is_the_fast_ci_mode(tmp_path):
    config_id = "DEV-MINI-SMOKE"
    config = write_config(tmp_path / "c.json", config_id, seed=13, locked_dataset=True)
    out = tmp_path / "out"
    assert sim.main(["--config", str(config), "--out-dir", str(out), "--smoke-pairs", "20000"]) == 0
    rows = read_table(out / "manifest.tsv")
    assert len(rows) == 12 and {row["read_pairs"] for row in rows} == {"20000"}
    assert {row["smoke_run"] for row in rows} == {"1"}
    names, sequences = read_fastq(out / "fastq" / f"{config_id}_IL-A_CondA_r1_R1.fastq.gz")
    assert len(names) == 20000 and set(map(len, sequences)) == {150}
    manifest = json.loads((out / "sim_manifest.json").read_text(encoding="utf-8"))
    assert manifest["smoke_run"] is True and manifest["zero_look"] is False
    assert manifest["reads"]["reads_per_library"] == 20000
    assert json.loads(config.read_text(encoding="utf-8"))["reads"]["reads_per_library"] == 5_000_000   # file untouched


def test_design_is_three_lines_and_six_vs_six_libraries(tmp_path):
    config = write_config(tmp_path / "c.json")
    out = tmp_path / "out"
    sim.run(config, out, smoke_pairs=1500)
    manifest = read_table(out / "manifest.tsv")
    assert Counter(row["condition"] for row in manifest) == {"CondA": 6, "CondB": 6}
    per_line = Counter((row["line"], row["condition"]) for row in manifest)
    assert set(per_line.values()) == {2} and len(per_line) == 6
    segments = read_table(out / "ground_truth_segments.tsv")
    for line in ("IL-A", "IL-B", "IL-C"):
        blocks = [row for row in segments if row["line"] == line]
        assert {row["zygosity"] for row in blocks} == {"AB", "BB"} and len({row["chrom"] for row in blocks}) == 1
    assert len({row["chrom"] for row in segments}) == 3            # three distinct introgression configurations
    summary = json.loads((out / "sim_manifest.json").read_text(encoding="utf-8"))["summary"]
    assert all(0.10 <= value <= 0.25 for value in summary["introgressed_fraction"].values())
    deg = read_table(out / "ground_truth_deg.tsv")
    chrom_of = {row["gene_id"]: int(row["chrom"][3:]) for row in deg}
    starts = {row["gene_id"]: int(row["start"]) for row in deg}
    one_to_one = {row["gene_id"] for row in deg if row["homology_class"] == "ONE_TO_ONE"}
    for row in read_table(out / "ground_truth_genotypes.tsv"):
        for line in ("IL-A", "IL-B", "IL-C"):
            inside = [block for block in segments if block["line"] == line
                      and int(block["chrom"]) == chrom_of[row["gene_id"]]
                      and int(block["start"]) <= starts[row["gene_id"]] <= int(block["end"])]
            expected = inside[0]["zygosity"] if inside else "AA"
            if row["gene_id"] in one_to_one:
                assert row[line] == expected
            else:                                                       # a PAV is absent where its parent is
                assert row[line] == expected or row[line] == "--" or (expected, row[line]) == ("AB", "A-") \
                    or (expected, row[line]) == ("AB", "-B")


def test_reads_come_from_the_true_transcripts_at_the_planted_depth(tmp_path):
    config = write_config(tmp_path / "c.json", seed=11, nb_dispersion=0.0)
    out = tmp_path / "out"
    pairs = 6000
    sim.run(config, out, smoke_pairs=pairs)
    world = world_of(config, pairs)
    sample, line = world["samples"][0], world["lines"][0]
    names1, reads1 = read_fastq(out / "fastq" / f"{sample['sample']}_R1.fastq.gz")
    names2, reads2 = read_fastq(out / "fastq" / f"{sample['sample']}_R2.fastq.gz")
    assert len(reads1) == len(reads2) == pairs and names1 == names2
    assert set(map(len, reads1)) == {150} and not any("SIM" in name for name in names1)   # 150 bp, no origin in the names
    truth = world["truth"][sample["sample"]]
    assert all(e == 0 for locus in world["loci"] if locus["silent"] for e in truth[world["loci"].index(locus)])
    candidates = [i for i, locus in enumerate(world["loci"])
                  if not locus["silent"] and sim.genotype_label(locus, line) == "AA" and locus["deg_fold"] == 1.0]
    candidates.sort(key=lambda i: -truth[i][0])
    found_total, mismatches, bases = 0, 0, 0
    for i in candidates[:8]:
        transcript, expected = world["loci"][i]["tx"]["a"]["main"], truth[i][0]
        for reads in (reads1, [revcomp(read) for read in reads2]):
            found, wrong = map_reads(reads, transcript)
            assert abs(found - expected) <= 4 * math.sqrt(expected) + 0.03 * expected + 3
            found_total += found
            mismatches += wrong
    bases = 150 * found_total
    assert 0.0015 <= mismatches / bases <= 0.0025                      # 0.2 % per-base substitution error


def test_read_physics_is_clamped_normal_and_0_2_percent_errors():
    rng = random.Random(1)
    long_sequence = "".join(rng.choices(BASES, k=5000))
    lengths = [len(sim.draw_fragment(long_sequence, rng, None)) for _ in range(20000)]
    assert min(lengths) >= 160 and max(lengths) <= 600
    assert abs(sum(lengths) / len(lengths) - 300) < 3 and 295 <= sorted(lengths)[len(lengths) // 2] <= 305
    assert len(sim.draw_fragment("ACGT" * 30, rng, None)) == 120           # shorter than a fragment: the whole transcript
    bases = "".join(rng.choices(BASES, k=200_000))
    errored = sim.with_errors(bases, rng)
    changes = sum(a != b for a, b in zip(bases, errored))
    assert 0.0017 <= changes / len(bases) <= 0.0023 and len(errored) == len(bases)
    rng = random.Random(2)                                               # M2: the extra variants hit the stated rate
    bases = "".join(rng.choices(BASES, k=300_000))
    variant = sim.extra_variants(bases, 0.01, rng, indel_fraction=0.0)
    assert abs(sum(a != b for a, b in zip(bases, variant)) / len(bases) - 0.01) < 0.0005
    with_indels = sim.extra_variants(bases, 0.02, rng)
    assert with_indels != bases and abs(len(with_indels) - len(bases)) < 0.03 * len(bases)


def test_deg_truth_is_10_percent_2_to_8_fold_and_balanced(tmp_path):
    config = write_config(tmp_path / "c.json", seed=11)
    out = tmp_path / "out"
    sim.run(config, out, smoke_pairs=3000)
    table = read_table(out / "ground_truth_deg.tsv")
    expressed = [row for row in table if row["truly_zero"] == "0"]
    deg = [row for row in table if row["is_deg"] == "1"]
    assert len(deg) == round(0.10 * len(expressed)) and all(row["truly_zero"] == "0" for row in deg)
    for row in deg:
        fold = float(row["fold_change_condb_over_conda"])
        assert 2.0 <= fold <= 8.0 or 1 / 8.0 <= fold <= 0.5
        assert abs(float(row["log2_fold_change"]) - math.log2(fold)) < 1e-5
    by_block = Counter(row["block_class"] for row in deg)
    assert abs(by_block["BB"] - by_block["AA"]) <= 1 and min(by_block["BB"], by_block["AA"]) >= 1
    values = {row["gene_id"]: row for row in read_table(out / "ground_truth_counts.tsv")}
    il_a = [column for column in next(iter(values.values())) if "_IL-A_" in column]
    conda, condb = [c for c in il_a if "CondA" in c], [c for c in il_a if "CondB" in c]

    def ratio(gene: str) -> float:
        return sum(float(values[gene][c]) for c in condb) / sum(float(values[gene][c]) for c in conda)

    quiet = sorted(ratio(row["gene_id"]) for row in expressed
                   if row["is_deg"] == "0" and float(values[row["gene_id"]][conda[0]]) > 1)
    size_factor = quiet[len(quiet) // 2]                          # library-size factor shared by every locus
    checked = 0
    for row in deg:
        if float(values[row["gene_id"]][conda[0]]) > 1:
            assert abs(ratio(row["gene_id"]) / size_factor - float(row["fold_change_condb_over_conda"])) < 1e-5
            checked += 1
    assert checked >= 2


def test_half_of_the_bb_wild_pavs_are_truly_zero_and_stay_in_the_index(tmp_path):
    config = write_config(tmp_path / "c.json", seed=11, n_pav_b=40)
    out = tmp_path / "out"
    sim.run(config, out, smoke_pairs=1500)
    table = read_table(out / "ground_truth_deg.tsv")
    bb_pav = [row for row in table if row["kind"] == "pav_b" and row["block_class"] == "BB"]
    silent = [row for row in table if row["truly_zero"] == "1"]
    assert len(bb_pav) >= 4
    assert len(silent) == round(0.5 * len(bb_pav))
    assert {row["gene_id"] for row in silent} <= {row["gene_id"] for row in bb_pav}
    counts = {row["gene_id"]: row for row in read_table(out / "ground_truth_counts.tsv")}
    for row in silent:
        assert all(float(value) == 0.0 for key, value in counts[row["gene_id"]].items() if key != "gene_id")
        assert row["is_deg"] == "0" and row["block_class"] == "BB"
    parent_b = fasta_records(out / "reference" / "parent_b.cds.fa")
    assert all(f"{row['gene_id']}_B" in parent_b for row in silent)       # in the reference, truly unexpressed


def test_development_world_has_no_mismatch_stratum(tmp_path):
    config = write_config(tmp_path / "c.json", "MINI-DEV", seed=11)
    out = tmp_path / "out"
    sim.run(config, out, smoke_pairs=1500)
    strata = read_table(out / "ground_truth_strata.tsv")
    assert {row["stratum"] for row in strata} == {"NONE"} and {row["m5_state"] for row in strata} == {"OFF"}
    blank = ("role", "identity", "hidden_copy_share", "extra_variant_rate", "alt_isoform_share",
             "reference_model_change", "merge_partner")
    assert all(all(row[column] == "" for column in blank) for row in strata)
    assert {row["model_type"] for row in read_table(out / "reference" / "reference_models.tsv")} == {"native"}
    assert {row["transcript_type"] for row in read_table(out / "ground_truth_haplotype_counts.tsv")} == {"annotated"}
    with pytest.raises(sim.SimError, match="enable_m5 is false"):
        sim.run(config, tmp_path / "on", smoke_pairs=500, m5="on")
    assert not (tmp_path / "on" / "fastq").exists()


def test_mismatch_strata_are_tagged_and_act_on_reads_and_reference(tmp_path):
    config = write_config(tmp_path / "c.json", "MINI-M", seed=12, mismatch=True, n_shared=60, n_pav_a=15, n_pav_b=25)
    out = tmp_path / "out"
    pairs = 8000
    sim.run(config, out, smoke_pairs=pairs, m5="off")
    world = world_of(config, pairs)
    expressed = sum(not locus["silent"] for locus in world["loci"])
    strata = {row["gene_id"]: row for row in read_table(out / "ground_truth_strata.tsv")}
    by_stratum = Counter(row["stratum"] for row in strata.values())
    for name, locked in sim.LOCKED_STRATA.items():
        fraction = locked.get("locus_fraction", locked.get("allele_fraction", locked.get("model_fraction")))
        assert by_stratum[name] == round(fraction * expressed)
    assert by_stratum["NONE"] == len(strata) - sum(by_stratum[name] for name in ("M1", "M2", "M3", "M4"))
    assert all(row["stratum"] == "NONE" for gene, row in strata.items() if loci_gene(world, gene)["silent"])
    parents = {"a": fasta_records(out / "reference" / "parent_a.cds.fa"),
               "b": fasta_records(out / "reference" / "parent_b.cds.fa")}
    every_model = set(parents["a"].values()) | set(parents["b"].values())
    models = read_table(out / "reference" / "reference_models.tsv")
    haplotype = read_table(out / "ground_truth_haplotype_counts.tsv")
    gene_truth = {row["gene_id"]: row for row in read_table(out / "ground_truth_counts.tsv")}
    for gene, row in strata.items():
        locus = loci_gene(world, gene)
        allele = "a" if locus["tx"]["a"] else "b"
        tx, parent_cds, model_id, reference = locus["tx"][allele], locus[f"seq_{allele}"], locus[f"id_{allele}"], parents[allele]
        own = [m for m in models if m["gene_id"] == gene and m["parent"] == allele.upper()]
        if row["stratum"] == "M1":
            identity = sum(a == b for a, b in zip(tx["hidden"], tx["main"])) / len(tx["hidden"])
            assert 0.92 <= identity <= 0.98 and 0.30 <= float(row["hidden_copy_share"]) <= 0.70
            assert tx["hidden"] not in every_model and tx["main"] in every_model   # the copy is missing from the index
            hidden_rows = [r for r in haplotype if r["gene_id"] == gene and r["transcript_type"] == "hidden_copy"]
            assert hidden_rows and all(r["counted_in_gene_truth"] == "0" for r in hidden_rows)
            for hidden_row in hidden_rows:
                counted = sum(float(r["E_count"]) for r in haplotype if r["gene_id"] == gene
                              and r["sample_id"] == hidden_row["sample_id"] and r["counted_in_gene_truth"] == "1")
                assert abs(counted - float(gene_truth[gene][hidden_row["sample_id"]])) < 1e-4
        elif row["stratum"] == "M2":
            assert tx["main"] != parent_cds and 0.005 <= float(row["extra_variant_rate"]) <= 0.02
            assert abs(len(tx["main"]) - len(parent_cds)) <= 0.03 * len(parent_cds)     # SNPs plus a few small indels
        elif row["stratum"] == "M3":
            if row["role"] == "truncated":
                assert [m["model_type"] for m in own] in (["truncated_5p"], ["truncated_3p"])
                loss = int(len(parent_cds) * min(float(row["reference_model_change"].split(":")[1]),
                                                 (len(parent_cds) - sim.MIN_MODEL_BP) / len(parent_cds)))
                expected = parent_cds[loss:] if row["reference_model_change"].startswith("5p") else parent_cds[:len(parent_cds) - loss]
                assert reference[model_id] == expected and 0 < loss <= 0.5 * len(parent_cds)
            elif row["role"] == "split":
                assert {m["model_type"] for m in own} >= {"split_part1", "split_part2"}
                assert reference[model_id] + reference[model_id + "_M3P2"] == parent_cds
            else:
                assert row["role"] == "merged"
                assert reference[model_id] == parent_cds + loci_gene(world, row["merge_partner"])[f"seq_{allele}"]
        elif row["stratum"] == "M4":
            assert tx["alt"] is not None and tx["alt"] not in every_model
            assert 0.30 <= float(row["alt_isoform_share"]) <= 0.70
            if row["role"] == "retained_intron":
                assert 50 <= len(tx["alt"]) - len(tx["main"]) <= 300
            else:
                assert row["role"] == "exon_skip" and len(tx["alt"]) < len(tx["main"])
            assert any(r["gene_id"] == gene and r["transcript_type"] == "alt_isoform" and r["counted_in_gene_truth"] == "1"
                       for r in haplotype)
    # the hidden M1 copy really emits reads: separate them from the annotated copy's reads in one library
    sample, line = world["samples"][0], world["lines"][0]
    m1 = [(i, locus) for i, locus in enumerate(world["loci"])
          if locus["stratum"] == "M1" and sim.genotype_label(locus, line) == "AA"]
    index, locus = max(m1, key=lambda pair: world["truth"][sample["sample"]][pair[0]][0])
    expected = world["truth"][sample["sample"]][index][0]
    _, reads = read_fastq(out / "fastq" / f"{sample['sample']}_R1.fastq.gz")
    from_main, from_hidden = origin_counts(reads, locus["tx"]["a"]["main"], locus["tx"]["a"]["hidden"])
    assert from_main >= 0.10 * expected and from_hidden >= 0.10 * expected


def loci_gene(world: dict, gene: str) -> dict:
    return next(locus for locus in world["loci"] if locus["id"] == gene)


def test_m5_toggle_changes_reads_but_not_truth(tmp_path):
    config = write_config(tmp_path / "c.json", "MINI-M", seed=12, mismatch=True, gc=(0.30, 0.70))
    on, off = tmp_path / "on", tmp_path / "off"
    sim.run(config, on, smoke_pairs=4000, m5="on")
    sim.run(config, off, smoke_pairs=4000, m5="off")
    for name in TRUTH_TABLES:
        if name != "ground_truth_strata.tsv":                       # only the m5_state column differs there
            assert sha256(on / name) == sha256(off / name)
    manifest_on = json.loads((on / "sim_manifest.json").read_text(encoding="utf-8"))
    manifest_off = json.loads((off / "sim_manifest.json").read_text(encoding="utf-8"))
    assert manifest_on["m5_state"] == "ON" and manifest_off["m5_state"] == "OFF"
    assert all(a["reads_sha256"] != b["reads_sha256"] for a, b in zip(manifest_on["libraries"], manifest_off["libraries"]))
    assert {row["m5_state"] for row in read_table(on / "ground_truth_strata.tsv")} == {"ON"}
    assert {row["m5_state"] for row in read_table(off / "ground_truth_strata.tsv")} == {"OFF"}
    assert {row["m5_state"] for row in read_table(off / "manifest.tsv")} == {"OFF"}
    name = "MINI-M_IL-A_CondA_r1_R1.fastq.gz"

    def mean_gc(folder: Path) -> float:
        _, reads = read_fastq(folder / "fastq" / name)
        return sum(read.count("G") + read.count("C") for read in reads) / sum(map(len, reads))

    assert mean_gc(on) < mean_gc(off) - 0.01                      # GC amplification bias pulls reads toward the optimum
    rng = random.Random(5)
    sequence = "".join(rng.choices(BASES, k=6000))
    starts_on = [sequence.index(sim.draw_fragment(sequence, rng, 5.0)) / len(sequence) for _ in range(3000)]
    starts_off = [sequence.index(sim.draw_fragment(sequence, rng, None)) / len(sequence) for _ in range(3000)]
    assert sum(starts_on) / len(starts_on) > sum(starts_off) / len(starts_off) + 0.10   # 3'-biased fragmentation


def test_m5_default_state_comes_from_the_config(tmp_path):
    config = write_config(tmp_path / "c.json", "MINI-M", seed=12, mismatch=True)
    assert sim.run(config, tmp_path / "on", smoke_pairs=500)["m5_state"] == "ON"
    assert sim.run(config, tmp_path / "off", smoke_pairs=500, m5="off")["m5_state"] == "OFF"


# --------------------------------------------------------------------- real-style parent files

def write_parent_fixture(tmp_path: Path) -> tuple[Path, Path, Path, set[str]]:
    """Two CDS files in the M82_T2T / LA0716_T2T header style and a Track-A ortholog table."""
    rng = random.Random(99)

    def sequence(length: int) -> str:
        return "".join(rng.choices(BASES, k=length))

    def mutate(seq: str, rate: float) -> str:
        return "".join(b if rng.random() >= rate else rng.choice([c for c in BASES if c != b]) for b in seq)

    pairs, a_only = [], []
    for i in range(60):
        chrom, start, length = i // 12 + 1, 1000 + 3000 * (i % 12), rng.randrange(600, 1200, 3)
        record = (f"M82G{i + 1:03d}", f"chr{chrom:02d}", start, start + length - 1, sequence(length))
        (a_only if i >= 48 else pairs).append(record)
    b_pairs = []
    for i, (gene, chrom, start, end, seq) in enumerate(pairs):
        b_chrom = "chr02" if i == 2 else chrom                        # a valid cross-chromosome ortholog
        b_seq = mutate(seq, rng.uniform(0.01, 0.04))
        b_pairs.append((f"LAG{i + 1:03d}", b_chrom, start + 10, start + 10 + len(b_seq) - 1, b_seq))
    b_only = [("LAG101", "chr01", 15000, 15699, sequence(700)),       # inside the IL-A BB core of chr01
              ("LAG102", "chr01", 2000, 2599, sequence(600))]        # on chr01 but outside the introgression
    b_only += [(f"LAG{103 + j:03d}", f"chr{2 + j % 4:02d}", 1000 + 3000 * j, 1799 + 3000 * j, sequence(800))
               for j in range(10)]
    work = tmp_path / "parents"
    work.mkdir()
    for name, records in (("M82_T2T.cds.fa", pairs + a_only), ("LA0716_T2T.cds.fa", b_pairs + b_only)):
        with open(work / name, "w", encoding="utf-8", newline="\n") as handle:
            for gene, chrom, start, end, seq in records:
                handle.write(f">{gene}|{chrom}|{start}|{end}|+|{len(seq)}\n{seq}\n")
    ortho.build(work / "M82_T2T.cds.fa", work / "LA0716_T2T.cds.fa", work / "orthologs.tsv", "M82", "LA0716")
    return work / "M82_T2T.cds.fa", work / "LA0716_T2T.cds.fa", work / "orthologs.tsv"


def parent_config(path: Path, config_id: str, seed: int, side: str, mismatch: bool = False) -> Path:
    config_path = write_config(path, config_id, seed, mismatch=mismatch)
    config = json.loads(config_path.read_text(encoding="utf-8"))
    config["gene_families"] = {"source": "parent_cds", "cds_a": "M82_T2T.cds.fa", "cds_b": "LA0716_T2T.cds.fa",
                               "orthologs": "orthologs.tsv",
                               "split": {"rule": "sha256_parity", "salt": "TEST-SPLIT-SALT", "side": side}}
    config_path.write_text(json.dumps(config, indent=1) + "\n", encoding="utf-8")
    return config_path


def test_parent_cds_mode_splits_families_and_keeps_parent_a_blocks(tmp_path):
    cds_a, cds_b, orthologs = write_parent_fixture(tmp_path)
    inputs = {"cds_a": cds_a, "cds_b": cds_b, "orthologs": orthologs}
    dev = world_of(parent_config(tmp_path / "dev.json", "MINI-DEV-P", 21, "DEV"), 1000, **inputs)
    held = world_of(parent_config(tmp_path / "held.json", "MINI-HELD-P", 22, "HELDOUT", mismatch=True), 1000, **inputs)
    dev_ids, held_ids = {locus["id"] for locus in dev["loci"]}, {locus["id"] for locus in held["loci"]}
    assert not dev_ids & held_ids
    assert dev_ids | held_ids == {f"M82G{i + 1:03d}" for i in range(60)} | {f"LAG{101 + j:03d}" for j in range(12)}
    assert {locus["family"] for locus in dev["loci"]}.isdisjoint({locus["family"] for locus in held["loci"]})
    kinds = Counter(locus["kind"] for locus in dev["loci"] + held["loci"])
    assert kinds["shared"] == 48 and kinds["pav_a"] == 12 and kinds["pav_b"] == 12
    for world in (dev, held):
        line = world["lines"][0]
        for locus in world["loci"]:
            if locus["id"] == "M82G003":
                assert locus["chrom"] == "chr01" and locus["la_chrom"] == "chr02"     # Parent-A coordinates decide
                assert sim.state_of(locus, line) in ("AB", "BB")          # not pruned as background
            if locus["id"] == "LAG101":
                assert sim.genotype_label(locus, line) == "BB"
            if locus["id"] == "LAG102":
                assert sim.genotype_label(locus, line) == "--"


def test_parent_cds_mode_writes_the_full_reference_with_edits(tmp_path):
    cds_a, cds_b, orthologs = write_parent_fixture(tmp_path)
    held_config = parent_config(tmp_path / "held.json", "MINI-HELD-P", 22, "HELDOUT", mismatch=True)
    out = tmp_path / "out"
    manifest = sim.run(held_config, out, smoke_pairs=600, cds_a=cds_a, cds_b=cds_b, orthologs=orthologs)
    parent_a = fasta_records(out / "reference" / "parent_a.cds.fa")
    parent_b = fasta_records(out / "reference" / "parent_b.cds.fa")
    assert len(parent_a) == 60 and len(parent_b) == 60                 # the complete parent CDS, both split sides
    assert sha256(out / "reference" / "orthologs.tsv") == sha256(orthologs)
    assert manifest["inputs"] == {"M82_T2T.cds.fa": sha256(cds_a), "LA0716_T2T.cds.fa": sha256(cds_b),
                                  "orthologs.tsv": sha256(orthologs)}
    models = read_table(out / "reference" / "reference_models.tsv")
    for row in models:                                                  # every model listed is in its parent FASTA
        assert row["model_id"] in (parent_a if row["parent"] == "A" else parent_b)
    world = world_of(held_config, 600, cds_a=cds_a, cds_b=cds_b, orthologs=orthologs)
    if any(locus["stratum"] == "M3" for locus in world["loci"]):
        assert any(row["model_type"] != "native" for row in models)
    assert {row["gene_id"] for row in read_table(out / "ground_truth_counts.tsv")} == {locus["id"] for locus in world["loci"]}
    summary = track_a.build(out / "reference" / "parent_a.cds.fa", out / "reference" / "parent_b.cds.fa",
                            out / "reference" / "orthologs.tsv", tmp_path / "track_a", log=lambda *_: None)
    assert sum(summary["pairs_by_tier"].values()) == 48                # Track A still consumes the edited reference


def test_track_a_consumes_the_synthetic_reference(tmp_path):
    config = write_config(tmp_path / "c.json", "MINI-DEV", seed=11)
    out = tmp_path / "out"
    sim.run(config, out, smoke_pairs=500)
    reference = out / "reference"
    summary = track_a.build(reference / "parent_a.cds.fa", reference / "parent_b.cds.fa", reference / "orthologs.tsv",
                            tmp_path / "pan", log=lambda *_: None)
    assert sum(summary["pairs_by_tier"].values()) == 30
    rows = read_table(reference / "orthologs.tsv")
    assert list(rows[0].keys()) == ["m82_id", "la_id", "chr", "start", "end", "tier"]
    assert Counter(row["tier"] for row in rows if row["la_id"]) == {"HIGH": 30}


# --------------------------------------------------------------------- ortholog builder

def test_rice_ortholog_builder_mini_fixture_schema(tmp_path):
    out = tmp_path / "ortho" / "orthologs.tsv"
    result = ortho.dry_run(out=out)
    assert result["ok"] and all(result["checks"].values())
    rows = read_table(out)
    assert list(rows[0].keys()) == list(ortho.COLUMNS)
    assert list(ortho.COLUMNS)[:6] == ["m82_id", "la_id", "chr", "start", "end", "tier"]
    assert {row["is_pav"] for row in rows} == {"0", "1"}
    assert len({row["orthogroup_id"] for row in rows}) == len(rows)
    assert all(row["orthogroup_id"].startswith(("OG", "PAVA")) for row in rows)
    assert all(int(row["CDS_length_bp"]) > 0 for row in rows)
    assert all(int(row["is_pav"]) == int(row["la_id"] == "") for row in rows)
    pairs = [row for row in rows if row["la_id"]]
    assert len({row["la_id"] for row in pairs}) == len(pairs) == len({row["m82_id"] for row in pairs})
    assert {row["tier"] for row in pairs} <= {"HIGH", "MEDIUM"}
    assert [row["la_id"] for row in read_table(out.with_name("orthologs_parent_b_only.tsv"))] == ["B_only1"]
    summary = json.loads(out.with_suffix(".summary.json").read_text(encoding="utf-8"))
    assert summary["pairs_cross_chromosome"] == 1 and summary["pairs_with_paralog_multiplicity"] >= 1


def test_official_rice_cds_urls_are_recorded(tmp_path):
    cds_a, cds_b = ortho.mini_fasta(tmp_path)
    out = tmp_path / "rice_orthologs.tsv"
    summary = ortho.build(cds_a, cds_b, out, "Nipponbare", "93-11")
    for parent, name, accession in (("parent_a", "Nipponbare", "GCF_034140825.1"), ("parent_b", "93-11", "GCA_000004655.2")):
        entry = summary[parent]
        assert entry["assembly"] == accession and entry["url"] == ortho.OFFICIAL_CDS[name]["url"]
        assert entry["url"].startswith("https://ftp.ncbi.nlm.nih.gov/genomes/all/") and accession in entry["url"] \
            and entry["url"].endswith("_cds_from_genomic.fna.gz")
    assert summary["input_sha256"] == {cds_a.name: sha256(cds_a), cds_b.name: sha256(cds_b)}


def test_minimap2_path_is_reciprocal_best_hits(monkeypatch, tmp_path):
    cds_a, cds_b = ortho.mini_fasta(tmp_path / "mm2")

    def fake_run(command, capture_output, text, check):
        query, target, lines = Path(command[-1]), Path(command[-2]), []
        for q in ortho.read_fasta(query):
            for t in ortho.read_fasta(target):
                n = min(len(q["seq"]), len(t["seq"]))
                matches = sum(x == y for x, y in zip(q["seq"][:n], t["seq"][:n]))
                if matches / n >= 0.70:
                    lines.append(f"{q['id']}\t{len(q['seq'])}\t0\t{len(q['seq'])}\t+\t{t['id']}\t{len(t['seq'])}\t0\t"
                                 f"{len(t['seq'])}\t{matches}\t{n}\t60")
        return subprocess.CompletedProcess(command, 0, "\n".join(lines) + "\n", "")

    monkeypatch.setattr(ortho.shutil, "which", lambda name: name)
    monkeypatch.setattr(ortho.subprocess, "run", fake_run)
    out = tmp_path / "mm2_orthologs.tsv"
    summary = ortho.build(cds_a, cds_b, out, "Nipponbare", "93-11", minimap2="minimap2")
    rows = {row["m82_id"]: row for row in read_table(out)}
    assert summary["aligner"]["name"] == "minimap2" and summary["aligner"]["flags"] == ["-k", "11", "-w", "5", "-n", "2", "-m", "20"]
    assert rows["A_high"]["la_id"] == "B_high" and rows["A_high"]["tier"] == "HIGH"
    assert rows["A_cross"]["tier"] == "MEDIUM" and rows["A_cross"]["chr"] == "1"
    assert rows["A_tandem2"]["is_pav"] == "1" and rows["A_tandem2"]["a_multiplicity"] == "1"
    assert "B_only1" not in rows


def test_ortholog_builder_refuses_bad_input(tmp_path):
    cds_a, cds_b = ortho.mini_fasta(tmp_path)
    duplicate = tmp_path / "dup.fna"
    duplicate.write_text(cds_a.read_text(encoding="utf-8") * 2, encoding="utf-8")
    doubled = ortho.collapse_isoforms(ortho.read_fasta(duplicate))     # the same id twice: isoforms, kept once
    assert len(doubled) == len(ortho.read_fasta(cds_a))
    with pytest.raises(ortho.OrthologError, match="cannot read"):
        ortho.read_fasta(tmp_path / "missing.fna")
    with pytest.raises(SystemExit):
        ortho.main(["--cds-a", str(cds_a)])                           # --cds-b and --out missing
    assert ortho.main(["--dry-run"]) == 0
