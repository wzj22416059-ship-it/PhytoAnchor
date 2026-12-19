#!/usr/bin/env python3
"""Emit the draft M2 simulator lock receipt.

``BENCHMARK_PROTOCOL.md`` v1.3-final requires the simulator and the two parameter configs to
be committed and their SHA-256 values recorded in ``tasks/verified/M2_sim_lock_receipt.json``
before anything is tuned on DEV-SIM-01.  This script hashes the generator and the two locked
configs, checks the lock rules that can be checked without producing reads, and writes that
receipt as a draft: ``status`` stays ``draft`` and ``locked`` stays false until the
orchestrator has verified it, filled in ``commit_sha`` and moved it to ``tasks/verified/``.
``lock_digest`` is the SHA-256 over the three file digests.

The generator itself refuses to produce reads from a locked dataset unless the receipt it is
given has ``locked: true`` and SHA-256 values equal to its own file and the config.

Checks written into the receipt:

- both configs validate against the locked benchmark design (read physics, 3 x 2 x 2
  libraries, 10 % DEGs at 2x-8x, 50 % silent wild PAVs, 5,000,000 pairs per library);
- the development config names none of M1-M5 and enables no mismatch regime;
- the held-out config lists M1-M4 with the locked parameters and the global M5 switch, and
  the generator implements every one of them;
- seeds are 20261218 and 20270101, and the two configs take opposite sides of the same
  family split, so no orthogroup/paralog family is shared;
- the protocol file still hashes to the frozen value.

 usage: python emit_sim_lock_receipt.py --out M2_sim_lock_receipt.json
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
GENERATOR = HERE / "simulate_divergent_il_rnaseq.py"
CONFIGS = {"DEV-SIM-01": HERE / "configs" / "dev_sim_01.json",
           "HELDOUT-SIM-01": HERE / "configs" / "heldout_sim_01.json"}
PROTOCOL = REPO / "BENCHMARK_PROTOCOL.md"
FREEZE_RECEIPT = REPO / "tasks" / "verified" / "M0_protocol_freeze_receipt.json"
TESTS = REPO / "tests" / "test_sim_generator.py"
SEEDS = {"DEV-SIM-01": 20261218, "HELDOUT-SIM-01": 20270101}


def load_generator():
    spec = importlib.util.spec_from_file_location("t25b_sim_generator", GENERATOR)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def relative(path: Path) -> str:
    return path.resolve().relative_to(REPO).as_posix()


def git_head() -> str:
    try:
        return subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def protocol_check() -> dict:
    digest = sha256_file(PROTOCOL)
    frozen = None
    if FREEZE_RECEIPT.exists():
        try:
            frozen = (json.loads(FREEZE_RECEIPT.read_text(encoding="utf-8")) or {}).get("protocol_sha256")
        except ValueError:
            frozen = None
    return {"path": "BENCHMARK_PROTOCOL.md", "sha256": digest, "frozen_sha256": (frozen or "").lower() or None,
            "matches_freeze_receipt": bool(frozen) and digest == frozen.lower()}


def emit(out: Path) -> dict:
    sim = load_generator()
    raw, configs = {}, {}
    for config_id, path in CONFIGS.items():
        try:
            config = sim.validate_config(sim.load_config(path), path)
        except sim.SimError as exc:
            raise SystemExit(f"[ERROR] {exc}")
        raw[config_id] = config
        split = config["gene_families"].get("split") or {}
        configs[config_id] = {
            "path": relative(path), "sha256": sha256_file(path), "seed": config["seed"],
            "enable_m1_m4": config["enable_m1_m4"], "enable_m5": config["enable_m5"],
            "zero_look": bool(config.get("zero_look")), "locked_dataset": bool(config.get("locked_dataset")),
            "mismatch_tokens_in_file": sim.strata_in(path),
            "gene_families": {"source": config["gene_families"]["source"],
                              "cds_a": config["gene_families"].get("cds_a"), "cds_b": config["gene_families"].get("cds_b"),
                              "orthologs": config["gene_families"].get("orthologs"),
                              "split": {key: split.get(key) for key in ("rule", "salt", "side")}},
            "m1_m4": {name: dict(spec) for name, spec in sorted((config.get("m1_m4") or {}).items())},
            "m5": {key: value for key, value in (config.get("m5") or {}).items() if key != "note"},
        }
    dev, held = raw["DEV-SIM-01"], raw["HELDOUT-SIM-01"]
    dev_split, held_split = dev["gene_families"]["split"], held["gene_families"]["split"]
    protocol = protocol_check()
    rules = {
        "dev_has_no_mismatch": not configs["DEV-SIM-01"]["mismatch_tokens_in_file"]
        and not dev["enable_m1_m4"] and not dev["enable_m5"] and not dev.get("m1_m4") and not dev.get("m5"),
        "heldout_lists_m1_to_m4": sorted(held.get("m1_m4") or {}) == list(sim.STRATA) and held["enable_m1_m4"],
        "heldout_has_global_m5": held["enable_m5"] and held["m5"].get("default_state") in ("ON", "OFF"),
        "generator_implements_m1_to_m4_and_m5": tuple(sim.STRATA) == ("M1", "M2", "M3", "M4")
        and callable(getattr(sim, "resolve_m5", None)),
        "locked_strata_match_protocol": all(
            (held.get("m1_m4") or {}).get(name, {}).get(key) == value
            for name, locked in sim.LOCKED_STRATA.items() for key, value in locked.items()),
        "dev_seed_is_20261218": dev["seed"] == SEEDS["DEV-SIM-01"],
        "heldout_seed_is_20270101": held["seed"] == SEEDS["HELDOUT-SIM-01"],
        "seeds_differ": dev["seed"] != held["seed"],
        "family_split_complementary": dev_split.get("salt") == held_split.get("salt")
        and dev_split.get("side") != held_split.get("side")
        and dev["gene_families"]["source"] == held["gene_families"]["source"],
        "same_read_and_expression_model": all(dev["reads"][k] == held["reads"][k] for k in dev["reads"])
        and all(dev["expression"][k] == held["expression"][k] for k in dev["expression"]),
        "protocol_matches_freeze_receipt": protocol["matches_freeze_receipt"],
        "unit_tests_present": TESTS.exists(),
    }
    blocking = [name for name, ok in rules.items() if not ok]
    design = dev["design"]
    receipt = {
        "receipt": "M2_sim_lock_receipt",
        "status": "draft",
        "locked": False,
        "stage": "Two-Stage Lock Receipts (1): simulator + configs, before any DEV-SIM-01 tuning",
        "emitted_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "git_head_at_emission": git_head(),
        "commit_sha": None,
        "commit_sha_note": "to be filled by the orchestrator with the commit that contains the three locked files",
        "protocol": {"id": "PA-PROTO-M0", "version": "v1.3-final", **protocol},
        "files": {
            "generator": {"path": relative(GENERATOR), "sha256": sha256_file(GENERATOR)},
            "configs": configs,
        },
        "lock_digest": hashlib.sha256("".join([
            sha256_file(GENERATOR), configs["DEV-SIM-01"]["sha256"], configs["HELDOUT-SIM-01"]["sha256"]
        ]).encode()).hexdigest(),
        "locked_design": {
            "reads": dict(sim.LOCKED_READS),
            "libraries": design["n_introgression_configs"] * design["replicates"] * len(design["conditions"]),
            "contrast": f"{design['n_introgression_configs'] * design['replicates']} Condition A vs "
                        f"{design['n_introgression_configs'] * design['replicates']} Condition B",
            "introgression_configs": [line["name"] for line in design["introgression_configs"]],
            "introgressed_fraction_target": design["introgressed_fraction_target"],
            "deg": {"fraction": dev["expression"]["deg_fraction"], "fold_min": dev["expression"]["deg_fold_min"],
                    "fold_max": dev["expression"]["deg_fold_max"], "balance": "half in BB blocks, half in AA background"},
            "bb_pav_zero_fraction": dev["expression"]["bb_pav_zero_fraction"],
            "expression": {key: dev["expression"][key] for key in
                           ("base_tpm_log_mean", "base_tpm_log_sd", "replicate_log_sd", "nb_dispersion", "allele_log_ratio_sd")},
            "strata": {name: dict(locked) for name, locked in sim.LOCKED_STRATA.items()},
            "m5": configs["HELDOUT-SIM-01"]["m5"],
        },
        "rules": rules,
        "ready_to_lock": not blocking,
        "blocking": blocking,
        "how_to_lock": [
            "verify the rules above and the unit tests (pytest tests/test_sim_generator.py)",
            "commit the generator and both configs; put the commit SHA into commit_sha",
            "set status to 'verified' and locked to true; move the file to tasks/verified/M2_sim_lock_receipt.json",
            "only then generate DEV-SIM-01 reads with --sim-lock-receipt tasks/verified/M2_sim_lock_receipt.json",
        ],
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(receipt, ensure_ascii=False, indent=1) + "\n", encoding="utf-8", newline="\n")
    return receipt


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True, help="where to write the receipt")
    args = ap.parse_args(argv)
    receipt = emit(args.out)
    print(json.dumps({"status": receipt["status"], "ready_to_lock": receipt["ready_to_lock"],
                      "blocking": receipt["blocking"], "out": str(args.out)}, ensure_ascii=False))
    return 0 if receipt["ready_to_lock"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
