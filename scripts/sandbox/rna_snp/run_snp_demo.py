#!/usr/bin/env python
"""T06 subtask 2 demo -- produce ``snp_sim_summary.json`` from both tiers.

Runs the whole RNA-SNP story on synthetic data and writes one machine-readable
summary:

* **Tier 1** -- synthesise a multi-study, multi-cultivar VCF cohort with one
  deliberately mislabelled sample and study-dependent depth, then run the
  fingerprint engine (filters -> VAF Pearson -> coding IBS -> cross-study 1-NN
  -> mislabel warnings).
* **Tier 2** -- synthesise FASTQ reads for three lines (plus replicates) and run
  the reference-free k-mer SNP-pair prototype, reporting same-line vs
  different-line separation.

Output: ``tasks/inbox/T06_norm_v2_and_snp/snp_sim_summary.json``

Usage::

    python scripts/sandbox/rna_snp/run_snp_demo.py
    python scripts/sandbox/rna_snp/run_snp_demo.py --reads 20000
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.rna_snp.kmer_fallback import run_demo as run_kmer  # noqa: E402
from scripts.sandbox.rna_snp.simulate_vcf import SimConfig, simulate  # noqa: E402
from scripts.sandbox.rna_snp.vcf_fingerprint import (  # noqa: E402
    build_matrices,
    cross_study_1nn,
    detect_mislabels_iterative,
    ibs_distance,
    vaf_correlation,
)


def tier1(work: Path, n_sites: int, studies: int, per_study: int) -> dict:
    cfg = SimConfig(n_sites=n_sites, n_studies=studies, n_samples_per_study=per_study,
                    mislabel_index=0, mislabel_from="Moneymaker", mislabel_to="M82")
    truth = simulate(cfg, work / "vcf")
    meta = pd.read_csv(work / "vcf" / "manifest.csv")
    truth_ids = set(truth["mislabeled_samples"])

    fm = build_matrices(sorted((work / "vcf").glob("*.vcf.gz")))
    dist = ibs_distance(fm.genotype)
    corr = vaf_correlation(fm.vaf)
    one_nn = cross_study_1nn(dist, meta)
    flags = detect_mislabels_iterative(dist, meta)
    flagged = {f["sample_id"] for f in flags}
    clean = cross_study_1nn(dist, meta, exclude=flagged)

    # VAF Pearson should agree with IBS on who is who
    corr_vals = corr.where(np.triu(np.ones(corr.shape), 1).astype(bool)).stack()
    return {
        "tier": 1,
        "method": "coding-region RNA-SNP: VAF Pearson + IBS, cross-study 1-NN",
        "simulation": {
            "sites_requested": n_sites,
            "sites_used": fm.excluded_sites["sites_kept"],
            "studies": studies,
            "samples_per_study": per_study,
            "samples_scored": int(fm.vaf.shape[0]),
            "samples_dropped_low_depth": fm.excluded_sites["samples_dropped"],
            "injected_mislabels": sorted(truth_ids),
            "mean_dp_by_study": list(cfg.mean_dp_by_study),
            "low_depth_frac": cfg.low_depth_frac,
        },
        "cross_study_1nn": {k: v for k, v in one_nn.items() if k != "per_sample"},
        "cross_study_1nn_after_excluding_flagged": {
            k: v for k, v in clean.items() if k != "per_sample"},
        "mislabels_flagged": sorted(flagged),
        "mislabel_details": flags,
        "mislabel_recall": (
            round(len(flagged & truth_ids) / len(truth_ids), 4) if truth_ids else None
        ),
        "mislabel_precision": (
            round(len(flagged & truth_ids) / len(flagged), 4) if flagged else None
        ),
        "vaf_pearson_summary": {
            "min": round(float(corr_vals.min()), 4),
            "median": round(float(corr_vals.median()), 4),
            "max": round(float(corr_vals.max()), 4),
        },
        "parameters": {"min_dp": 10, "min_alt_depth": 3, "max_strand_bias": 60.0},
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sites", type=int, default=500)
    ap.add_argument("--studies", type=int, default=4)
    ap.add_argument("--per-study", type=int, default=6)
    ap.add_argument("--reads", type=int, default=50_000)
    ap.add_argument("--out", default=str(REPO_ROOT / "tasks" / "inbox" / "T06_norm_v2_and_snp"
                                         / "snp_sim_summary.json"))
    args = ap.parse_args()

    t0 = time.time()
    work = Path(tempfile.mkdtemp(prefix="t06_snp_"))
    print(f"workdir {work}")

    print("\n--- Tier 1: coding-SNP VCF fingerprint ---")
    t1 = tier1(work, args.sites, args.studies, args.per_study)
    print(f"  sites used      : {t1['simulation']['sites_used']}")
    print(f"  1-NN accuracy   : {t1['cross_study_1nn']['accuracy']}")
    print(f"  after excluding : {t1['cross_study_1nn_after_excluding_flagged']['accuracy']}")
    print(f"  flagged         : {t1['mislabels_flagged']}")
    print(f"  injected        : {t1['simulation']['injected_mislabels']}")

    print("\n--- Tier 2: reference-free k-mer SNP pairs ---")
    k = run_kmer(n_reads=args.reads, per_cultivar=3,
                 cultivars=("M82", "Moneymaker", "Micro-Tom"), seed=11)
    t2 = k.summary

    summary = {
        "task": "T06_subtask2_rna_snp",
        "generated_at": pd.Timestamp.now().isoformat(timespec="seconds"),
        "tier1_vcf_fingerprint": t1,
        "tier2_kmer_fallback": t2,
        "runtime_seconds": round(time.time() - t0, 1),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pandas": pd.__version__,
        },
        "caveats": [
            "Tier 1 is validated only on synthetic reads; no real FASTQ has been processed.",
            "Tier 2 is a teaching-grade prototype: no error correction, no coverage "
            "normalisation, no bubble-graph assembly.",
            "With only 2 lines every discovered biallelic pair is fixed-different, so "
            "the between-line distance saturates at its maximum; the demo uses 3 lines.",
        ],
    }

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
