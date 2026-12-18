#!/usr/bin/env python
"""Run the T03 Part B normalisation benchmark and write the inbox artefacts.

Outputs
-------
``tasks/inbox/T03_norm_sandbox/benchmark_sim_summary.csv``
    One row per method: inflated vs LOSO Macro-F1, the drop, and why any method
    is N/A.
``tasks/inbox/T03_norm_sandbox/benchmark_sim_meta.json``
    Cohort + run metadata, so the report numbers can be traced.

Usage (from the repo root)::

    python scripts/sandbox/norm_bench/run_benchmark.py
    python scripts/sandbox/norm_bench/run_benchmark.py --out-dir ./tmp/norm_bench --seed 7
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.norm_bench import (  # noqa: E402
    GROUP_A, GROUP_B, benchmark, simulate_cohort,
)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", default=str(REPO_ROOT / "tasks" / "inbox" / "T03_norm_sandbox"))
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--n-genes", type=int, default=2000)
    ap.add_argument("--n-studies", type=int, default=8)
    ap.add_argument("--target-v", type=float, default=0.82)
    ap.add_argument("--folds", type=int, default=5)
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"simulating cohort: {args.n_studies} studies x {args.n_genes} genes, "
          f"target Cramer's V = {args.target_v}")
    cohort = simulate_cohort(
        n_genes=args.n_genes, n_studies=args.n_studies,
        target_v=args.target_v, seed=args.seed,
    )
    print(cohort.describe())
    print()

    print("running methods (group A = single-sample, group B = stress baselines)")
    df = benchmark(
        cohort,
        {"A_single_sample": GROUP_A, "B_cross_study": GROUP_B},
        n_splits=args.folds, seed=args.seed,
    )

    csv_path = out_dir / "benchmark_sim_summary.csv"
    df.to_csv(csv_path, index=False)

    meta = {
        "generated_by": "scripts/sandbox/norm_bench/run_benchmark.py",
        "seed": args.seed,
        "cohort": {
            "n_samples": int(len(cohort.meta)),
            "n_genes": int(cohort.n_genes),
            "n_studies": int(cohort.meta["study"].nunique()),
            "target_cramers_v": args.target_v,
            "achieved_cramers_v": round(float(cohort.achieved_v), 4),
            "protocol_shift_frac": round(len(cohort.protocol_genes) / cohort.n_genes, 4),
            "sample_overlap_across_studies": False,
            "genotypes_per_study": {
                str(s): sorted(cohort.meta.loc[cohort.meta.study == s, "label"].unique().tolist())
                for s in cohort.meta["study"].unique()
            },
        },
        "protocols": {
            "inflated": f"StratifiedKFold({args.folds}, shuffle, seed={args.seed}) on all samples",
            "loso": "leave-one-study-out; the held-out study is never seen in fit()",
        },
        "classifier": "StandardScaler + LogisticRegression(C=1.0, max_iter=2000)",
        "metric": "macro-F1 (zero_division=0)",
        "methods_a": sorted(GROUP_A),
        "methods_b": sorted(GROUP_B),
        "single_sample_tolerance": 1e-12,
    }
    meta_path = out_dir / "benchmark_sim_meta.json"
    meta_path.write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print()
    show = df[["method", "group", "status", "single_sample_invariant",
               "f1_inflated_mean", "f1_loso_mean", "f1_drop"]]
    print(show.to_string(index=False))
    print(f"\nwrote {csv_path}")
    print(f"wrote {meta_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
