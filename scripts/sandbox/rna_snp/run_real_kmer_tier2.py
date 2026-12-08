#!/usr/bin/env python
"""T12.2 -- reference-free k-mer (Tier 2) on REAL tomato RNA-seq.

``kmer_fallback.py`` was only ever validated on simulated reads (888x
separation). This runs it on real FASTQ from the six GSE135232 control samples,
which is exactly the cohort used for the Tier-1 R2 result in T11.3 -- so the two
tiers can be compared on identical samples.

No reference genome is used anywhere: k-mer pairs are discovered directly from
the reads, which is the whole point of Tier 2 for orphan crops.

Memory control: a 500k-read library at 21-mers would hold millions of Counter
entries per sample. Reads per sample and stride are therefore configurable, and
only k-mers seen in the cohort at least ``min_total`` times survive into pair
discovery.

CLI
---
    python scripts/sandbox/rna_snp/run_real_kmer_tier2.py --reads 250000 --stride 8
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.rna_snp.kmer_fallback import (  # noqa: E402
    allele_ratio_matrix,
    count_kmers,
    discover_snp_pairs,
    separation,
)

INBOX = REPO_ROOT / "tasks" / "inbox" / "T12_h2_and_kmer"
WSL = Path(r"\\wsl.localhost\Ubuntu\scratch")
FASTQ_DIR = WSL / "t12" / "kmer_fastq"
MANIFEST = REPO_ROOT / "data" / "manifests" / "t11_bridge_6.csv"


def read_fastq(path: Path, limit: int) -> list[str]:
    seqs: list[str] = []
    with gzip.open(path, "rt", errors="replace") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                seqs.append(line.strip().upper())
                if len(seqs) >= limit:
                    break
    return seqs


def auroc(same, diff) -> float | None:
    if same.size == 0 or diff.size == 0:
        return None
    return float(mannwhitneyu(-same, -diff, alternative="greater").statistic
                 / (same.size * diff.size))


def pair_split(dist: np.ndarray, labels: list[str]) -> tuple[np.ndarray, np.ndarray]:
    lab = np.asarray(labels)
    same, diff = [], []
    n = len(labels)
    for i in range(n):
        for j in range(i + 1, n):
            if not np.isfinite(dist[i, j]):
                continue
            (same if lab[i] == lab[j] else diff).append(dist[i, j])
    return np.asarray(same), np.asarray(diff)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reads", type=int, default=250_000)
    ap.add_argument("--k", type=int, default=21)
    ap.add_argument("--stride", type=int, default=8)
    ap.add_argument("--min-total", type=int, default=8)
    ap.add_argument("--max-pairs", type=int, default=400)
    args = ap.parse_args()

    man = pd.read_csv(MANIFEST)
    labels, counts = [], {}
    INBOX.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    for _, r in man.iterrows():
        gsm = r["gsm"]
        fq = FASTQ_DIR / f"{gsm}.fastq.gz"
        if not fq.exists():
            print(f"missing {fq}")
            continue
        t1 = time.time()
        reads = read_fastq(fq, args.reads)
        c = count_kmers(reads, k=args.k, stride=args.stride)
        dt = time.time() - t1
        counts[gsm] = c
        labels.append(r["canonical_cultivar"])
        print(f"  {gsm} {r['canonical_cultivar']:12s} reads={len(reads):7d} "
              f"kmers={len(c):9d} {dt:5.1f}s", flush=True)

    if len(counts) < 4:
        raise SystemExit(f"only {len(counts)} samples loaded")

    print("\ndiscovering reference-free k-mer SNP pairs ...", flush=True)
    pairs = discover_snp_pairs(counts, k=args.k, min_total=args.min_total,
                               max_pairs=args.max_pairs)
    print(f"  discovered {len(pairs)} k-mer pairs", flush=True)

    ratio = allele_ratio_matrix(counts, pairs)
    ratio.index = [r["gsm"] for _, r in man.iterrows() if r["gsm"] in counts]
    sep = separation(ratio, labels)

    r = ratio.to_numpy(dtype=np.float64)
    with np.errstate(invalid="ignore", divide="ignore"):
        dist = 1.0 - np.corrcoef(r)
    same, diff = pair_split(dist, labels)
    mw = (float(mannwhitneyu(same, diff, alternative="less").pvalue)
          if same.size and diff.size else None)

    out = {
        "task": "T12.2 reference-free k-mer on real tomato RNA-seq",
        "reference_genome_used": False,
        "params": {"reads_per_sample": args.reads, "k": args.k,
                   "stride": args.stride, "min_total": args.min_total,
                   "max_pairs": args.max_pairs},
        "n_samples": len(counts),
        "cultivars": sorted(set(labels)),
        "n_snp_pairs": len(pairs),
        "tier2": {
            **sep,
            "auroc": None if auroc(same, diff) is None else round(auroc(same, diff), 4),
            "mannwhitney_p": None if mw is None else round(mw, 6),
            "same_mean": round(float(same.mean()), 4) if same.size else None,
            "diff_mean": round(float(diff.mean()), 4) if diff.size else None,
        },
        "runtime_sec": round(time.time() - t0, 1),
    }

    tier1_path = INBOX.parent / "T11_snp_deepdive" / "within_study_bridge_summary.json"
    if tier1_path.exists():
        t1 = json.loads(tier1_path.read_text(encoding="utf-8"))
        out["tier1_same_samples"] = {
            "same_cultivar_mean": t1["snp"]["same_cultivar_mean"],
            "different_cultivar_mean": t1["snp"]["different_cultivar_mean"],
            "separation": t1["snp"]["separation"],
            "auroc": t1["snp"]["auroc"],
            "loo_1nn": t1["snp"]["loo_1nn"],
        }

    (INBOX / "real_kmer_tier2_summary.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    dist_df = pd.DataFrame(dist, index=ratio.index, columns=ratio.index)
    dist_df.to_csv(INBOX / "real_kmer_tier2_distance.csv")
    print("\n" + json.dumps(out["tier2"], indent=2))
    if "tier1_same_samples" in out:
        print("tier1 (same samples):", out["tier1_same_samples"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
