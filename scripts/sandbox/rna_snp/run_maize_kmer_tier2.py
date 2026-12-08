#!/usr/bin/env python
"""T14.3 -- maize (monocot) cross-species proof for the reference-free 21-mer channel.

Tomato is a dicot; PhytoAnchor claims the reference-free identity channel
generalises. This repeats the T12.2 within-study experiment on *Zea mays* using
GSE39232 (B73 vs Mo17), with no maize genome index of any kind.

If fewer than two cultivars survive download, the honest outcome is "cannot
evaluate" -- with only one cultivar there is no contrast to measure.

CLI
---
    python scripts/sandbox/rna_snp/run_maize_kmer_tier2.py
"""

from __future__ import annotations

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
)

INBOX = REPO_ROOT / "tasks" / "inbox" / "T14_cross_study_and_maize"
FASTQ = Path(r"\\wsl.localhost\Ubuntu\scratch\t14\kmer_fastq")
MANIFEST = REPO_ROOT / "data" / "manifests" / "t14_maize_4.csv"


def read_fastq(path: Path, limit: int) -> list[str]:
    seqs: list[str] = []
    with gzip.open(path, "rt", errors="replace") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                seqs.append(line.strip().upper())
                if len(seqs) >= limit:
                    break
    return seqs


def main() -> int:
    man = pd.read_csv(MANIFEST)
    available = [r for _, r in man.iterrows()
                 if (FASTQ / f"{r['gsm']}.fastq.gz").exists()]
    print(f"maize samples available: {len(available)}/{len(man)}")
    for r in available:
        print(f"  {r['gsm']} {r['cultivar']} ({r['srr_list']})")

    cultivars = sorted({r["cultivar"] for r in available})
    out: dict = {"task": "T14.3 maize reference-free k-mer",
                 "study": "GSE39232",
                 "samples": [{"gsm": r["gsm"], "cultivar": r["cultivar"],
                              "srr": r["srr_list"]} for r in available]}
    if len(cultivars) < 2:
        out["verdict"] = ("CANNOT_EVALUATE: only one cultivar downloaded, no "
                          "same-vs-different contrast is possible")
        print("\n" + out["verdict"])
        (INBOX / "maize_kmer_tier2_summary.json").write_text(
            json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        return 0

    gsms = [r["gsm"] for r in available]
    labels = [r["cultivar"] for r in available]
    results = {}
    for reads in (300_000, 1_000_000):
        t0 = time.time()
        counts = {g: count_kmers(read_fastq(FASTQ / f"{g}.fastq.gz", reads),
                                 k=21, stride=8) for g in gsms}
        sec = time.time() - t0
        pairs = discover_snp_pairs(counts, k=21, min_total=6, max_pairs=1200)
        if len(pairs) < 5:
            results[str(reads)] = {"available": False,
                                   "reason": f"only {len(pairs)} k-mer pairs"}
            continue
        ratio = allele_ratio_matrix(counts, pairs).loc[gsms]
        with np.errstate(invalid="ignore", divide="ignore"):
            dist = 1.0 - np.corrcoef(ratio.to_numpy(float))
        same, diff = [], []
        for i in range(len(gsms)):
            for j in range(i + 1, len(gsms)):
                v = dist[i, j]
                if not np.isfinite(v):
                    continue
                (same if labels[i] == labels[j] else diff).append(v)
        same, diff = np.asarray(same), np.asarray(diff)
        p = (float(mannwhitneyu(same, diff, alternative="less").pvalue)
             if same.size and diff.size else None)
        auc = (float(mannwhitneyu(-same, -diff, alternative="greater").statistic
                     / (same.size * diff.size)) if same.size and diff.size else None)
        results[str(reads)] = {
            "available": True, "n_snp_pairs": len(pairs),
            "same_mean": round(float(same.mean()), 4) if same.size else None,
            "diff_mean": round(float(diff.mean()), 4) if diff.size else None,
            "margin": (round(float(diff.mean() - same.mean()), 4)
                       if same.size and diff.size else None),
            "auroc": None if auc is None else round(auc, 4),
            "mannwhitney_p": None if p is None else round(p, 6),
            "n_same_pairs": int(same.size), "n_diff_pairs": int(diff.size),
            "counting_sec_per_sample": round(sec / len(gsms), 2),
        }
        pd.DataFrame(dist, index=gsms, columns=gsms).to_csv(
            INBOX / f"maize_kmer_tier2_distance_{reads}.csv")
        print(f"@{reads}: {json.dumps(results[str(reads)], ensure_ascii=False)}")

    out["cultivars"] = cultivars
    out["results"] = results
    out["verdict"] = "evaluated"
    (INBOX / "maize_kmer_tier2_summary.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    if results.get("1000000", {}).get("available"):
        pd.DataFrame([{**{"reads": k}, **v} for k, v in results.items()
                      if v.get("available")]).to_csv(
            INBOX / "maize_kmer_tier2_distance.csv", index=False)
    print(f"\nwrote {INBOX}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
