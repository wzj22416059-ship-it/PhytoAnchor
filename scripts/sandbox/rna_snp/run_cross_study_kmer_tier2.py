#!/usr/bin/env python
"""T14.2 -- does reference-free k-mer survive cross-study batch effects?

T12.2 showed 21-mer counting reaches AUROC 1.0 on six samples from ONE study.
The obvious reviewer question is whether that survives the cross-study batch
effects that broke expression-based identity in T09/T07a.

Eight samples: 2 cultivars (Ailsa Craig, M82) x 2 studies each x 2 replicates,
run through the identical reference-free pipeline at 300k and 1M reads. The same
eight samples are also scored with Tier-1 R2 RNA-SNP so the two tiers are
compared on identical material.

CLI
---
    python scripts/sandbox/rna_snp/run_cross_study_kmer_tier2.py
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
)

INBOX = REPO_ROOT / "tasks" / "inbox" / "T14_cross_study_and_maize"
WSL = Path(r"\\wsl.localhost\Ubuntu\scratch")
FASTQ = WSL / "t14" / "kmer_fastq"

# gsm -> (cultivar, study, tissue)
SAMPLES = {
    "GSM1564145": ("Ailsa Craig", "GSE64087", "leaf"),
    "GSM1564146": ("Ailsa Craig", "GSE64087", "leaf"),
    "GSM7493339": ("Ailsa Craig", "GSE235023", "leaf"),
    "GSM7493331": ("Ailsa Craig", "GSE235023", "fruit"),
    "GSM5903716": ("M82", "GSE196887", "root"),
    "GSM5903717": ("M82", "GSE196887", "root"),
    "GSM8209506": ("M82", "GSE264066", "leaf"),
    "GSM8209505": ("M82", "GSE264066", "leaf"),
}


def read_fastq(path: Path, limit: int) -> list[str]:
    seqs: list[str] = []
    with gzip.open(path, "rt", errors="replace") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                seqs.append(line.strip().upper())
                if len(seqs) >= limit:
                    break
    return seqs


def dist_from_ratio(ratio: pd.DataFrame) -> np.ndarray:
    r = ratio.to_numpy(dtype=np.float64)
    with np.errstate(invalid="ignore", divide="ignore"):
        d = 1.0 - np.corrcoef(r)
    return d


def split(pairs: list[tuple[str, str]], labels: list[str]) -> tuple[np.ndarray, np.ndarray]:
    same, diff = [], []
    for i, j in pairs:
        (same if labels[i] == labels[j] else diff).append(_D[i, j])
    return np.asarray(same), np.asarray(diff)


_D: np.ndarray


def auroc(same: np.ndarray, diff: np.ndarray) -> float | None:
    if same.size == 0 or diff.size == 0:
        return None
    return float(mannwhitneyu(-same, -diff, alternative="greater").statistic
                 / (same.size * diff.size))


def run_tier2(gsms: list[str], labels: list[str], studies: list[str],
              reads: int, k: int, stride: int, min_total: int) -> dict:
    counts = {}
    t0 = time.time()
    for g in gsms:
        fq = FASTQ / f"{g}.fastq.gz"
        if not fq.exists():
            return {"available": False, "reason": f"missing {fq}"}
        counts[g] = count_kmers(read_fastq(fq, reads), k=k, stride=stride)
    count_sec = time.time() - t0
    pairs = discover_snp_pairs(counts, k=k, min_total=min_total, max_pairs=1200)
    ratio = allele_ratio_matrix(counts, pairs)
    ratio = ratio.loc[gsms]
    global _D
    _D = dist_from_ratio(ratio)
    pair_idx = [(i, j) for i in range(len(gsms)) for j in range(i + 1, len(gsms))]
    same, diff = split(pair_idx, labels)
    mw = (float(mannwhitneyu(same, diff, alternative="less").pvalue)
          if same.size and diff.size else None)
    pd.DataFrame(_D, index=gsms, columns=gsms).to_csv(
        INBOX / f"cross_study_kmer_tier2_distance_{reads}.csv")
    return {
        "available": True,
        "reads_per_sample": reads,
        "n_snp_pairs": len(pairs),
        "same_cultivar_mean": round(float(same.mean()), 4) if same.size else None,
        "diff_cultivar_mean": round(float(diff.mean()), 4) if diff.size else None,
        "margin": round(float(diff.mean() - same.mean()), 4) if same.size and diff.size else None,
        "margin_ratio": (round(float(diff.mean() / same.mean()), 2)
                         if same.size and diff.size and same.mean() else None),
        "auroc": None if auroc(same, diff) is None else round(auroc(same, diff), 4),
        "mannwhitney_p": None if mw is None else round(mw, 6),
        "n_same_pairs": int(same.size), "n_diff_pairs": int(diff.size),
        "counting_sec_total": round(count_sec, 1),
        "counting_sec_per_sample": round(count_sec / max(1, len(gsms)), 2),
    }


def tier1_same_samples(gsms: list[str], labels: list[str], studies: list[str]) -> dict:
    """R2 RNA-SNP on the identical eight samples, using the T09/T12 panels."""
    from scripts.sandbox.rna_snp.vcf_fingerprint import (
        build_matrices, ibs_distance, load_site_panel,
    )
    panel_dir = WSL / "t09_panel" / "panel_vcf"
    files = [panel_dir / f"{g}_coding_snps.vcf.gz" for g in gsms]
    files = [f for f in files if f.exists()]
    if len(files) < 4:
        return {"available": False, "reason": f"{len(files)} panel vcfs"}
    panel = load_site_panel([WSL / "out" / g / f"{g}_coding_snps.vcf.gz" for g in gsms])
    fm = build_matrices(files, panel=panel, max_het_frac=0.20, homozygous_only=True)
    gt = fm.genotype.loc[[g for g in gsms if g in fm.genotype.index]]
    dist = ibs_distance(gt)
    same, diff = [], []
    idx = list(gt.index)
    for i, a in enumerate(idx):
        for b in idx[i + 1:]:
            v = dist.loc[a, b]
            if np.isnan(v):
                continue
            (same if labels[gsms.index(a)] == labels[gsms.index(b)] else diff).append(v)
    same, diff = np.asarray(same), np.asarray(diff)
    mw = (float(mannwhitneyu(same, diff, alternative="less").pvalue)
          if same.size and diff.size else None)
    # cross-study same-cultivar only
    cs = [v for i, a in enumerate(idx) for b in idx[i + 1:]
          for v in [dist.loc[a, b]]
          if not np.isnan(v) and labels[gsms.index(a)] == labels[gsms.index(b)]
          and studies[gsms.index(a)] != studies[gsms.index(b)]]
    return {
        "available": True,
        "n_sites": int(gt.shape[1]),
        "same_cultivar_mean": round(float(same.mean()), 5) if same.size else None,
        "diff_cultivar_mean": round(float(diff.mean()), 5) if diff.size else None,
        "margin": round(float(diff.mean() - same.mean()), 5) if same.size and diff.size else None,
        "margin_ratio": (round(float(diff.mean() / same.mean()), 2)
                         if same.size and diff.size and same.mean() else None),
        "cross_study_same_cultivar_mean": round(float(np.mean(cs)), 5) if cs else None,
        "auroc": None if auroc(same, diff) is None else round(auroc(same, diff), 4),
        "mannwhitney_p": None if mw is None else round(mw, 6),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--k", type=int, default=21)
    ap.add_argument("--stride", type=int, default=8)
    ap.add_argument("--min-total", type=int, default=6)
    args = ap.parse_args()
    INBOX.mkdir(parents=True, exist_ok=True)

    gsms = [g for g in SAMPLES if (FASTQ / f"{g}.fastq.gz").exists()]
    labels = [SAMPLES[g][0] for g in gsms]
    studies = [SAMPLES[g][1] for g in gsms]
    print(f"samples available: {len(gsms)}/{len(SAMPLES)}")
    print("  " + ", ".join(f"{g}:{SAMPLES[g][0]}/{SAMPLES[g][1]}" for g in gsms))

    out: dict = {"task": "T14.2 cross-study reference-free k-mer",
                 "samples": {g: {"cultivar": SAMPLES[g][0], "study": SAMPLES[g][1],
                                 "tissue": SAMPLES[g][2]} for g in gsms},
                 "tier2": {}, "tier1": {}}
    for reads in (300_000, 1_000_000):
        res = run_tier2(gsms, labels, studies, reads, args.k, args.stride,
                        args.min_total)
        out["tier2"][str(reads)] = res
        print(f"\nTier2 @{reads}: {json.dumps(res, ensure_ascii=False)}")

    t1 = tier1_same_samples(gsms, labels, studies)
    out["tier1"] = t1
    print(f"\nTier1 same samples: {json.dumps(t1, ensure_ascii=False)}")

    (INBOX / "cross_study_kmer_tier2_summary.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nwrote {INBOX}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
