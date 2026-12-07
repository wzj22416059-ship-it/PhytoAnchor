#!/usr/bin/env python
"""Tier 2 -- reference-free k-mer SNP-pair fallback for non-model species.

Target: plant species with no usable reference genome, where Tier 1's
``minimap2 -> bcftools`` coding-SNP path cannot run at all. The prototype
reproduces the *core idea* of DiscoSnp++ (Peterlongo et al.) in plain
Python/numpy:

1. count k-mers directly from reads, no alignment and no reference;
2. find **biallelic k-mer pairs** -- two k-mers that differ at exactly one
   position, the centre base (``A...C...G`` vs ``A...T...G``);
3. for every sample, compute the *allele fraction ratio*
   ``c(k1) / (c(k1) + c(k2))`` for each pair;
4. compare samples on that ratio vector -- same cultivar should correlate,
   different cultivars should not.

This is a **teaching-grade** prototype, not a production genotyper: it has no
error correction, no coverage normalisation and no bubble-graph assembly.
Its purpose is to answer one question -- *is the reference-free signal strong
enough to separate lines at all?* -- before anyone invests in a real pipeline.

CLI
---
    python scripts/sandbox/rna_snp/kmer_fallback.py --reads 50000
"""

from __future__ import annotations

import argparse
import time
from collections import Counter
from dataclasses import dataclass

import numpy as np
import pandas as pd

BASES = "ACGT"


# ---------------------------------------------------------------------------
# synthetic data
# ---------------------------------------------------------------------------
def simulate_haplotypes(
    cultivars: tuple[str, ...] = ("M82", "Moneymaker"),
    n_loci: int = 40,
    locus_len: int = 320,
    snps_per_locus: int = 6,
    seed: int = 11,
) -> tuple[dict[str, list[str]], list[tuple[int, int]]]:
    """Give each cultivar its own haplotype, plus the true variable positions."""
    rng = np.random.default_rng(seed)
    ref = ["".join(rng.choice(list(BASES), size=locus_len)) for _ in range(n_loci)]
    positions = [[int(p) for p in rng.choice(locus_len, size=snps_per_locus, replace=False)]
                 for _ in range(n_loci)]

    haps: dict[str, list[str]] = {}
    for name in cultivars:
        seqs = []
        for li, locus in enumerate(ref):
            s = list(locus)
            for p in positions[li]:
                # every cultivar mutates independently, so no line is "the
                # reference" -- otherwise between-line distance degenerates to
                # its maximum and the demo would look better than reality
                if rng.random() < 0.5:
                    s[p] = BASES[(BASES.index(s[p]) + int(rng.integers(1, 4))) % 4]
            seqs.append("".join(s))
        haps[name] = seqs

    true_sites = [(li, p) for li in range(n_loci) for p in positions[li]]
    return haps, true_sites


def simulate_reads(haplotype: list[str], n_reads: int, read_len: int = 100,
                   error_rate: float = 0.002, seed: int = 0) -> list[str]:
    """Uniformly sample fixed-length reads from a haplotype."""
    rng = np.random.default_rng(seed)
    loci = len(haplotype)
    lengths = np.array([len(s) for s in haplotype])
    reads = []
    for _ in range(n_reads):
        li = int(rng.integers(0, loci))
        L = int(lengths[li])
        if L <= read_len:
            start = 0
        else:
            start = int(rng.integers(0, L - read_len + 1))
        seq = haplotype[li][start:start + read_len]
        if error_rate > 0 and rng.random() < 0.25:
            s = list(seq)
            n_err = rng.binomial(len(s), error_rate)
            for pos in rng.choice(len(s), size=int(n_err), replace=False):
                s[int(pos)] = BASES[(BASES.index(s[int(pos)]) + 1 + int(rng.integers(0, 3))) % 4]
            seq = "".join(s)
        reads.append(seq)
    return reads


# ---------------------------------------------------------------------------
# k-mer core
# ---------------------------------------------------------------------------
def count_kmers(reads: list[str], k: int = 21, stride: int = 4) -> Counter:
    """Count k-mers, sampling positions with a stride to stay fast in Python."""
    c: Counter = Counter()
    span = k
    for seq in reads:
        n = len(seq) - span + 1
        for i in range(0, max(0, n), stride):
            c[seq[i:i + span]] += 1
    return c


def discover_snp_pairs(counts_by_sample: dict[str, Counter], k: int = 21,
                       min_total: int = 6, min_polymorphic: float = 0.03,
                       max_pairs: int = 400) -> list[tuple[str, str]]:
    """Find k-mer pairs that differ only at the centre base and are polymorphic.

    No reference is used: a pair is declared when both centre variants are seen
    across the cohort and the minority allele is not vanishingly rare (which is
    what separates a real biallelic site from a sequencing-error variant).
    """
    total: Counter = Counter()
    for c in counts_by_sample.values():
        total.update(c)

    mid = k // 2
    pairs: list[tuple[str, str]] = []
    seen: set[tuple[str, str]] = set()
    for kmer, n in total.items():
        if n < min_total:
            continue
        for b in BASES:
            if b == kmer[mid]:
                continue
            alt = kmer[:mid] + b + kmer[mid + 1:]
            m = total.get(alt, 0)
            if m < min_total:
                continue
            key = (kmer, alt) if kmer < alt else (alt, kmer)
            if key in seen:
                continue
            frac = min(n, m) / (n + m)
            if frac < min_polymorphic or frac > 1 - min_polymorphic:
                continue
            seen.add(key)
            pairs.append(key)
            if len(pairs) >= max_pairs:
                return pairs
    return pairs


def allele_ratio_matrix(counts_by_sample: dict[str, Counter],
                        pairs: list[tuple[str, str]],
                        pseudocount: float = 1.0) -> pd.DataFrame:
    """samples x pairs matrix of ``c(k1)/(c(k1)+c(k2))``."""
    samples = list(counts_by_sample)
    mat = np.zeros((len(samples), len(pairs)))
    for si, sid in enumerate(samples):
        c = counts_by_sample[sid]
        for pi, (a, b) in enumerate(pairs):
            ca, cb = c.get(a, 0), c.get(b, 0)
            mat[si, pi] = (ca + pseudocount) / (ca + cb + 2 * pseudocount)
    return pd.DataFrame(mat, index=samples,
                        columns=[f"pair{i}" for i in range(len(pairs))])


# ---------------------------------------------------------------------------
# separation metric
# ---------------------------------------------------------------------------
def separation(ratio: pd.DataFrame, labels: list[str]) -> dict:
    """Mean within-line vs between-line distance (1 - Pearson correlation)."""
    r = ratio.to_numpy(dtype=np.float64)
    n = r.shape[0]
    with np.errstate(invalid="ignore", divide="ignore"):
        corr = np.corrcoef(r) if n > 1 else np.ones((1, 1))
    dist = 1.0 - corr
    labels = np.asarray(labels)

    within, between = [], []
    for i in range(n):
        for j in range(i + 1, n):
            if not np.isfinite(dist[i, j]):
                continue
            (within if labels[i] == labels[j] else between).append(dist[i, j])

    w = float(np.mean(within)) if within else float("nan")
    b = float(np.mean(between)) if between else float("nan")
    return {
        "n_samples": n,
        "n_pairs": ratio.shape[1],
        "n_within_pairs": len(within),
        "n_between_pairs": len(between),
        "mean_within_distance": round(w, 4) if within else None,
        "mean_between_distance": round(b, 4) if between else None,
        "separation_margin": round(b - w, 4) if within and between else None,
        "separates": bool(np.isfinite(w) and np.isfinite(b) and b > w),
    }


# ---------------------------------------------------------------------------
# demo / CLI
# ---------------------------------------------------------------------------
@dataclass
class DemoResult:
    summary: dict
    ratio: pd.DataFrame


def run_demo(n_reads: int = 50_000, k: int = 21, per_cultivar: int = 3,
             cultivars: tuple[str, ...] = ("M82", "Moneymaker"),
             seed: int = 11, verbose: bool = True) -> DemoResult:
    t0 = time.time()
    haps, _true_sites = simulate_haplotypes(cultivars=cultivars, seed=seed)

    counts: dict[str, Counter] = {}
    labels: list[str] = []
    for ci, name in enumerate(cultivars):
        for r in range(per_cultivar):
            sid = f"{name}_rep{r + 1}"
            reads = simulate_reads(haps[name], n_reads, read_len=100,
                                   seed=seed + 100 * ci + r)
            counts[sid] = count_kmers(reads, k=k, stride=4)
            labels.append(name)
    t_reads = time.time() - t0
    if verbose:
        print(f"simulated {len(counts)} samples x {n_reads} reads in {t_reads:.1f}s")

    pairs = discover_snp_pairs(counts, k=k)
    ratio = allele_ratio_matrix(counts, pairs)
    sep = separation(ratio, labels)

    summary = {
        "tier": 2,
        "method": "reference-free biallelic k-mer SNP-pair allele-ratio",
        "k": k,
        "n_reads_per_sample": n_reads,
        "samples": list(ratio.index),
        "cultivars": list(cultivars),
        "discovered_snp_pairs": len(pairs),
        "separation": sep,
        "runtime_seconds": round(time.time() - t0, 2),
        "note": ("teaching-grade prototype: no error correction, no coverage "
                 "normalisation, no bubble-graph assembly"),
    }
    if verbose:
        print(f"discovered {len(pairs)} biallelic k-mer pairs")
        print(f"  within-line  distance: {sep['mean_within_distance']}")
        print(f"  between-line distance: {sep['mean_between_distance']}")
        print(f"  separates: {sep['separates']}")
    return DemoResult(summary=summary, ratio=ratio)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reads", type=int, default=50_000, help="reads per sample")
    ap.add_argument("--k", type=int, default=21)
    ap.add_argument("--per-cultivar", type=int, default=3)
    ap.add_argument("--cultivars", nargs="+", default=["M82", "Moneymaker"],
                    help="2 lines is the minimal demo but saturates the "
                         "between-line distance; pass 3+ for a realistic margin")
    ap.add_argument("--seed", type=int, default=11)
    args = ap.parse_args()

    run_demo(n_reads=args.reads, k=args.k, per_cultivar=args.per_cultivar,
             cultivars=tuple(args.cultivars), seed=args.seed)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
