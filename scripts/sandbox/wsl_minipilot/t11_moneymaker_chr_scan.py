#!/usr/bin/env python
"""T11.1 -- chromosome-level forensics for the Moneymaker disagreement.

T09b found that the two "Moneymaker" studies do not agree perfectly:

    GSE165807 (GSM5050310/11) <-> GSE56610 (GSM1365825/26)   IBS exactly 0.0000
    GSE294808 (GSM8920648/50)  vs those                       IBS 0.0067-0.0115

Two different Moneymaker studies matching at 0.0000 means the panel is clean; a
third one sitting 10x further away is the anomaly. This script asks WHERE the
disagreement sits: is it spread evenly over the genome (drift / random error), or
concentrated on one or two chromosomes (introgression blocks -- classical tomato
disease-resistance introgressions live on ch06 Mi-1, ch09 Tm-2a, ch11 I-2)?

Method: take the R2 genotype matrix (``max_het_frac=0.20`` + ``homozygous_only``),
find every site where the two groups are *homozygously divergent* (all 0/0 vs all
1/1), map ``Solyc<XX>g...`` to chromosome XX, and compare the observed density
against the panel's own per-chromosome site count with an exact binomial test.
That comparison is what makes the finding meaningful: a raw count would just
track how many genes the panel happens to cover on each chromosome.

CLI
---
    python scripts/sandbox/wsl_minipilot/t11_moneymaker_chr_scan.py
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.rna_snp.vcf_fingerprint import (  # noqa: E402
    build_matrices,
    load_site_panel,
)

INBOX = REPO_ROOT / "tasks" / "inbox" / "T11_snp_deepdive"
WSL = Path(r"\\wsl.localhost\Ubuntu\scratch")

SOLYC_RE = re.compile(r"^Solyc(\d{2})g")

# Groups compared, in the order they appear in the report.
COMPARISONS = {
    "GSE294808_vs_GSE165807": (["GSM8920648", "GSM8920650"], ["GSM5050310", "GSM5050311"]),
    "GSE294808_vs_GSE56610": (["GSM8920648", "GSM8920650"], ["GSM1365825", "GSM1365826"]),
    # Controls use only the high-coverage Ailsa Craig study (GSE235023, 94-99%).
    # GSE64087 is the 2014 50bp run with 24-26% callable sites: it matches Ailsa
    # Craig at IBS 0.001 (so it is correctly labelled) but it cannot satisfy a
    # strict all-fixed test, so including it would silently zero the control.
    "M82_vs_AilsaCraig": (["GSM5903716", "GSM5903717", "GSM8209505", "GSM8209506"],
                          ["GSM7493331", "GSM7493339"]),
    "MicroTom_vs_AilsaCraig": (["GSM5320372", "GSM5320374"],
                               ["GSM7493331", "GSM7493339"]),
}


def chromosome_of(site: str) -> str | None:
    gene = site.split(":")[0]
    m = SOLYC_RE.match(gene)
    return f"ch{m.group(1)}" if m else None


def divergent_mask(gt: pd.DataFrame, group_a: list[str], group_b: list[str]):
    """True where every member of A is 0/0 and every member of B is 1/1, or vice versa."""
    a = gt.loc[[g for g in group_a if g in gt.index]]
    b = gt.loc[[g for g in group_b if g in gt.index]]
    if a.empty or b.empty:
        return pd.Series(False, index=gt.columns)
    av = a.to_numpy(dtype=float)
    bv = b.to_numpy(dtype=float)
    a_ref = (av == 0).all(axis=0)
    a_alt = (av == 2).all(axis=0)
    b_ref = (bv == 0).all(axis=0)
    b_alt = (bv == 2).all(axis=0)
    return pd.Series((a_ref & b_alt) | (a_alt & b_ref), index=gt.columns)


def per_chromosome(gt: pd.DataFrame, mask: pd.Series) -> pd.DataFrame:
    chroms = pd.Series([chromosome_of(s) for s in gt.columns], index=gt.columns)
    covered = chroms.notna()
    total = chroms[covered].value_counts()
    hits = chroms[covered & mask].value_counts()
    rows = []
    for ch in sorted(total.index):
        n_total = int(total[ch])
        n_hit = int(hits.get(ch, 0))
        # exact binomial: is the divergence rate on this chromosome higher than
        # the panel-wide rate? One-sided.
        from scipy.stats import binomtest
        p = binomtest(n_hit, n_total, float(mask.sum()) / float(covered.sum()),
                      alternative="greater").pvalue if n_total else 1.0
        rows.append({"chromosome": ch, "panel_sites": n_total,
                     "divergent_sites": n_hit,
                     "divergence_frac": round(n_hit / n_total, 5) if n_total else None,
                     "enrichment_p": round(float(p), 6)})
    df = pd.DataFrame(rows)
    bonf = 0.05 / max(1, len(df))
    df["significant_after_bonferroni"] = df["enrichment_p"] < bonf
    return df


def main() -> int:
    out_root = WSL / "out"
    panel_dir = WSL / "t09_panel" / "panel_vcf"
    if not out_root.exists():
        raise SystemExit(f"missing {out_root}")
    INBOX.mkdir(parents=True, exist_ok=True)

    panel = load_site_panel([p for p in out_root.glob("GSM*/*_coding_snps.vcf.gz")
                             if not p.name.endswith(".g.vcf.gz")])
    files = sorted(panel_dir.glob("*_coding_snps.vcf.gz"))
    fm = build_matrices(files, panel=panel, max_het_frac=0.20, homozygous_only=True)
    gt = fm.genotype
    print(f"R2 panel: {gt.shape[1]} sites x {gt.shape[0]} samples")

    summary: dict = {"panel_sites": int(gt.shape[1]), "comparisons": {}}
    all_rows = []
    for name, (ga, gb) in COMPARISONS.items():
        # A group whose samples cover only a couple percent of the panel cannot
        # satisfy "all members fixed", so its divergent count collapses toward
        # zero for reasons unrelated to biology. Guard on coverage.
        cover = {s: float(gt.loc[s].notna().mean()) for s in (ga + gb) if s in gt.index}
        weak = {s: round(c, 3) for s, c in cover.items() if c < 0.5}
        mask = divergent_mask(gt, ga, gb)
        n = int(mask.sum())
        if weak:
            print(f"\n{name}: SKIPPED -- insufficient coverage {weak} "
                  f"(strict all-fixed test needs >=50% of the panel)")
            summary["comparisons"][name] = {
                "status": "skipped_low_coverage", "coverage": weak}
            continue
        profile = per_chromosome(gt, mask)
        profile.insert(0, "comparison", name)
        all_rows.append(profile)
        top = profile.sort_values("divergent_sites", ascending=False).head(3)
        enriched = profile[profile["significant_after_bonferroni"]]
        print(f"\n{name}: {n} divergent sites")
        print(top[["chromosome", "panel_sites", "divergent_sites",
                   "divergence_frac", "enrichment_p"]].to_string(index=False))
        if len(enriched):
            print(f"  enriched after Bonferroni: "
                  f"{list(enriched['chromosome'])}")
        summary["comparisons"][name] = {
            "divergent_sites": n,
            "top_chromosomes": list(top["chromosome"]),
            "enriched_chromosomes": list(enriched["chromosome"]),
            "max_divergence_frac": (
                None if profile.empty else
                round(float(profile["divergence_frac"].max()), 5)),
            "uniform_expected_frac": round(n / gt.shape[1], 5),
        }

    df = pd.concat(all_rows, ignore_index=True)
    df.to_csv(INBOX / "chr_divergence_profile.csv", index=False)
    (INBOX / "t11_chr_scan_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nwrote {INBOX / 'chr_divergence_profile.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
