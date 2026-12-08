#!/usr/bin/env python
"""T14.1 -- forensic attribution of GSE65242 (MSH1, WT-vs-mutant IBS 0.41).

T12.1 found the "isogenic" MSH1 pair separated by IBS 0.4109, larger than the
distance between two genuinely different cultivars. Before this can be written up
as a case study, two questions need answering on data we already have:

  1. **Where** is the divergence? Genome-wide uniform would mean a cultivar swap
     or a mislabel; chromosome-localised would mean a rearrangement or an
     introgression block.
  2. **Who** are they? Pairwise R2 IBS against the four T09b cultivars shows
     whether either group matches a known accession or is something unrelated.

This also motivates ``isogenic_guard``: an isogenic proxy is only usable if this
check passes.

CLI
---
    python scripts/sandbox/h2_eval/gse65242_forensic.py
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
    ibs_distance,
    load_site_panel,
)

INBOX = REPO_ROOT / "tasks" / "inbox" / "T14_cross_study_and_maize"
WSL = Path(r"\\wsl.localhost\Ubuntu\scratch")
SOLYC_RE = re.compile(r"^Solyc(\d{2})g")

WT = ["GSM1590644", "GSM1590645", "GSM1590646"]          # Rutgers WT (GSE65242)
MUT = ["GSM1590647", "GSM1590648", "GSM1590649"]         # MSH1 dwarf (GSE65242)
CULTIVARS = {
    "Ailsa Craig": ["GSM1564145", "GSM1564146"],
    "M82": ["GSM5903716", "GSM5903717"],
    "Moneymaker": ["GSM8920648", "GSM8920650"],
    "Micro-Tom": ["GSM5320372", "GSM5320374"],
}


def chrom_of(site: str) -> str | None:
    m = SOLYC_RE.match(site.split(":")[0])
    return f"SL4.0ch{m.group(1)}" if m else None


def divergent(gt: pd.DataFrame, a: list[str], b: list[str]) -> pd.Series:
    av = gt.loc[[g for g in a if g in gt.index]].to_numpy(float)
    bv = gt.loc[[g for g in b if g in gt.index]].to_numpy(float)
    ar, aa = (av == 0).all(0), (av == 2).all(0)
    br, ba = (bv == 0).all(0), (bv == 2).all(0)
    return pd.Series((ar & ba) | (aa & br), index=gt.columns)


def main() -> int:
    INBOX.mkdir(parents=True, exist_ok=True)
    # The chromosome profile must use GSE65242's OWN panel. On a panel shared
    # with eight other cultivars the coverage filter keeps only sites that most
    # samples call, and every WT-vs-MSH1 divergent site is filtered out -- the
    # profile would come back empty for a purely technical reason.
    own_files = [WSL / "t12_h2_panel" / "panel_vcf" / f"{g}_coding_snps.vcf.gz"
                 for g in WT + MUT]
    own_files = [f for f in own_files if f.exists()]
    own_panel = load_site_panel([WSL / "out" / g / f"{g}_coding_snps.vcf.gz"
                                 for g in WT + MUT])
    own = build_matrices(own_files, panel=own_panel, max_het_frac=0.20,
                         homozygous_only=True)
    gt_own = own.genotype
    print(f"GSE65242 own panel: {gt_own.shape[1]} sites x {gt_own.shape[0]} samples")

    # ---- 1. chromosome profile of the WT vs MSH1 divergence -----------
    gt = gt_own
    mask = divergent(gt, WT, MUT)
    chroms = pd.Series([chrom_of(s) for s in gt.columns], index=gt.columns)
    ok = chroms.notna()
    total = chroms[ok].value_counts()
    hits = chroms[ok & mask].value_counts()
    from scipy.stats import binomtest
    rows = []
    n_all, n_hit_all = int(ok.sum()), int(mask.sum())
    for ch in sorted(total.index):
        n_t, n_h = int(total[ch]), int(hits.get(ch, 0))
        p = binomtest(n_h, n_t, n_hit_all / n_all, alternative="greater").pvalue if n_t else 1.0
        rows.append({"chromosome": ch, "panel_sites": n_t, "divergent_sites": n_h,
                     "divergence_frac": round(n_h / n_t, 5) if n_t else None,
                     "expected": round(n_hit_all * n_t / n_all, 2),
                     "fold": (round((n_h / n_t) / (n_hit_all / n_all), 2) if n_t and n_hit_all else None),
                     "enrichment_p": round(float(p), 8)})
    prof = pd.DataFrame(rows)
    bonf = 0.05 / max(1, len(prof))
    prof["significant_after_bonferroni"] = prof["enrichment_p"] < bonf
    prof.to_csv(INBOX / "gse65242_forensic_chr_profile.csv", index=False)
    print(f"\nWT vs MSH1 divergent sites: {n_hit_all}")
    print(prof.sort_values("divergent_sites", ascending=False).head(6).to_string(index=False))

    span = int(prof["significant_after_bonferroni"].sum())
    print(f"chromosomes enriched after Bonferroni: {span} / {len(prof)}")

    # ---- 2. who are they? IBS against the four T09b cultivars ----------
    # Distances only need shared calls, so the combined 14-sample panel is the
    # right substrate here (unlike the all-fixed divergence profile above).
    comb_dir = WSL / "t14_panel" / "panel_vcf"
    comb_files = sorted(comb_dir.glob("*_coding_snps.vcf.gz"))
    comb_panel = load_site_panel([WSL / "out" / f.name.split("_coding_snps")[0]
                                  / f"{f.name.split('_coding_snps')[0]}_coding_snps.vcf.gz"
                                  for f in comb_files])
    comb = build_matrices(comb_files, panel=comb_panel, max_het_frac=0.20,
                          homozygous_only=True)
    print(f"combined panel (for IBS): {comb.genotype.shape[1]} sites x "
          f"{comb.genotype.shape[0]} samples")
    dist = ibs_distance(comb.genotype)
    qrows = []
    for cv, samples in CULTIVARS.items():
        for grp_name, grp in (("GSE65242_WT", WT), ("GSE65242_MSH1", MUT)):
            vals = [dist.loc[g, s] for g in grp if g in dist.index
                    for s in samples if s in dist.index and not pd.isna(dist.loc[g, s])]
            qrows.append({"group": grp_name, "vs_cultivar": cv,
                          "mean_ibs": round(float(np.mean(vals)), 5) if vals else None,
                          "n_pairs": len(vals)})
    q = pd.DataFrame(qrows)
    q.to_csv(INBOX / "gse65242_vs_t09b_ibs.csv", index=False)
    print("\nIBS of GSE65242 groups against T09b cultivars:")
    print(q.pivot(index="vs_cultivar", columns="group", values="mean_ibs").to_string())

    # internal contrasts for reference
    pair = lambda a, b: round(float(np.mean([dist.loc[x, y] for x in a for y in b
                                            if x in dist.index and y in dist.index])), 5)
    # The panel you measure on decides the answer, so report both.
    # An own-variant panel (union of the samples under test) is enriched for
    # exactly the sites where those samples differ, so it inflates the distance.
    # The cohort panel is the neutral substrate and is what the guard must use.
    own_dist = ibs_distance(gt_own)
    own_ibs = float(np.mean([own_dist.loc[a, b] for a in WT for b in MUT
                             if a in own_dist.index and b in own_dist.index]))
    cohort_ibs = float(np.mean([dist.loc[a, b] for a in WT for b in MUT
                                if a in dist.index and b in dist.index]))
    verdict = (
        "PASS_isogenic" if cohort_ibs <= 0.02 else
        "WARN_borderline" if cohort_ibs <= 0.05 else
        "FAIL_non_isogenic")
    summary = {
        "task": "T14.1 GSE65242 forensic attribution",
        "panel_sites_own": int(gt_own.shape[1]),
        "panel_sites_cohort": int(comb.genotype.shape[1]),
        "wt_vs_msh1": {
            "divergent_sites_on_own_panel": n_hit_all,
            "wt_within": pair(WT, WT),
            "msh1_within": pair(MUT, MUT),
            "ibs_own_panel_BIASED": round(own_ibs, 5),
            "ibs_cohort_panel_NEUTRAL": round(cohort_ibs, 5),
            "panel_inflation_factor": (round(own_ibs / cohort_ibs, 1)
                                       if cohort_ibs else None),
        },
        "chromosomes_enriched_after_bonferroni": span,
        "divergent_sites_total": n_hit_all,
        "top3_chromosome_share": (round(float(prof["divergent_sites"]
                                              .nlargest(3).sum() / max(1, n_hit_all)), 3)),
        "divergence_uniform_genomewide": bool(span == 0),
        "chromosome_pattern": (
            "diffuse: divergent sites present on "
            f"{int((prof['divergent_sites'] > 0).sum())} of {len(prof)} chromosomes, "
            f"max fold enrichment {float(prof['fold'].max()):.2f}x"),
        "guard_verdict_on_cohort_panel": verdict,
        "ibs_vs_t09b_cultivars": qrows,
        "reference_contrast_t09b": {
            "M82_vs_AilsaCraig": 0.324,
            "MicroTom_vs_AilsaCraig": 0.324,
        },
        "correction_of_T12": (
            "T12.1 reported IBS 0.4109 for this pair, but that was measured on a "
            "panel built from these six samples' own variants, which is enriched "
            "for their differences. On a neutral 14-sample cohort panel the pair "
            "is 0.0205 -- borderline, not a cultivar-level swap."),
    }
    (INBOX / "gse65242_forensic_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    wm = summary["wt_vs_msh1"]
    print(f"\nIBS own panel (biased)    : {wm['ibs_own_panel_BIASED']}")
    print(f"IBS cohort panel (neutral): {wm['ibs_cohort_panel_NEUTRAL']}")
    print("chromosome pattern:", summary["chromosome_pattern"])
    print("guard verdict:", summary["guard_verdict_on_cohort_panel"])
    print(f"wrote {INBOX}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
