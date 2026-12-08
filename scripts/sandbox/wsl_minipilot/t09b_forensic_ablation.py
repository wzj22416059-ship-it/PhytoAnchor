#!/usr/bin/env python
"""T09b forensic ablation -- fix the two P0 bugs and see how much comes back.

ZERO DOWNLOAD: reuses the 14 real gVCFs already on disk plus the panel subset in
``/scratch/t09_panel/panel_vcf``.

The two bugs being repaired (both in ``vcf_fingerprint.py``):

  Bug 1  ``max_block_len=200`` discarded gVCF reference blocks longer than 200 bp.
         On conserved CDS ``bcftools call -m -g 10`` emits 500-3000 bp blocks, so
         a large share of the homozygous-reference evidence was thrown away.
  Bug 2  the allele-support test required BOTH ``ref_d`` and ``alt_d`` >= 3. At
         depth ~100 a genuine homozygote always carries a couple of error reads,
         so a real 1/1 (AD=1,99) died on ``ref_d=1`` and a real 0/0 (AD=99,1)
         died on ``alt_d=1``. What survived was the 0/1 paralog/RNA-editing
         noise -- which is why the T09 panel looked 54% heterozygous and why
         cross-study identity failed.

Ladder
------
  R0  legacy: max_block_len=200 + old allele-support rule   (reproduces T09)
  R1  bugs fixed only
  R2  R1 + max_het_frac=0.20 + homozygous_only              (drop paralog/editing)
  R3  R2 + require >=2 samples 0/0 and >=2 samples 1/1      (drop single-study artefacts)
  R4  R3 restricted to the modern paired-end cohort (drop GSE64087)

CLI
---
    python scripts/sandbox/wsl_minipilot/t09b_forensic_ablation.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.rna_snp.vcf_fingerprint import (  # noqa: E402
    build_matrices,
    ibs_distance,
    load_site_panel,
    vaf_correlation,
)

INBOX = REPO_ROOT / "tasks" / "inbox" / "T09b_forensic_snp"
WSL = Path(r"\\wsl.localhost\Ubuntu\scratch")
LEGACY_STUDY = "GSE64087"          # 2014, 50 bp single-end, 58.9% duplication


def _restrict(dist: pd.DataFrame, label: dict) -> pd.DataFrame:
    keep = [s for s in dist.index if s in label and s in dist.columns]
    return dist.loc[keep, keep]


def cross_study_1nn(dist: pd.DataFrame, label: dict, study: dict) -> tuple[int, int]:
    dist = _restrict(dist, label)
    usable = [s for s in dist.index
              if dist.loc[s, dist.index].notna().sum() >= len(dist.index) - 2]
    ok = tot = 0
    for a in usable:
        cands = [b for b in usable
                 if b != a and study.get(b) != study.get(a) and not pd.isna(dist.loc[a, b])]
        if not cands:
            continue
        b = min(cands, key=lambda x: dist.loc[a, x])
        ok += label[a] == label[b]
        tot += 1
    return ok, tot


def separation(dist: pd.DataFrame, label: dict, study: dict) -> dict:
    dist = _restrict(dist, label)
    usable = [s for s in dist.index
              if dist.loc[s, dist.index].notna().sum() >= len(dist.index) - 2]
    d = dist.loc[usable, usable]
    across, diff = [], []
    for i, a in enumerate(usable):
        for b in usable[i + 1:]:
            v = d.loc[a, b]
            if pd.isna(v) or label[a] != label[b]:
                continue
            diff.append(v)
            if study[a] != study[b]:
                across.append(v)
    if not across or not diff:
        return {"same_across": None, "diff": None, "gap": None, "p": None}
    gap = float(np.mean(diff) - np.mean(across))
    p = float(mannwhitneyu(across, diff, alternative="less").pvalue)
    return {"same_across": round(float(np.mean(across)), 5),
            "diff": round(float(np.mean(diff)), 5),
            "gap": round(gap, 5), "p": round(p, 4)}


def composition(gt: pd.DataFrame) -> dict:
    v = gt.to_numpy(dtype=np.float64)
    f = np.isfinite(v)
    if not f.any():
        return {"hom_ref": None, "het": None, "hom_alt": None}
    return {"hom_ref": round(float((v[f] == 0).mean()), 4),
            "het": round(float((v[f] == 1).mean()), 4),
            "hom_alt": round(float((v[f] == 2).mean()), 4)}


def main() -> int:
    out_root = WSL / "out"
    panel_dir = WSL / "t09_panel" / "panel_vcf"
    if not out_root.exists():
        raise SystemExit(f"missing {out_root} (zero-download requirement)")
    INBOX.mkdir(parents=True, exist_ok=True)

    panel = load_site_panel([p for p in out_root.glob("GSM*/*_coding_snps.vcf.gz")
                             if not p.name.endswith(".g.vcf.gz")])
    files = sorted(panel_dir.glob("*_coding_snps.vcf.gz"))
    meta = pd.read_csv(REPO_ROOT / "data" / "manifests" / "tomato_snp_proof_16.csv")
    label = dict(zip(meta["gsm"], meta["canonical_cultivar"]))
    study = dict(zip(meta["gsm"], meta["gse"]))

    configs = {
        "R0_legacy": dict(max_block_len=200, legacy_alt_filter=True),
        "R1_bugs_fixed": dict(),
        "R2_drop_paralog": dict(max_het_frac=0.20, homozygous_only=True),
        "R3_strict_biallelic": dict(max_het_frac=0.20, homozygous_only=True,
                                    min_minor_hom=2),
    }

    rows, r2_fm = [], None
    for name, kw in configs.items():
        fm = build_matrices(files, panel=panel, **kw)
        dist = ibs_distance(fm.genotype)
        ok, tot = cross_study_1nn(dist, label, study)
        sep = separation(dist, label, study)
        comp = composition(fm.genotype)
        rows.append({
            "tier": name,
            "sites": fm.excluded_sites["sites_kept"],
            "hom_ref_frac": fm.excluded_sites.get("hom_ref_fraction"),
            "dropped_high_het": fm.excluded_sites.get("sites_dropped_high_het"),
            "dropped_min_allele": fm.excluded_sites.get("sites_dropped_min_allele_hom"),
            **comp, "cross_study_1nn": f"{ok}/{tot}", **sep,
        })
        print(f"{name:22s} sites={rows[-1]['sites']:5d} "
              f"hom_ref={comp['hom_ref']} het={comp['het']} hom_alt={comp['hom_alt']} "
              f"1nn={ok}/{tot} gap={sep['gap']} p={sep['p']}", flush=True)
        if name == "R2_drop_paralog":
            r2_fm = fm
            dist.to_csv(INBOX / "t09b_r2_ibs_distance.csv")
            vaf_correlation(fm.vaf).to_csv(INBOX / "t09b_r2_vaf_correlation.csv")

    # R4: same filters as R3, minus the 2014 single-end study
    modern = [f for f in files if f.name.split("_coding_snps")[0] not in
              {g for g, s in study.items() if s == LEGACY_STUDY}]
    fm4 = build_matrices(modern, panel=panel, max_het_frac=0.20,
                         homozygous_only=True, min_minor_hom=2)
    dist4 = ibs_distance(fm4.genotype)
    ok4, tot4 = cross_study_1nn(dist4, label, study)
    sep4 = separation(dist4, label, study)
    comp4 = composition(fm4.genotype)
    rows.append({"tier": "R4_modern_only", "sites": fm4.excluded_sites["sites_kept"],
                 "hom_ref_frac": fm4.excluded_sites.get("hom_ref_fraction"),
                 "dropped_high_het": fm4.excluded_sites.get("sites_dropped_high_het"),
                 "dropped_min_allele": fm4.excluded_sites.get("sites_dropped_min_allele_hom"),
                 **comp4, "cross_study_1nn": f"{ok4}/{tot4}", **sep4})
    print(f"{'R4_modern_only':22s} sites={rows[-1]['sites']:5d} "
          f"1nn={ok4}/{tot4} gap={sep4['gap']} p={sep4['p']}", flush=True)

    # ---------------- forensic diagnostic on GSE64087 ----------------
    forensic = {"study": LEGACY_STUDY, "samples": []}
    if r2_fm is not None:
        gt = r2_fm.genotype
        for gsm in ("GSM1564145", "GSM1564146"):
            if gsm in gt.index:
                c = composition(gt.loc[[gsm]])
                forensic["samples"].append({"gsm": gsm, **c})
        a, b = "GSM1564145", "GSM7493339"       # same cultivar, different study
        d_r2 = ibs_distance(gt)
        if a in d_r2.index and b in d_r2.index:
            forensic["ibs_GSE64087_vs_GSE235023_R2"] = round(float(d_r2.loc[a, b]), 5)
        if "GSM1564145" in gt.index:
            mine = gt.loc["GSM1564145"]
            others = gt.drop(index=["GSM1564145", "GSM1564146"], errors="ignore")
            solo = mine[(mine == 2) & (others.notna() & (others == 0)).all(axis=0)]
            forensic["n_sites_where_GSE64087_is_1of1_hom_alt"] = int(len(solo))

    pd.DataFrame(rows).to_csv(INBOX / "t09b_ablation_summary.csv", index=False)
    (INBOX / "t09b_forensic_diagnostics.json").write_text(
        json.dumps(forensic, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("\n=== forensic ===")
    print(json.dumps(forensic, indent=2, ensure_ascii=False))
    print(f"\nwrote {INBOX}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
