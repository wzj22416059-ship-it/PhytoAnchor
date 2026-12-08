#!/usr/bin/env python
"""T11.2 -- real coding-region RNA-SNP depth saturation curve.

Literature (Muller 2025, NGSCheckMate 2017) claims 500k-1M reads saturate SNP
calling. This measures it on real tomato CDS.

Two M82 samples from different studies (GSE264066 leaf / GSE196887 root) are
re-genotyped at 250k / 500k / 1M / 2M / 5M fragments by ``t11_depth_ladder.sh``.

Metric note: the ladder emits ``bcftools call -mv`` (variant-only), so there are
no hom-ref records and a genotype matrix would be meaningless. Two quantities are
therefore reported:

  * ``usable_*`` -- confidently called variant sites per sample, using the same
    AD/VAF rule as the R2 panel (DP>=10; VAF<=0.05 or >=0.95 passes regardless of
    minor-allele count; otherwise both alleles need >=3 reads);
  * ``jaccard`` -- agreement between the two *same-cultivar* samples on which
    sites are confidently variant. If 500k-1M really saturated, this would
    plateau there.

CLI
---
    python scripts/sandbox/wsl_minipilot/t11_depth_saturation.py
"""

from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
INBOX = REPO_ROOT / "tasks" / "inbox" / "T11_snp_deepdive"
WSL = Path(r"\\wsl.localhost\Ubuntu\scratch")
SAMPLES = ["SRR28704531", "SRR18052905"]
DEPTHS = [250_000, 500_000, 1_000_000, 2_000_000, 5_000_000]
MIN_DP = 10
MIN_ALT_DEPTH = 3


def passing_sites(vcf: Path) -> set[str]:
    keys: set[str] = set()
    with gzip.open(vcf, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            fmt = p[8].split(":")
            vals = p[9].split(":")
            rec = dict(zip(fmt, vals, strict=False))
            ad = rec.get("AD", "")
            if ad in ("", ".") or "," not in ad:
                continue
            try:
                ref_d, alt_d = (int(x) for x in ad.split(",")[:2])
                dp = int(rec.get("DP", ref_d + alt_d) or 0)
            except ValueError:
                continue
            if dp < MIN_DP:
                continue
            vaf = alt_d / dp if dp else 0.0
            if vaf <= 0.05 or vaf >= 0.95:
                keys.add(f"{p[0]}:{p[1]}")
            elif alt_d >= MIN_ALT_DEPTH and ref_d >= MIN_ALT_DEPTH:
                keys.add(f"{p[0]}:{p[1]}")
    return keys


def main() -> int:
    INBOX.mkdir(parents=True, exist_ok=True)
    rows = []
    for depth in DEPTHS:
        sets, usable = {}, {}
        for srr in SAMPLES:
            v = WSL / "t11" / srr / f"{srr}_d{depth}.vcf.gz"
            if not v.exists():
                continue
            sets[srr] = passing_sites(v)
            usable[srr] = len(sets[srr])
        if len(sets) < 2:
            print(f"depth {depth}: {len(sets)} vcf(s), skipped")
            continue
        a, b = sets[SAMPLES[0]], sets[SAMPLES[1]]
        inter, union = len(a & b), len(a | b)
        rows.append({
            "depth": depth,
            f"usable_{SAMPLES[0]}": usable[SAMPLES[0]],
            f"usable_{SAMPLES[1]}": usable[SAMPLES[1]],
            "intersection": inter,
            "union": union,
            "jaccard": round(inter / union, 4) if union else None,
        })
        print(f"depth {depth:>9,}: usable={usable[SAMPLES[0]]:5d}/"
              f"{usable[SAMPLES[1]]:5d} inter={inter:5d} jaccard="
              f"{rows[-1]['jaccard']}", flush=True)

    df = pd.DataFrame(rows)
    if df.empty:
        print("no data")
        return 1
    df["usable_mean"] = (df[f"usable_{SAMPLES[0]}"] + df[f"usable_{SAMPLES[1]}"]) / 2
    df["fold_gain_usable"] = (df["usable_mean"] / df["usable_mean"].shift(1)).round(2)
    df["fold_gain_jaccard"] = (df["jaccard"] / df["jaccard"].shift(1)).round(3)
    df.to_csv(INBOX / "real_depth_saturation_curve.csv", index=False)

    peak = float(df["usable_mean"].max())
    at_1m = df.loc[df.depth == 1_000_000, "usable_mean"]
    summary = {
        "depths": [int(x) for x in df["depth"]],
        "usable_mean": [round(float(x), 1) for x in df["usable_mean"]],
        "jaccard": [None if pd.isna(x) else float(x) for x in df["jaccard"]],
        "fold_gain_usable_vs_prev": [None if pd.isna(x) else float(x)
                                     for x in df["fold_gain_usable"]],
        "saturated_by_1M": bool(len(at_1m) and float(at_1m.iloc[0]) >= 0.9 * peak),
        "usable_at_1M": None if at_1m.empty else round(float(at_1m.iloc[0]), 1),
        "usable_at_5M": round(peak, 1),
    }
    (INBOX / "t11_depth_saturation_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("\n" + df.to_string(index=False))
    print(f"\nsaturated by 1M? {summary['saturated_by_1M']} "
          f"(1M={summary['usable_at_1M']} vs 5M={summary['usable_at_5M']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
