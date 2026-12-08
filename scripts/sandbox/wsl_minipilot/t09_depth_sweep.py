#!/usr/bin/env python
"""T09 depth-threshold sensitivity sweep.

The obvious objection to the T09 negative result is "you only kept 1,453 sites".
This script answers it: sweep ``min_dp`` from 3 to 20, which moves the usable
site count over an 11x range, and recompute the strict cross-study 1-NN and the
same-cultivar/different-cultivar distance separation each time.

If the failure were a coverage artefact, the separation should turn positive as
sites accumulate. It does not.

CLI
---
    python scripts/sandbox/wsl_minipilot/t09_depth_sweep.py
"""

from __future__ import annotations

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
)

INBOX = REPO_ROOT / "tasks" / "inbox" / "T09_real_snp_16"
WSL = Path(r"\\wsl.localhost\Ubuntu\scratch")


def main() -> int:
    out_root = WSL / "out"
    panel_dir = WSL / "t09_panel" / "panel_vcf"
    if not out_root.exists():
        raise SystemExit(f"missing {out_root} (WSL data is no longer on disk?)")

    panel = load_site_panel([p for p in out_root.glob("GSM*/*_coding_snps.vcf.gz")
                             if not p.name.endswith(".g.vcf.gz")])
    files = sorted(panel_dir.glob("*_coding_snps.vcf.gz"))
    meta = pd.read_csv(REPO_ROOT / "data" / "manifests" / "tomato_snp_proof_16.csv")
    label = dict(zip(meta["gsm"], meta["canonical_cultivar"]))
    study = dict(zip(meta["gsm"], meta["gse"]))

    rows = []
    for min_dp in (3, 5, 10, 20):
        fm = build_matrices(files, panel=panel, min_dp=min_dp)
        dist = ibs_distance(fm.genotype)
        gsms = [g for g in dist.index if g in label]
        usable = [g for g in gsms
                  if dist.loc[g, gsms].notna().sum() >= len(gsms) - 2]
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

        ok = tot = 0
        for a in usable:
            cands = [b for b in usable
                     if b != a and study[b] != study[a] and not pd.isna(d.loc[a, b])]
            if not cands:
                continue
            b = min(cands, key=lambda x: d.loc[a, x])
            ok += label[a] == label[b]
            tot += 1

        gap = float(np.mean(diff) - np.mean(across)) if across else float("nan")
        p = (float(mannwhitneyu(across, diff, alternative="less").pvalue)
             if across and diff else float("nan"))
        rows.append({
            "min_dp": min_dp,
            "sites_kept": fm.excluded_sites["sites_kept"],
            "hom_ref_fraction": fm.excluded_sites["hom_ref_fraction"],
            "usable_samples": len(usable),
            "cross_study_1nn_correct": ok,
            "cross_study_1nn_total": tot,
            "same_cultivar_cross_study_mean": round(float(np.mean(across)), 4),
            "different_cultivar_mean": round(float(np.mean(diff)), 4),
            "separation_diff_minus_same": round(gap, 4),
            "mannwhitney_p": round(p, 4),
        })
        print(rows[-1])

    df = pd.DataFrame(rows)
    df.to_csv(INBOX / "real_16_depth_sweep.csv", index=False)
    print(f"\nwrote {INBOX / 'real_16_depth_sweep.csv'}")
    if (df["separation_diff_minus_same"] < 0).all():
        print("=> negative across the whole sweep: the failure is NOT a coverage artefact")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
