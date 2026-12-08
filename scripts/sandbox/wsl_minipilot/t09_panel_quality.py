#!/usr/bin/env python
"""T09 panel-quality diagnosis: is the SNP panel measuring genotype at all?

Motivation: the cross-study 1-NN fails (28.6%). Sweeping ``min_dp`` across an
11x range of site counts changes nothing, so "too few sites" is ruled out.
This script tests the next hypothesis -- that the panel is dominated by
*intra-individual* variation (paralogous multi-mapping, RNA editing, ASE) rather
than by differences between cultivars.

Two numbers decide it:
  1. the genotype composition and the fraction of sites carrying any
     heterozygous call. Highly inbred tomato cultivars should be nearly
     homozygous, so a high het rate means the panel is noise;
  2. the identity test restricted to homo-fixed sites. If the real signal were
     merely buried in noise, cleaning should sharpen it.

CLI
---
    python scripts/sandbox/wsl_minipilot/t09_panel_quality.py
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
)

INBOX = REPO_ROOT / "tasks" / "inbox" / "T09_real_snp_16"
WSL = Path(r"\\wsl.localhost\Ubuntu\scratch")


def _restrict(dist: pd.DataFrame, label: dict) -> pd.DataFrame:
    """Keep only samples that are in the T09 manifest (the panel dir may hold extras)."""
    keep = [s for s in dist.index if s in label and s in dist.columns]
    return dist.loc[keep, keep]


def cross_study_1nn(dist: pd.DataFrame, label: dict, study: dict) -> tuple[int, int, list]:
    dist = _restrict(dist, label)
    usable = [s for s in dist.index
              if dist.loc[s, dist.index].notna().sum() >= len(dist.index) - 2]
    ok = tot = 0
    rows = []
    for a in usable:
        cands = [b for b in usable
                 if b != a and study.get(b) != study.get(a) and not pd.isna(dist.loc[a, b])]
        if not cands:
            continue
        b = min(cands, key=lambda x: dist.loc[a, x])
        ok += label[a] == label[b]
        tot += 1
        rows.append({"sample": a, "cultivar": label[a], "nearest": b,
                     "nearest_cultivar": label[b],
                     "ibs": round(float(dist.loc[a, b]), 5),
                     "correct": bool(label[a] == label[b])})
    return ok, tot, rows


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
    gap = float(np.mean(diff) - np.mean(across)) if across else float("nan")
    p = float(mannwhitneyu(across, diff, alternative="less").pvalue) if across and diff else float("nan")
    return {"same_cultivar_cross_study_mean": round(float(np.mean(across)), 5) if across else None,
            "different_cultivar_mean": round(float(np.mean(diff)), 5) if diff else None,
            "separation": round(gap, 5),
            "mannwhitney_p": round(p, 4)}


def main() -> int:
    out_root = WSL / "out"
    panel_dir = WSL / "t09_panel" / "panel_vcf"
    if not out_root.exists():
        raise SystemExit(f"missing {out_root}")

    panel = load_site_panel([p for p in out_root.glob("GSM*/*_coding_snps.vcf.gz")
                             if not p.name.endswith(".g.vcf.gz")])
    files = sorted(panel_dir.glob("*_coding_snps.vcf.gz"))
    fm = build_matrices(files, panel=panel, min_dp=10)
    g = fm.genotype
    vals = g.to_numpy()
    finite = np.isfinite(vals)

    comp = {
        "n_samples": int(g.shape[0]),
        "n_sites": int(g.shape[1]),
        "n_calls": int(finite.sum()),
        "frac_hom_ref": round(float(np.mean(vals[finite] == 0)), 4),
        "frac_het": round(float(np.mean(vals[finite] == 1)), 4),
        "frac_hom_alt": round(float(np.mean(vals[finite] == 2)), 4),
    }

    keeps, has_het = [], 0
    for j in range(g.shape[1]):
        col = vals[:, j][np.isfinite(vals[:, j])]
        if len(col) < 6:
            continue
        if (col == 1).any():
            has_het += 1
        else:
            keeps.append(j)
    comp["sites_with_any_het"] = has_het
    comp["sites_homo_fixed"] = len(keeps)
    comp["frac_sites_with_any_het"] = round(has_het / max(1, has_het + len(keeps)), 4)

    meta = pd.read_csv(REPO_ROOT / "data" / "manifests" / "tomato_snp_proof_16.csv")
    label = dict(zip(meta["gsm"], meta["canonical_cultivar"]))
    study = dict(zip(meta["gsm"], meta["gse"]))

    full = {"panel": "all", **comp}
    ok, tot, rows = cross_study_1nn(ibs_distance(g), label, study)
    full.update({"cross_study_1nn": f"{ok}/{tot}", **separation(ibs_distance(g), label, study)})

    gf = g.iloc[:, keeps]
    ok_f, tot_f, rows_f = cross_study_1nn(ibs_distance(gf), label, study)
    homo = {"panel": "homo_fixed_only", "n_sites": len(keeps),
            "cross_study_1nn": f"{ok_f}/{tot_f}",
            **separation(ibs_distance(gf), label, study)}

    out = {"genotype_composition": comp, "all_sites": full, "homo_fixed_sites": homo}
    (INBOX / "real_16_panel_quality.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    pd.DataFrame(rows_f).to_csv(INBOX / "real_16_homofixed_1nn.csv", index=False)

    print(json.dumps(out, indent=2, ensure_ascii=False))
    if comp["frac_het"] > 0.30:
        print("\n=> het fraction far above what inbred cultivars allow: the panel is")
        print("   dominated by intra-individual artefacts (paralogs / RNA editing / ASE),")
        print("   not by cultivar-diagnostic variants.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
