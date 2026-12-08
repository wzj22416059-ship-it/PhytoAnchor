#!/usr/bin/env python
"""T14 follow-up -- does cross-study identity survive a leave-one-cultivar-out panel?

The main-line R2 panel is the union of every sample's variants, so a cultivar's
own variants help define the panel it is scored on. T14 showed that a panel built
from the samples under test can inflate distances 20x (GSE65242). This is the
control that was missing: for each cultivar, rebuild the panel from the OTHER
cultivars only, then ask whether that cultivar's cross-study replicates are still
closer to each other than to anything else.

If yes, the identity result is not a panel-construction artefact.
If no, the whole R2 line is suspect.

CLI
---
    python scripts/sandbox/rna_snp/loco_panel_control.py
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

INBOX = REPO_ROOT / "tasks" / "inbox" / "T14_cross_study_and_maize"
WSL = Path(r"\\wsl.localhost\Ubuntu\scratch")
BASE = WSL / "loco"

CULTIVARS = {
    "AilsaCraig": ["GSM1564145", "GSM1564146", "GSM7493339", "GSM7493331"],
    "M82": ["GSM5903716", "GSM5903717", "GSM8209505", "GSM8209506"],
    "Moneymaker": ["GSM5050310", "GSM5050311", "GSM8920648", "GSM8920650"],
    "MicroTom": ["GSM5320372", "GSM5320374", "GSM4485162", "GSM4485164"],
}
MANIFEST = REPO_ROOT / "data" / "manifests" / "tomato_snp_proof_16.csv"


def auroc(same: np.ndarray, diff: np.ndarray) -> float | None:
    """P(random same-cultivar pair is closer than a random different pair)."""
    if same.size == 0 or diff.size == 0:
        return None
    return float(mannwhitneyu(-same, -diff, alternative="greater").statistic
                 / (same.size * diff.size))


def analyse(cv: str, samples: list[str], label: dict, study: dict) -> dict:
    d = BASE / cv / "panel_vcf"
    files = sorted(d.glob("*_coding_snps.vcf.gz"))
    if len(files) < 4:
        return {"available": False, "reason": f"{len(files)} vcf"}
    variants = [WSL / "out" / f.name.split("_coding_snps")[0]
                / f"{f.name.split('_coding_snps')[0]}_coding_snps.vcf.gz" for f in files]
    panel = load_site_panel([v for v in variants if v.exists()])
    fm = build_matrices(files, panel=panel, max_het_frac=0.20, homozygous_only=True)
    gt = fm.genotype.loc[[s for s in fm.genotype.index if s in label]]
    dist = ibs_distance(gt)

    idx = list(gt.index)
    held = [s for s in idx if s in samples]
    others = [s for s in idx if s not in samples]
    same = [dist.loc[a, b] for i, a in enumerate(held) for b in held[i + 1:]
            if study[a] != study[b] and not pd.isna(dist.loc[a, b])]
    same_any = [dist.loc[a, b] for i, a in enumerate(held) for b in held[i + 1:]
                if not pd.isna(dist.loc[a, b])]
    diff = [dist.loc[a, b] for a in held for b in others if not pd.isna(dist.loc[a, b])]
    same, same_any, diff = map(np.asarray, (same, same_any, diff))

    # leave-one-out 1-NN for the held-out samples, neighbours from other studies
    ok = tot = 0
    for a in held:
        cands = [b for b in idx if b != a and study[b] != study[a]
                 and not pd.isna(dist.loc[a, b])]
        if not cands:
            continue
        b = min(cands, key=lambda x: dist.loc[a, x])
        ok += label[a] == label[b]
        tot += 1
    return {
        "available": True, "cultivar": cv,
        "n_panel_sites": int(gt.shape[1]),
        "n_held_out_samples": len(held),
        "same_cultivar_cross_study_mean": round(float(same.mean()), 6) if same.size else None,
        "different_cultivar_mean": round(float(diff.mean()), 6) if diff.size else None,
        "margin": (round(float(diff.mean() - same.mean()), 6)
                   if same.size and diff.size else None),
        "auroc": None if auroc(same, diff) is None else round(auroc(same, diff), 4),
        "mannwhitney_p_one_sided": (
            None if not (same.size and diff.size)
            else float(f"{mannwhitneyu(same, diff, alternative='less').pvalue:.3e}")),
        "loo_1nn": f"{ok}/{tot}",
        "n_same_pairs": int(same.size), "n_diff_pairs": int(diff.size),
    }


def main() -> int:
    man = pd.read_csv(MANIFEST)
    label = dict(zip(man["gsm"], man["canonical_cultivar"]))
    study = dict(zip(man["gsm"], man["gse"]))
    out = {"task": "T14 follow-up leave-one-cultivar-out panel control",
           "note": ("Each panel is built ONLY from the cultivars not under test, so "
                    "the held-out cultivar's own variants never help define the panel "
                    "that scores it."),
           "results": {}}
    for cv, samples in CULTIVARS.items():
        r = analyse(cv, samples, label, study)
        out["results"][cv] = r
        print(json.dumps(r, ensure_ascii=False))

    ok = [r for r in out["results"].values()
          if r.get("available") and (r.get("auroc") or 0) > 0.5]
    out["verdict"] = (
        f"{len(ok)}/{len([r for r in out['results'].values() if r.get('available')])} "
        "cultivars keep AUROC > 0.5 on a panel that never saw their own variants")
    (INBOX / "loco_panel_control.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("\n" + out["verdict"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
