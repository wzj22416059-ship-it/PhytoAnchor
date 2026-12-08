#!/usr/bin/env python
"""T09 identity test -- the honest version.

The naive 1-NN over all 16 samples scores 13/14 = 92.9%, which looks like a
triumph. It is not: every nearest neighbour turn out to be the sample's own
study-mate, because each study contributes only one cultivar. The metric is
therefore recovering *study batch*, not *genotype*.

This script separates the two questions:

1. **within+across 1-NN** (what the T09 packet literally asks for) -- reported
   only so the artefact is visible;
2. **strictly cross-study 1-NN** -- the sample's own study is excluded from the
   candidate set. This is the only version that tests the Task-4 premise
   ("RNA-SNP identifies cultivar across studies").

It also decomposes the distance distribution into
same-cultivar/same-study, same-cultivar/different-study and
different-cultivar, because that decomposition is what actually explains the
result.

CLI
---
    python scripts/sandbox/wsl_minipilot/t09_identity_test.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

REPO_ROOT = Path(__file__).resolve().parents[3]
INBOX = REPO_ROOT / "tasks" / "inbox" / "T09_real_snp_16"


def load() -> tuple[pd.DataFrame, dict[str, str], dict[str, str]]:
    dist = pd.read_csv(INBOX / "real_16_ibs_distance.csv", index_col=0)
    meta = pd.read_csv(REPO_ROOT / "data" / "manifests" / "tomato_snp_proof_16.csv")
    label = dict(zip(meta["gsm"], meta["canonical_cultivar"]))
    study = dict(zip(meta["gsm"], meta["gse"]))
    return dist, label, study


def cross_study_1nn(dist: pd.DataFrame, label: dict, study: dict) -> pd.DataFrame:
    """Nearest neighbour that comes from a DIFFERENT study."""
    samples = list(dist.index)
    rows = []
    for a in samples:
        cands = [b for b in samples
                 if b != a and study.get(b) != study.get(a)
                 and not pd.isna(dist.loc[a, b])]
        if not cands:
            continue
        b = min(cands, key=lambda x: dist.loc[a, x])
        rows.append({
            "sample": a, "cultivar": label[a], "study": study[a],
            "nearest_other_study": b, "nearest_cultivar": label[b],
            "nearest_study": study[b],
            "ibs": round(float(dist.loc[a, b]), 4),
            "correct": bool(label[a] == label[b]),
        })
    return pd.DataFrame(rows)


def main() -> int:
    dist, label, study = load()
    samples = [s for s in dist.index if s in label]

    # samples with no shared site at all cannot be compared
    usable = [s for s in samples
              if dist.loc[s, samples].notna().sum() >= len(samples) - 2]
    dropped = [s for s in samples if s not in usable]
    d = dist.loc[usable, usable]
    print(f"samples: {len(samples)} | usable: {len(usable)} | dropped (no overlap): {dropped}")

    D = d.fillna(np.inf).to_numpy()
    np.fill_diagonal(D, np.inf)

    # ---- 1. the naive version (includes own study) -----------------------
    correct = 0
    for i, a in enumerate(usable):
        j = int(np.argmin(D[i]))
        correct += label[a] == label[usable[j]]
    naive = correct / len(usable)
    print(f"\n[1] naive 1-NN (own study allowed) : {correct}/{len(usable)} = {naive:.3f}")

    # ---- 2. strictly cross-study ----------------------------------------
    det = cross_study_1nn(d, label, study)
    acc = det["correct"].mean() if len(det) else float("nan")
    print(f"[2] STRICT cross-study 1-NN      : {int(det['correct'].sum())}/{len(det)} = {acc:.3f}")
    print(det.to_string(index=False))
    det.to_csv(INBOX / "real_16_cross_study_1nn.csv", index=False)

    # ---- 3. distance decomposition --------------------------------------
    within, across, diff = [], [], []
    for i, a in enumerate(usable):
        for b in usable[i + 1:]:
            v = d.loc[a, b]
            if pd.isna(v):
                continue
            if label[a] == label[b]:
                (within if study[a] == study[b] else across).append(v)
            else:
                diff.append(v)
    within, across, diff = map(np.asarray, (within, across, diff))

    def stat(name: str, arr: np.ndarray) -> str:
        if arr.size == 0:
            return f"  {name:34s} n=0"
        return (f"  {name:34s} n={arr.size:3d}  mean={arr.mean():.4f}  "
                f"median={np.median(arr):.4f}")

    print("\n[3] distance decomposition")
    print(stat("same cultivar + same study", within))
    print(stat("same cultivar + DIFFERENT study", across))
    print(stat("different cultivar (any)", diff))

    if across.size and diff.size:
        gap = float(diff.mean() - across.mean())
        p = float(mannwhitneyu(across, diff, alternative="less").pvalue)
        print(f"\n  cross-study same-cultivar vs different: {gap:+.4f}  "
              f"(Mann-Whitney p={p:.4g})")
        verdict = ("NO usable cross-study genotype signal -- distances are "
                   "dominated by study batch"
                   if (gap <= 0 or p >= 0.05) else
                   "cross-study same-cultivar pairs ARE closer")
        print(f"  => {verdict}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
