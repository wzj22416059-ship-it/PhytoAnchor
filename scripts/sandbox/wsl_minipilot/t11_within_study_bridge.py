#!/usr/bin/env python
"""T11.3 -- within-study multi-cultivar bridge: the batch-free control T09 lacked.

Every earlier comparison in T09/T09b mixed two ingredients: genotype difference
*and* study batch. Here all six samples come from ONE study (GSE135232, leaf,
same protocol, same platform), with two control replicates for each of three
genotypes:

    NC 714        (cultivated, carries I-3 region)
    NC CELBR1     (near-isogenic to NC 714, differs mainly at I-3)
    PI 270443     (wild relative)

Because the batch term is constant, any distance difference here is genotype.
That lets us finally answer the question T09 could not: **does RNA-SNP separate
cultivars when the study effect is removed?** And the NC 714 / NC CELBR1 pair is
a deliberately hard case (near-isogenic lines).

Reported per comparison: R2 IBS (homozygous-only panel), AUROC of
same-cultivar vs different-cultivar pairs, leave-one-out 1-NN accuracy, and the
same three quantities on Salmon TPM so expression is judged on identical samples.

CLI
---
    python scripts/sandbox/wsl_minipilot/t11_within_study_bridge.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, rankdata

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.rna_snp.vcf_fingerprint import (  # noqa: E402
    build_matrices,
    ibs_distance,
    load_site_panel,
)

INBOX = REPO_ROOT / "tasks" / "inbox" / "T11_snp_deepdive"
WSL = Path(r"\\wsl.localhost\Ubuntu\scratch")
MANIFEST = REPO_ROOT / "data" / "manifests" / "t11_bridge_6.csv"


def auroc(same: np.ndarray, diff: np.ndarray) -> float | None:
    """P(a random same-cultivar pair is closer than a random different pair).

    Implemented via Mann-Whitney U on *negated* distances so that 'closer'
    counts as the positive class.
    """
    if same.size == 0 or diff.size == 0:
        return None
    return float(mannwhitneyu(-same, -diff, alternative="greater").statistic
                 / (same.size * diff.size))


def pair_breakdown(dist: pd.DataFrame, label: dict) -> tuple[np.ndarray, np.ndarray]:
    same, diff = [], []
    idx = list(dist.index)
    for i, a in enumerate(idx):
        for b in idx[i + 1:]:
            v = dist.loc[a, b]
            if pd.isna(v):
                continue
            (same if label[a] == label[b] else diff).append(v)
    return np.asarray(same), np.asarray(diff)


def loo_1nn(dist: pd.DataFrame, label: dict) -> tuple[int, int]:
    d = dist.fillna(np.inf).to_numpy(copy=True)
    np.fill_diagonal(d, np.inf)
    idx = list(dist.index)
    ok = 0
    for i, a in enumerate(idx):
        j = int(np.argmin(d[i]))
        ok += label[a] == label[idx[j]]
    return ok, len(idx)


def expression_matrix(out_root: Path, samples: list[str]) -> tuple[np.ndarray, list[str]]:
    series = {}
    for gsm in samples:
        q = out_root / gsm / "salmon_quant" / "quant.sf"
        if q.exists():
            series[gsm] = pd.read_csv(q, sep="\t").set_index("Name")["TPM"]
    if not series:
        return np.zeros((0, 0)), []
    tx = None
    for s in series.values():
        tx = set(s.index) if tx is None else (tx & set(s.index))
    tx = sorted(tx or [])
    X = np.vstack([series[g].loc[tx].to_numpy() for g in samples if g in series])
    return X, tx


def tpm_distance(X: np.ndarray) -> np.ndarray:
    """1 - Pearson on log1p TPM (so it behaves like a distance)."""
    L = np.log1p(X)
    n = L.shape[0]
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            r = np.corrcoef(L[i], L[j])[0, 1]
            D[i, j] = D[j, i] = 1.0 - (r if np.isfinite(r) else 0.0)
    return D


def main() -> int:
    out_root = WSL / "out"
    panel_dir = WSL / "t11_bridge_panel" / "panel_vcf"
    if not panel_dir.exists():
        raise SystemExit(
            f"missing {panel_dir} -- run prepare_t09_panel.sh on the bridge outputs first")
    INBOX.mkdir(parents=True, exist_ok=True)

    man = pd.read_csv(MANIFEST)
    label = dict(zip(man["gsm"], man["canonical_cultivar"]))

    bridge_variants = [out_root / g / f"{g}_coding_snps.vcf.gz" for g in man["gsm"]]
    bridge_variants = [p for p in bridge_variants if p.exists()]
    if len(bridge_variants) < 4:
        raise SystemExit(f"only {len(bridge_variants)} bridge variant VCFs found")
    panel = load_site_panel(bridge_variants)
    wanted = set(man["gsm"])
    files = [f for f in sorted(panel_dir.glob("*_coding_snps.vcf.gz"))
             if f.name.split("_coding_snps")[0] in wanted]
    if len(files) < 4:
        raise SystemExit(f"only {len(files)} bridge samples found in {panel_dir}")
    fm = build_matrices(files, panel=panel, max_het_frac=0.20, homozygous_only=True)
    gt = fm.genotype
    gt = gt.loc[[s for s in gt.index if s in label]]
    print(f"R2 panel: {gt.shape[1]} sites x {gt.shape[0]} samples "
          f"(single study, batch-free)")
    print("cultivars:", gt.index.map(lambda s: label[s]).value_counts().to_dict())

    dist = ibs_distance(gt)
    same, diff = pair_breakdown(dist, label)
    ok, tot = loo_1nn(dist, label)
    snp = {
        "same_cultivar_mean": round(float(same.mean()), 6) if same.size else None,
        "different_cultivar_mean": round(float(diff.mean()), 6) if diff.size else None,
        "separation": round(float(diff.mean() - same.mean()), 6) if same.size and diff.size else None,
        "auroc": None if auroc(same, diff) is None else round(auroc(same, diff), 4),
        "mannwhitney_p": (None if not (same.size and diff.size) else
                          round(float(mannwhitneyu(same, diff, alternative="less").pvalue), 6)),
        "loo_1nn": f"{ok}/{tot}",
        "n_same_pairs": int(same.size), "n_diff_pairs": int(diff.size),
        "pair_matrix": {f"{a}|{b}": round(float(dist.loc[a, b]), 5)
                        for a in dist.index for b in dist.index
                        if a < b and not pd.isna(dist.loc[a, b])},
    }

    X, tx = expression_matrix(out_root, list(gt.index))
    expr = {}
    if X.size and X.shape[0] >= 3:
        D = tpm_distance(X)
        ed = pd.DataFrame(D, index=gt.index, columns=gt.index)
        esame, ediff = pair_breakdown(ed, label)
        eok, etot = loo_1nn(ed, label)
        expr = {
            "n_transcripts": len(tx),
            "same_cultivar_mean": round(float(esame.mean()), 6),
            "different_cultivar_mean": round(float(ediff.mean()), 6),
            "separation": round(float(ediff.mean() - esame.mean()), 6),
            "auroc": None if auroc(esame, ediff) is None else round(auroc(esame, ediff), 4),
            "loo_1nn": f"{eok}/{etot}",
        }
        print("expression:", expr)

    out = {
        "study": "GSE135232",
        "note": ("All six samples are controls from ONE study, so the batch term "
                 "is constant. Any separation here is genotype."),
        "n_samples": int(gt.shape[0]),
        "snp": snp,
        "expression": expr,
    }
    (INBOX / "within_study_bridge_summary.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    dist.to_csv(INBOX / "t11_bridge_ibs_distance.csv")

    print("\n=== SNP ===")
    for k in ("same_cultivar_mean", "different_cultivar_mean", "separation",
              "auroc", "mannwhitney_p", "loo_1nn"):
        print(f"  {k:24s} {snp[k]}")
    print(f"\nwrote {INBOX / 'within_study_bridge_summary.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
