#!/usr/bin/env python
"""T12.1 -- real public H2 isogenic proxy: 'same DNA, different expression state'.

Two isogenic pairs from public tomato data, six samples each (3 WT + 3 mutant):

    GSE49289  Ailsa Craig fruit   WT  vs  FUL1/FUL2-suppressed transgenic (TF18)
    GSE65242  Rutgers meristem    WT  vs  MSH1 dwarf mutant

The H2 hypothesis has two channels and they must be tested separately:

  * **sequence channel** -- if RNA-SNP really locks onto shared genetic
    background, WT and mutant from the same study should be indistinguishable
    (IBS ~0.000-0.002), because a single-gene perturbation does not change the
    genotype. If instead WT/mutant are as far apart as different cultivars, the
    SNP panel is tracking something other than genotype.
  * **expression channel** -- with cultivar fixed, can expression separate the
    physiological state? Report leave-one-out accuracy plus a permutation test,
    the top differential genes, and real GO pathway activity from the ITAG4.0
    GMT.

The script is deliberately independent of the cohort-level panel machinery: each
study is analysed on its own, which is exactly the point (one study = one batch).

CLI
---
    python scripts/sandbox/h2_eval/run_h2_isogenic_proof.py
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, ttest_ind

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.rna_snp.vcf_fingerprint import (  # noqa: E402
    build_matrices,
    ibs_distance,
    load_site_panel,
)

INBOX = REPO_ROOT / "tasks" / "inbox" / "T12_h2_and_kmer"
WSL = Path(r"\\wsl.localhost\Ubuntu\scratch")
MANIFEST = REPO_ROOT / "data" / "manifests" / "t12_h2_12.csv"
GMT = REPO_ROOT / "data" / "reference" / "tomato_itag4_go.gmt"


def sequence_channel(vcf_dir: Path, out_root: Path, samples: list[str]) -> dict:
    """R2 IBS between WT and mutant within one study (batch constant)."""
    files = [vcf_dir / f"{g}_coding_snps.vcf.gz" for g in samples]
    variants = [out_root / g / f"{g}_coding_snps.vcf.gz" for g in samples]
    files = [f for f in files if f.exists()]
    variants = [v for v in variants if v.exists()]
    if len(files) < 4:
        return {"available": False, "reason": f"{len(files)} panel VCFs"}
    panel = load_site_panel(variants)
    fm = build_matrices(files, panel=panel, max_het_frac=0.20, homozygous_only=True)
    gt = fm.genotype
    dist = ibs_distance(gt)
    return {"available": True, "n_sites": int(gt.shape[1]),
            "dist": dist, "genotype": gt}


def expression_channel(out_root: Path, samples: list[str],
                       roles: dict[str, str]) -> tuple[pd.DataFrame, dict]:
    series = {}
    for gsm in samples:
        q = out_root / gsm / "salmon_quant" / "quant.sf"
        if q.exists():
            series[gsm] = pd.read_csv(q, sep="\t").set_index("Name")["TPM"]
    if len(series) < 4:
        return pd.DataFrame(), {"available": False}
    tx = None
    for s in series.values():
        tx = set(s.index) if tx is None else (tx & set(s.index))
    tx = sorted(tx or [])
    mat = pd.DataFrame({g: series[g].loc[tx] for g in samples if g in series})
    return mat, {"available": True, "n_transcripts": len(tx)}


def rank_normalise(mat: pd.DataFrame) -> pd.DataFrame:
    """Single-sample tie-safe percentile rank, i.e. the TSPRank transform."""
    from scipy.stats import rankdata
    out = {}
    for gsm in mat.columns:
        v = mat[gsm].to_numpy()
        r = rankdata(v, method="average") / (len(v) - 1)
        out[gsm] = r
    return pd.DataFrame(out, index=mat.index)


def loo_centroid(mat: pd.DataFrame, labels: list[str]) -> tuple[int, int]:
    """Leave-one-out nearest-centroid in feature space."""
    X = mat.to_numpy(dtype=float).T          # samples x features
    lab = np.asarray(labels)
    ok = 0
    for i in range(len(lab)):
        train = np.arange(len(lab)) != i
        cent = {c: X[train & (lab == c)].mean(axis=0) for c in np.unique(lab)}
        d = {c: float(np.linalg.norm(X[i] - v)) for c, v in cent.items()}
        ok += lab[i] == min(d, key=d.get)
    return ok, len(lab)


def permutation_p(mat: pd.DataFrame, labels: list[str], n_perm: int = 2000,
                  seed: int = 2026) -> float:
    """How often does a random label assignment reach the observed accuracy?"""
    rng = np.random.default_rng(seed)
    obs, _ = loo_centroid(mat, labels)
    lab = list(labels)
    hits = 0
    for _ in range(n_perm):
        rng.shuffle(lab)
        if loo_centroid(mat, lab)[0] >= obs:
            hits += 1
    return (hits + 1) / (n_perm + 1)


def top_genes(mat: pd.DataFrame, labels: list[str], n: int = 20) -> pd.DataFrame:
    log = np.log2(mat + 1.0)
    lab = np.asarray(labels)
    a = log.loc[:, lab == "WT"].to_numpy()
    b = log.loc[:, lab != "WT"].to_numpy()
    rows = []
    for i, gene in enumerate(log.index):
        try:
            _, p = ttest_ind(a[i], b[i], equal_var=False)
        except Exception:  # noqa: BLE001
            p = 1.0
        if not np.isfinite(p):
            p = 1.0
        rows.append({"gene": gene,
                     "log2fc": round(float(b[i].mean() - a[i].mean()), 4),
                     "p": float(p)})
    df = pd.DataFrame(rows).sort_values("p")
    df["padj_bonf"] = np.minimum(1.0, df["p"] * len(df))
    return df.head(n)


def go_pathways(mat: pd.DataFrame, labels: list[str], n: int = 15) -> list[dict]:
    """Score each GMT pathway by its members' mean |log2FC|, then rank."""
    if not GMT.exists():
        return []
    log = np.log2(mat + 1.0)
    lab = np.asarray(labels)
    fc = (log.loc[:, lab != "WT"].mean(axis=1) - log.loc[:, lab == "WT"].mean(axis=1))
    rows = []
    with open(GMT, encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            genes = [g for g in p[2:] if g in fc.index]
            if len(genes) < 5:
                continue
            rows.append({"pathway": p[0], "description": p[1][:60],
                         "n_genes": len(genes),
                         "mean_abs_log2fc": round(float(fc.loc[genes].abs().mean()), 4)})
    return sorted(rows, key=lambda r: -r["mean_abs_log2fc"])[:n]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel-dir", default=str(WSL / "t12_h2_panel" / "panel_vcf"))
    ap.add_argument("--out-root", default=str(WSL / "out"))
    args = ap.parse_args()
    INBOX.mkdir(parents=True, exist_ok=True)

    man = pd.read_csv(MANIFEST)
    out_root = Path(args.out_root)
    panel_dir = Path(args.panel_dir)

    summary: dict = {"task": "T12.1 real H2 isogenic proxy", "studies": {}}
    top_frames = []
    for gse, grp in man.groupby("gse"):
        samples = [g for g in grp["gsm"] if (out_root / g / "salmon_quant").exists()]
        if len(samples) < 4:
            print(f"{gse}: only {len(samples)} processed, skip")
            continue
        roles = dict(zip(grp["gsm"], grp["role"]))
        labels = [roles[g] for g in samples]
        print(f"\n=== {gse} ({grp['canonical_cultivar'].iloc[0]}, "
              f"{grp['tissue_v2'].iloc[0]}) n={len(samples)} ===")

        seq = sequence_channel(panel_dir, out_root, samples)
        rec: dict = {"cultivar": str(grp["canonical_cultivar"].iloc[0]),
                     "tissue": str(grp["tissue_v2"].iloc[0]),
                     "n_samples": len(samples),
                     "roles": roles}
        if seq.get("available"):
            dist = seq["dist"].loc[samples, samples]
            wt = [g for g in samples if roles.get(g) == "WT"]
            mut = [g for g in samples if roles.get(g) != "WT"]
            within_wt = [dist.loc[a, b] for i, a in enumerate(wt) for b in wt[i + 1:]]
            within_mut = [dist.loc[a, b] for i, a in enumerate(mut) for b in mut[i + 1:]]
            cross = [dist.loc[a, b] for a in wt for b in mut]
            rec["sequence"] = {
                "n_sites": seq["n_sites"],
                "wt_within_mean": round(float(np.mean(within_wt)), 5) if within_wt else None,
                "mut_within_mean": round(float(np.mean(within_mut)), 5) if within_mut else None,
                "wt_vs_mut_mean": round(float(np.mean(cross)), 5) if cross else None,
                "wt_vs_mut_max": round(float(np.max(cross)), 5) if cross else None,
                "mutant_indistinguishable_from_wt": bool(
                    cross and float(np.mean(cross)) <= float(np.mean(within_wt + within_mut)) * 3),
            }
            print("  sequence:", rec["sequence"])

        mat, _ = expression_channel(out_root, samples, roles)
        if not mat.empty:
            rk = rank_normalise(mat)
            ok, tot = loo_centroid(rk, labels)
            p_raw = permutation_p(mat, labels, n_perm=500)       # mat is features x samples
            rec["expression"] = {
                "n_transcripts": int(mat.shape[0]),
                "loo_centroid_rank": f"{ok}/{tot}",
                "loo_accuracy": round(ok / tot, 4),
                "permutation_p": round(p_raw, 4),
            }
            tg = top_genes(mat, labels, n=20)
            tg.insert(0, "study", gse)
            top_frames.append(tg)
            rec["top_genes"] = tg.head(5)[["gene", "log2fc", "padj_bonf"]].to_dict("records")
            rec["top_go_pathways"] = go_pathways(mat, labels, n=10)
            print(f"  expression: LOO {ok}/{tot}, perm p={p_raw:.4f}, "
                  f"top gene {tg.iloc[0]['gene']} log2FC={tg.iloc[0]['log2fc']}")
        summary["studies"][gse] = rec

    (INBOX / "h2_dual_channel_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    if top_frames:
        pd.concat(top_frames).to_csv(INBOX / "h2_top_differential_genes.csv", index=False)
    print(f"\nwrote {INBOX / 'h2_dual_channel_summary.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
