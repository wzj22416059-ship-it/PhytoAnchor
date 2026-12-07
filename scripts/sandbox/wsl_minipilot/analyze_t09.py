#!/usr/bin/env python
"""T09 analysis -- cross-study RNA-SNP identity from the per-sample gVCFs.

Consumes ``/scratch/out/<GSM>/`` produced by the cloud worker and answers the
four questions in ``tasks/outbox/T09_real_snp_cross_study_16.md``:

1. **cross-study 1-NN accuracy** per cultivar (4 cultivars x 2 studies);
2. **cross-organ** pairs (same cultivar, leaf vs fruit / root vs leaf);
3. **cross-platform** pairs (same cultivar, NovaSeq vs BGISEQ-500);
4. **expression vs RNA-SNP head-to-head** on the same samples: LOSO on Salmon
   TPM (norm_bench) against 1-NN on the coding SNP fingerprints.

Design notes
------------
* A gVCF reference block only knows its REF, not the cohort ALT, so the engine
  needs a **site panel**: the union of every sample's variant-only VCF. We build
  it here, then subset each gVCF to the panel with ``bcftools view -R`` (C-speed)
  before handing it to Python -- a full gVCF has ~9M records per sample.
* Distances are IBS (0 = identical). Everything is reported with n and the
  number of comparable sites, because with 16 samples per-pair n is 1.

CLI
---
    python scripts/sandbox/wsl_minipilot/analyze_t09.py
    python scripts/sandbox/wsl_minipilot/analyze_t09.py --root /scratch/out --out tasks/inbox/T09_real_snp_16
"""

from __future__ import annotations

import argparse
import glob
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.norm_bench import GROUP_A, GROUP_B, evaluate_method  # noqa: E402
from scripts.sandbox.rna_snp.vcf_fingerprint import (  # noqa: E402
    build_matrices,
    cross_study_1nn,
    detect_mislabels_iterative,
    ibs_distance,
    load_site_panel,
    vaf_correlation,
)

SCRIPT_DIR = Path(__file__).resolve().parent


def sh(cmd: list[str], check: bool = True) -> str:
    p = subprocess.run(cmd, capture_output=True, text=True)
    if check and p.returncode != 0:
        raise RuntimeError(f"{cmd[0]} failed: {p.stderr[:300]}")
    return p.stdout


def prepare_panel(out_root: Path, work: Path) -> Path:
    """Union of variant sites, then one gVCF subset per sample.

    Needs ``bcftools`` -- a Linux binary under WSL. On Windows this step must be
    done first by ``prepare_t09_panel.sh``; pass ``--panel-dir`` to reuse it.
    """
    work.mkdir(parents=True, exist_ok=True)
    sites = work / "sites.tsv"
    with open(sites, "w", encoding="utf-8") as fh:
        for v in sorted(out_root.glob("GSM*/*_coding_snps.vcf.gz")):
            if v.name.endswith(".g.vcf.gz"):
                continue
            fh.write(sh(["bcftools", "query", "-f", "%CHROM\t%POS\n", str(v)]))
    uniq = work / "sites.uniq.tsv"
    with open(uniq, "w", encoding="utf-8") as fh:
        fh.write(sh(["bash", "-c", f"sort -u {sites}"]))
    n = sum(1 for _ in open(uniq, encoding="utf-8"))
    print(f"  panel sites: {n}")

    subset_dir = work / "panel_vcf"
    subset_dir.mkdir(exist_ok=True)
    for g in sorted(out_root.glob("GSM*/*_coding_snps.g.vcf.gz")):
        gsm = g.parent.name
        out = subset_dir / f"{gsm}_coding_snps.vcf.gz"
        if not out.exists():
            sh(["bcftools", "view", "-R", str(uniq), "-Oz", "-o", str(out), str(g)])
            sh(["bcftools", "index", "-t", "-f", str(out)])
    return subset_dir


def load_meta(out_root: Path) -> pd.DataFrame:
    """Prefer the frozen T09 manifest; fill study/tissue/cultivar from it."""
    man = REPO_ROOT / "data" / "manifests" / "tomato_snp_proof_16.csv"
    m = pd.read_csv(man)
    m["sample_id"] = m["gsm"].astype(str)
    m["study"] = m["gse"].astype(str)
    m["label"] = m["canonical_cultivar"].astype(str)
    present = {p.name for p in out_root.glob("GSM*") if p.is_dir()}
    m = m[m["sample_id"].isin(present)]
    return m[["sample_id", "study", "label", "tissue_v2", "instrument_model",
              "library_layout", "srr_list"]]


def pair_distance(dist: pd.DataFrame, a: str, b: str) -> dict:
    if a not in dist.index or b not in dist.index:
        return {"available": False}
    v = float(dist.loc[a, b])
    return {"available": True, "ibs": round(v, 5), "n_sites": None}


def expression_matrix(out_root: Path, meta: pd.DataFrame) -> tuple[np.ndarray, list[str]]:
    """Salmon TPM per sample, intersected on transcript id."""
    series = {}
    for gsm in meta["sample_id"]:
        q = out_root / gsm / "salmon_quant" / "quant.sf"
        if not q.exists():
            continue
        d = pd.read_csv(q, sep="\t")
        series[gsm] = d.set_index("Name")["TPM"]
    if not series:
        return np.zeros((0, 0)), []
    tx = None
    for s in series.values():
        tx = set(s.index) if tx is None else (tx & set(s.index))
    tx = sorted(tx or [])
    X = np.vstack([series[g].loc[tx].to_numpy() for g in meta["sample_id"] if g in series])
    return X, tx


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default="/scratch/out")
    ap.add_argument("--out", default=str(REPO_ROOT / "tasks" / "inbox" / "T09_real_snp_16"))
    ap.add_argument("--work", default="/scratch/t09_panel")
    ap.add_argument("--folds", type=int, default=3)
    ap.add_argument("--panel-dir", default=None,
                    help="pre-built directory of panel-subset VCFs (from "
                         "prepare_t09_panel.sh); skips the bcftools step")
    args = ap.parse_args()

    out_root = Path(args.root)
    work = Path(args.work)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    meta = load_meta(out_root)
    if meta.empty:
        raise SystemExit(f"no GSM output under {out_root}")
    print(f"samples with output: {len(meta)}")
    print(meta.groupby(["label", "study"]).size().to_string())

    print("\n[1] panel")
    if args.panel_dir:
        subset_dir = Path(args.panel_dir)
        print(f"    reusing {subset_dir}")
    else:
        subset_dir = prepare_panel(out_root, work)

    print("[2] fingerprint matrices")
    panel = load_site_panel([p for p in out_root.glob("GSM*/*_coding_snps.vcf.gz")
                             if not p.name.endswith(".g.vcf.gz")])
    files = sorted(subset_dir.glob("*_coding_snps.vcf.gz"))
    fm = build_matrices(files, panel=panel, min_site_coverage=0.6)
    print(f"    sites kept: {fm.excluded_sites['sites_kept']} | "
          f"hom_ref_frac: {fm.excluded_sites['hom_ref_fraction']}")

    dist = ibs_distance(fm.genotype)
    corr = vaf_correlation(fm.vaf)

    # keep only samples that are both in the frozen manifest and in the output
    common = [s for s in dist.index if s in set(meta["sample_id"])]
    if len(common) < 2:
        raise SystemExit(
            f"only {len(common)} sample(s) overlap between the manifest and {out_root}"
        )
    meta = meta[meta["sample_id"].isin(common)].reset_index(drop=True)
    dist = dist.loc[common, common]
    corr = corr.loc[common, common]
    print(f"    usable samples: {len(common)}")

    dist.to_csv(out / "real_16_ibs_distance.csv")
    corr.to_csv(out / "real_16_vaf_correlation.csv")

    print("[3] cross-study 1-NN")
    one_nn = cross_study_1nn(dist, meta.rename(columns={"label": "canonical_cultivar"}))
    flags = detect_mislabels_iterative(dist, meta.rename(columns={"label": "canonical_cultivar"}))
    print(f"    accuracy: {one_nn['accuracy']} ({one_nn['n_correct']}/{one_nn['n_evaluated']})")
    print(f"    flagged : {[f['sample_id'] for f in flags]}")

    print("[4] cross-organ / cross-platform pairs")
    org, plat = [], []
    for cultivar, grp in meta.groupby("label"):
        tissues = grp["tissue_v2"].unique()
        if len(tissues) >= 2:
            a = grp[grp.tissue_v2 == tissues[0]].sample_id.iloc[0]
            b = grp[grp.tissue_v2 == tissues[1]].sample_id.iloc[0]
            rec = pair_distance(dist, a, b)
            rec.update({"cultivar": cultivar, "pair": f"{tissues[0]}_vs_{tissues[1]}",
                        "a": a, "b": b})
            org.append(rec)
        instruments = grp["instrument_model"].unique()
        if len(instruments) >= 2:
            a = grp[grp.instrument_model == instruments[0]].sample_id.iloc[0]
            b = grp[grp.instrument_model == instruments[1]].sample_id.iloc[0]
            rec = pair_distance(dist, a, b)
            rec.update({"cultivar": cultivar, "pair": f"{instruments[0]}_vs_{instruments[1]}",
                        "a": a, "b": b})
            plat.append(rec)

    print("[5] expression LOSO on the same samples")
    X, tx = expression_matrix(out_root, meta)
    expr_rows = []
    can_eval = (X.size and len(meta) >= max(args.folds * 2, 4)
                and meta["label"].nunique() >= 2
                and meta["study"].nunique() >= 2)
    if not can_eval:
        print(f"    skipped: n={len(meta)} samples, "
              f"{meta['study'].nunique()} studies, {meta['label'].nunique()} classes "
              f"(need >= {args.folds * 2} samples and >= 2 of each)")
    if can_eval:
        class C:
            pass
        coh = C()
        coh.X = X
        coh.meta = meta[["sample_id", "study", "label"]].rename(
            columns={"sample_id": "sample"}).reset_index(drop=True)
        coh.n_genes = X.shape[1]
        coh.studies = list(meta["study"].unique())
        for group, methods in (("A_single_sample", GROUP_A), ("B_cross_study", GROUP_B)):
            for name, factory in methods.items():
                res = evaluate_method(factory, coh, group=group, n_splits=args.folds,
                                      seed=2026)
                d = res.summary()
                d["cohort"] = "expr"
                expr_rows.append(d)
                print(f"    {name:16s} inflated={d.get('f1_inflated_mean')} "
                      f"loso={d.get('f1_loso_mean')} (folds={d.get('n_folds_loso')})")
        pd.DataFrame(expr_rows).to_csv(out / "real_16_expression_loso.csv", index=False)

    summary = {
        "task": "T09_real_snp_cross_study_16",
        "n_samples_with_output": int(len(meta)),
        "n_studies": int(meta["study"].nunique()),
        "n_cultivars": int(meta["label"].nunique()),
        "panel_sites": int(fm.excluded_sites["sites_kept"]),
        "hom_ref_fraction": fm.excluded_sites["hom_ref_fraction"],
        "cross_study_1nn": {k: v for k, v in one_nn.items() if k != "per_sample"},
        "mislabels_flagged": [f["sample_id"] for f in flags],
        "mislabel_details": flags,
        "cross_organ_pairs": org,
        "cross_platform_pairs": plat,
        "expression_transcripts": len(tx),
        "expression_loso_rows": expr_rows,
        "note": ("IBS distance 0 = identical. With 16 samples every pair has n=1; "
                 "report distances, not p-values."),
    }
    (out / "real_16_snp_vs_expr_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nwrote {out}/real_16_snp_vs_expr_summary.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
