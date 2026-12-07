#!/usr/bin/env python
"""T07a step 2 (v3) -- cross-study real matrices + LOSO benchmark.

v3: checkpoint at (task, classifier, METHOD) granularity so a ~5-min sandbox
recycle never loses more than one method's compute. Raw matrices stay in /tmp.
"""
from __future__ import annotations
import argparse, json, sys, time
from pathlib import Path
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from scripts.sandbox.norm_bench import GROUP_A, GROUP_B
from scripts.sandbox.norm_bench.evaluate import evaluate_method
from scripts.sandbox.norm_bench.run_real_matrix import load_real_cohort
from gh_checkpoint import push_files

MANIFESTS = {"task2": "data/manifests/tomato_task2_tissue_v1.csv",
             "task4": "data/manifests/tomato_task4_cultivar_leaf_v1.csv"}
CLFS = ("logreg", "linsvc", "centroid")
ORDER = ["method", "group", "status", "classifier", "n_samples", "n_studies",
         "n_genes", "n_labels", "single_sample_invariant", "f1_inflated_mean",
         "f1_inflated_sd", "f1_loso_mean", "f1_loso_sd", "f1_drop", "note"]

def harmonise(df, unit):
    cs = df.sum(axis=0).replace(0, np.nan)
    if unit == "counts": return df.div(cs, axis=1) * 1e6, "CPM(from counts)"
    if unit in ("FPKM", "FPKM_like"): return df.div(cs, axis=1) * 1e6, "TPM(rescaled FPKM)"
    return df, "TPM(as provided)"

def run_clf_methods(cohort, clf, part, folds, seed, no_push, task):
    done_rows = pd.read_csv(part).to_dict("records") if part.exists() else []
    done = {r["method"] for r in done_rows}
    for group, methods in (("A_single_sample", GROUP_A), ("B_cross_study", GROUP_B)):
        for name, factory in methods.items():
            if name in done:
                continue
            t0 = time.time()
            res = evaluate_method(factory, cohort, group=group, n_splits=folds,
                                  seed=seed, classifier=clf)
            d = res.summary()
            d.update({"classifier": clf, "n_samples": len(cohort.meta),
                      "n_studies": int(cohort.meta["study"].nunique()),
                      "n_genes": cohort.n_genes,
                      "n_labels": int(cohort.meta["label"].nunique())})
            done_rows.append(d)
            pd.DataFrame(done_rows)[[c for c in ORDER if c in pd.DataFrame(done_rows).columns]].to_csv(part, index=False)
            print(f"  {clf}/{name} infl={d.get('f1_inflated_mean')} loso={d.get('f1_loso_mean')} "
                  f"{d.get('status')} ({time.time()-t0:.0f}s)", flush=True)
            if not no_push:
                try:
                    push_files({str(part): part.read_bytes()},
                               f"result(T07a): {task}/{clf}/{name} real-GEO LOSO")
                except Exception as e:
                    print("PUSH FAIL", e, flush=True)
    return pd.DataFrame(done_rows)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path("tasks/inbox/T07a_real_geo_expr"))
    ap.add_argument("--raw-dir", type=Path, default=Path("/tmp/geo_raw"))
    ap.add_argument("--min-per-study", type=int, default=3)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--no-push", action="store_true")
    args = ap.parse_args()
    audit = pd.read_csv(args.out / "geo_suppl_audit.csv")
    ok = audit[audit["status"] == "ok"].copy()
    print(f"{len(ok)} usable studies", flush=True)
    comp_rows, meta = [], {}
    mp = args.out / "build_meta.json"
    if mp.exists(): meta = json.loads(mp.read_text())
    for task in ("task2", "task4"):
        sel = ok[ok[f"matched_{task}"] >= args.min_per_study]
        print(f"=== {task}: {len(sel)} studies ===", flush=True)
        if len(sel) < 4:
            meta[task] = {"status": "insufficient_studies", "n_studies": int(len(sel))}
            mp.write_text(json.dumps(meta, indent=2, ensure_ascii=False)); continue
        mats, units = {}, {}
        for _, r in sel.iterrows():
            df = pd.read_csv(r["matched_path"], sep="\t", index_col=0)
            df.index = df.index.astype(str)
            mats[r["gse"]], units[r["gse"]] = df, r["unit"]
        common = sorted(set.intersection(*[set(m.index) for m in mats.values()]))
        print(f"gene intersection {len(common)}", flush=True)
        blocks, harm = [], {}
        for gse, df in mats.items():
            h, how = harmonise(df.loc[common], units[gse])
            blocks.append(h); harm[gse] = how
            comp_rows.append({"task": task, "gse": gse, "raw_unit": units[gse],
                              "harmonised_as": how, "n_samples": int(h.shape[1]),
                              "n_genes_intersection": len(common)})
        big = pd.concat(blocks, axis=1)
        big = big.loc[:, ~big.columns.duplicated()]
        args.raw_dir.mkdir(parents=True, exist_ok=True)
        mat_path = args.raw_dir / f"real_{task}_matrix.tsv.gz"
        big.to_csv(mat_path, sep="\t", compression="gzip")
        cohort = load_real_cohort(mat_path, REPO_ROOT / MANIFESTS[task], task=task,
                                  min_per_study=args.min_per_study)
        print(f"cohort {len(cohort.meta)} x {cohort.n_genes}, "
              f"{cohort.meta['study'].nunique()} studies, labels={sorted(cohort.meta['label'].unique())}", flush=True)
        tmeta = {"status": "ok", "n_studies": int(cohort.meta["study"].nunique()),
                 "n_samples": int(len(cohort.meta)), "n_genes": int(cohort.n_genes),
                 "n_labels": int(cohort.meta["label"].nunique()),
                 "labels": sorted(cohort.meta["label"].unique().tolist()),
                 "studies": sorted(cohort.meta["study"].unique().tolist()),
                 "units": harm, "gene_intersection": len(common),
                 "seed": args.seed, "folds": args.folds}
        for clf in CLFS:
            part = args.out / f"real_{task}_loso_{clf}.csv"
            print(f"-- {task} / {clf} --", flush=True)
            run_clf_methods(cohort, clf, part, args.folds, args.seed, args.no_push, task)
        parts = [pd.read_csv(args.out / f"real_{task}_loso_{c}.csv") for c in CLFS]
        res = pd.concat(parts, ignore_index=True)
        res.to_csv(args.out / f"real_{task}_loso.csv", index=False)
        tmeta["status"] = "complete"
        meta[task] = tmeta
        mp.write_text(json.dumps(meta, indent=2, ensure_ascii=False))
        if not args.no_push:
            push_files({str(args.out / f"real_{task}_loso.csv"): (args.out / f"real_{task}_loso.csv").read_bytes(),
                        str(mp): mp.read_bytes()},
                       f"result(T07a): {task} real-GEO LOSO complete (3 classifiers)")
    pd.DataFrame(comp_rows).to_csv(args.out / "real_cohort_composition.csv", index=False)
    if not args.no_push:
        push_files({str(args.out / "real_cohort_composition.csv"): (args.out / "real_cohort_composition.csv").read_bytes(),
                    str(mp): mp.read_bytes()},
                   "result(T07a): cohort composition + build meta")
    print("BUILD+BENCH DONE", flush=True)

if __name__ == "__main__":
    main()
