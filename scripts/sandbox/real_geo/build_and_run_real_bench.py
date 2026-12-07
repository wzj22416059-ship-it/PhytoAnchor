#!/usr/bin/env python
"""T07a step 2 (v2) -- cross-study real matrices + LOSO benchmark, checkpointed.

Per (task, classifier) results are pushed to Git as soon as finished, so a
sandbox restart resumes instead of recomputing. Raw big matrices stay in /tmp.
"""
from __future__ import annotations
import argparse, json, sys, time
from pathlib import Path
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from scripts.sandbox.norm_bench.run_real_matrix import load_real_cohort, benchmark_cohort
from gh_checkpoint import push_files

MANIFESTS = {"task2": "data/manifests/tomato_task2_tissue_v1.csv",
             "task4": "data/manifests/tomato_task4_cultivar_leaf_v1.csv"}
CLFS = ("logreg", "linsvc", "centroid")

def harmonise(df, unit):
    cs = df.sum(axis=0).replace(0, np.nan)
    if unit == "counts": return df.div(cs, axis=1) * 1e6, "CPM(from counts)"
    if unit in ("FPKM", "FPKM_like"): return df.div(cs, axis=1) * 1e6, "TPM(rescaled FPKM)"
    return df, "TPM(as provided)"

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
            continue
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
              f"{cohort.meta['study'].nunique()} studies, dropped={cohort.dropped}", flush=True)
        tmeta = {"status": "ok", "n_studies": int(cohort.meta["study"].nunique()),
                 "n_samples": int(len(cohort.meta)), "n_genes": int(cohort.n_genes),
                 "n_labels": int(cohort.meta["label"].nunique()),
                 "labels": sorted(cohort.meta["label"].unique().tolist()),
                 "studies": sorted(cohort.meta["study"].unique().tolist()),
                 "units": harm, "dropped": {k: int(v) for k, v in cohort.dropped.items()},
                 "gene_intersection": len(common), "seed": args.seed, "folds": args.folds}
        for clf in CLFS:
            part = args.out / f"real_{task}_loso_{clf}.csv"
            if part.exists():
                print(f"skip {task}/{clf} (checkpoint exists)", flush=True); continue
            t0 = time.time()
            print(f"-- {task} / {clf} --", flush=True)
            df = benchmark_cohort(cohort, classifier=clf, n_splits=args.folds, seed=args.seed)
            df.to_csv(part, index=False)
            print(f"done {task}/{clf} in {time.time()-t0:.0f}s", flush=True)
            if not args.no_push:
                try:
                    push_files({str(part): part.read_bytes()},
                               f"result(T07a): {task}/{clf} real-GEO LOSO benchmark")
                except Exception as e:
                    print("PUSH FAIL", e, flush=True)
        parts = [pd.read_csv(args.out / f"real_{task}_loso_{c}.csv") for c in CLFS
                 if (args.out / f"real_{task}_loso_{c}.csv").exists()]
        if len(parts) == len(CLFS):
            res = pd.concat(parts, ignore_index=True)
            res.to_csv(args.out / f"real_{task}_loso.csv", index=False)
            tmeta["status"] = "complete"
        meta[task] = tmeta
        mp.write_text(json.dumps(meta, indent=2, ensure_ascii=False))
    pd.DataFrame(comp_rows).to_csv(args.out / "real_cohort_composition.csv", index=False)
    if not args.no_push:
        payload = {str(args.out / "real_cohort_composition.csv"): (args.out / "real_cohort_composition.csv").read_bytes(),
                   str(mp): mp.read_bytes()}
        for task in ("task2", "task4"):
            f = args.out / f"real_{task}_loso.csv"
            if f.exists(): payload[str(f)] = f.read_bytes()
        push_files(payload, "result(T07a): real-GEO cross-study LOSO summaries + cohort composition")
    print("BUILD+BENCH DONE", flush=True)

if __name__ == "__main__":
    main()
