#!/usr/bin/env python
"""T07a supplement -- complete the 3-classifier coverage on manifest-pure cohorts.

T07a was VERIFIED with logreg only. This additive supplement runs linsvc and
centroid (and finishes logreg) on cohorts rebuilt from the committed per_study
assets. It writes ONLY into three_clf_supplement/ and never touches verified
deliverables. Fold diagnostics (n test classes / unseen classes) are recorded
so single-class-fold artifacts are explicit, per the adopted evaluation rule.
"""
from __future__ import annotations
import json, sys, time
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

OUT = Path("tasks/inbox/T07a_real_geo_expr")
SUP = OUT / "three_clf_supplement"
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

def build_cohort(task, audit, min_per_study=3):
    ok = audit[audit["status"] == "ok"]
    sel = ok[ok[f"matched_{task}"] >= min_per_study]
    mats, units = {}, {}
    for _, r in sel.iterrows():
        df = pd.read_csv(OUT / f"per_study/{r['gse']}.matched.tsv.gz", sep="\t", index_col=0)
        df.index = df.index.astype(str)
        mats[r["gse"]], units[r["gse"]] = df, r["unit"]
    common = sorted(set.intersection(*[set(m.index) for m in mats.values()]))
    blocks, harm = [], {}
    for gse, df in mats.items():
        h, how = harmonise(df.loc[common], units[gse])
        blocks.append(h); harm[gse] = how
    big = pd.concat(blocks, axis=1)
    big = big.loc[:, ~big.columns.duplicated()]
    mp = Path("/tmp/geo_raw"); mp.mkdir(exist_ok=True)
    mat_path = mp / f"sup_{task}_matrix.tsv.gz"
    big.to_csv(mat_path, sep="\t", compression="gzip")
    cohort = load_real_cohort(mat_path, REPO_ROOT / MANIFESTS[task], task=task,
                              min_per_study=min_per_study)
    return cohort, harm, len(common)

def fold_diagnostics(cohort):
    diag = {}
    all_labels = set(cohort.meta["label"])
    for study, sub in cohort.meta.groupby("study"):
        labs = sorted(sub["label"].unique())
        diag[study] = {"n_samples": int(len(sub)), "test_classes": labs,
                       "n_test_classes": len(labs),
                       "single_class_fold": len(labs) == 1}
    return diag

def main():
    SUP.mkdir(parents=True, exist_ok=True)
    audit = pd.read_csv(OUT / "geo_suppl_audit.csv")
    meta = {}
    mp = SUP / "supplement_meta.json"
    if mp.exists(): meta = json.loads(mp.read_text())
    for task in ("task2", "task4"):
        cohort, harm, n_common = build_cohort(task, audit)
        diag = fold_diagnostics(cohort)
        print(f"=== {task}: {len(cohort.meta)} x {cohort.n_genes}, "
              f"{cohort.meta['study'].nunique()} studies, "
              f"labels={sorted(cohort.meta['label'].unique())} ===", flush=True)
        print("fold diagnostics:", json.dumps(diag, ensure_ascii=False), flush=True)
        meta[task] = {"n_samples": int(len(cohort.meta)), "n_genes": int(cohort.n_genes),
                      "n_studies": int(cohort.meta["study"].nunique()),
                      "labels": sorted(cohort.meta["label"].unique().tolist()),
                      "studies": sorted(cohort.meta["study"].unique().tolist()),
                      "units": harm, "gene_intersection": n_common,
                      "fold_diagnostics": diag, "seed": 2026, "folds": 5}
        mp.write_text(json.dumps(meta, indent=2, ensure_ascii=False))
        for clf in CLFS:
            part = SUP / f"{task}_{clf}.csv"
            rows = pd.read_csv(part).to_dict("records") if part.exists() else []
            done = {r["method"] for r in rows}
            print(f"-- {task}/{clf} ({len(done)} done) --", flush=True)
            for group, methods in (("A_single_sample", GROUP_A), ("B_cross_study", GROUP_B)):
                for name, factory in methods.items():
                    if name in done: continue
                    t0 = time.time()
                    res = evaluate_method(factory, cohort, group=group, n_splits=5,
                                          seed=2026, classifier=clf)
                    d = res.summary()
                    d.update({"classifier": clf, "n_samples": len(cohort.meta),
                              "n_studies": int(cohort.meta["study"].nunique()),
                              "n_genes": cohort.n_genes,
                              "n_labels": int(cohort.meta["label"].nunique())})
                    rows.append(d)
                    df = pd.DataFrame(rows)
                    df[[c for c in ORDER if c in df.columns]].to_csv(part, index=False)
                    print(f"  {clf}/{name} infl={d.get('f1_inflated_mean')} "
                          f"loso={d.get('f1_loso_mean')} {d.get('status')} ({time.time()-t0:.0f}s)", flush=True)
                    try:
                        push_files({str(part): part.read_bytes(), str(mp): mp.read_bytes()},
                                   f"result(T07a-sup): {task}/{clf}/{name} 3-clf supplement")
                    except Exception as e:
                        print("PUSH FAIL", e, flush=True)
        parts = [pd.read_csv(SUP / f"{task}_{c}.csv") for c in CLFS]
        full = pd.concat(parts, ignore_index=True)
        full.to_csv(SUP / f"{task}_all_clf.csv", index=False)
        meta[task]["status"] = "complete"
        mp.write_text(json.dumps(meta, indent=2, ensure_ascii=False))
        push_files({str(SUP / f"{task}_all_clf.csv"): (SUP / f"{task}_all_clf.csv").read_bytes(),
                    str(mp): mp.read_bytes()},
                   f"result(T07a-sup): {task} 3-classifier supplement complete")
    print("SUPPLEMENT DONE", flush=True)

if __name__ == "__main__":
    main()
