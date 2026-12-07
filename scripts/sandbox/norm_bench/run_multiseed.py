#!/usr/bin/env python
"""T06.4 -- multi-seed x multi-classifier benchmark with paired Wilcoxon tests.

The single-seed Part B table had ``f1_loso_sd`` of 0.25-0.33 across folds, which
is far too wide to rank methods that sit 0.005-0.07 apart. This script repeats
the whole experiment over N seeds and 3 classifiers and reports:

* mean / sd **across seeds** (not across folds), per method and classifier;
* a paired Wilcoxon signed-rank test of each method's LOSO Macro-F1 against the
  ``raw_log2_tpm`` baseline, paired by seed.

Transforms are computed once per (seed, method, fold) and reused for all three
classifiers, which is the difference between ~3x and ~1x the runtime.

Output: ``tasks/inbox/T06_norm_v2_and_snp/norm_v2_multiseed_summary.csv``

Usage::

    python scripts/sandbox/norm_bench/run_multiseed.py
    python scripts/sandbox/norm_bench/run_multiseed.py --seeds 1 2 3 --n-genes 800
"""

from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score
from sklearn.model_selection import StratifiedKFold
from sklearn.neighbors import NearestCentroid
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.norm_bench import GROUP_A, GROUP_B, simulate_cohort  # noqa: E402
from scripts.sandbox.norm_bench.methods_b import MethodUnavailable  # noqa: E402

BASELINE = "raw_log2_tpm"

CLASSIFIERS = {
    "logreg": lambda: LogisticRegression(C=1.0, max_iter=2000),
    "linsvc": lambda: LinearSVC(C=0.1, max_iter=5000, dual="auto"),
    "centroid": lambda: NearestCentroid(),
}


def _pipe(name: str) -> Pipeline:
    return Pipeline([("scale", StandardScaler()), ("clf", CLASSIFIERS[name]())])


def _f1(y_true, y_pred) -> float:
    return float(f1_score(y_true, y_pred, average="macro", zero_division=0))


def _folds(cohort, n_splits: int, seed: int):
    """Yield (protocol, fold_name, train_idx, test_idx)."""
    y = cohort.meta["label"].to_numpy()
    studies = cohort.meta["study"].to_numpy()

    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for k, (tr, te) in enumerate(skf.split(cohort.X, y)):
        yield "inflated", f"fold{k}", tr, te

    for s in pd.unique(studies):
        te = np.where(studies == s)[0]
        tr = np.where(studies != s)[0]
        yield "loso", str(s), tr, te


def run(clf_names: list[str], seeds: list[int], n_genes: int, n_studies: int,
        n_splits: int, verbose: bool = True) -> pd.DataFrame:
    methods = {**GROUP_A, **GROUP_B}
    # records[(method, classifier, protocol)][seed] -> list of fold F1
    records: dict[tuple[str, str, str], dict[int, list[float]]] = {}
    status: dict[str, str] = {}
    notes: dict[str, str] = {}

    for seed in seeds:
        cohort = simulate_cohort(n_genes=n_genes, n_studies=n_studies, seed=seed)
        if verbose:
            print(f"[seed {seed}] V={cohort.achieved_v:.3f} n={len(cohort.meta)}")
        y = cohort.meta["label"].to_numpy()

        for mname, factory in methods.items():
            if status.get(mname) == "N/A":
                continue
            try:
                factory().fit(cohort.X[:20], cohort.meta.iloc[:20].reset_index(drop=True))
            except MethodUnavailable as exc:
                status[mname] = "N/A"
                notes[mname] = str(exc)
                if verbose:
                    print(f"   {mname}: N/A")
                continue

            for proto, fname, tr, te in _folds(cohort, n_splits, seed):
                m = factory()
                m.fit(cohort.X[tr], cohort.meta.iloc[tr].reset_index(drop=True))
                Xtr = m.transform(cohort.X[tr], cohort.meta.iloc[tr].reset_index(drop=True))
                Xte = m.transform(cohort.X[te], cohort.meta.iloc[te].reset_index(drop=True))
                for clf in clf_names:
                    pipe = _pipe(clf).fit(Xtr, y[tr])
                    f1 = _f1(y[te], pipe.predict(Xte))
                    records.setdefault((mname, clf, proto), {}).setdefault(seed, []).append(f1)

        if verbose:
            print(f"[seed {seed}] done")

    rows = []
    for (mname, clf, proto), by_seed in records.items():
        per_seed = {s: float(np.mean(v)) for s, v in by_seed.items()}
        rows.append({
            "method": mname,
            "group": "A_single_sample" if mname in GROUP_A else "B_cross_study",
            "classifier": clf,
            "protocol": proto,
            "n_seeds": len(per_seed),
            "f1_mean": round(float(np.mean(list(per_seed.values()))), 4),
            "f1_sd": round(float(np.std(list(per_seed.values()), ddof=1)), 4)
            if len(per_seed) > 1 else None,
            "f1_median": round(float(np.median(list(per_seed.values()))), 4),
            "_per_seed": per_seed,
        })

    long = pd.DataFrame(rows)

    # ---- pivot to one row per (method, classifier) + paired Wilcoxon vs baseline
    out = []
    for clf in clf_names:
        base = long[(long.method == BASELINE) & (long.classifier == clf)]
        base_loso = base[base.protocol == "loso"]["_per_seed"]
        base_inf = base[base.protocol == "inflated"]["_per_seed"]
        if base_loso.empty:
            continue
        base_loso = base_loso.iloc[0]
        base_inf = base_inf.iloc[0] if not base_inf.empty else {}

        for mname in methods:
            if status.get(mname) == "N/A":
                out.append({"method": mname, "group": "B_cross_study", "classifier": clf,
                            "status": "N/A", "note": notes.get(mname, "")})
                continue
            row = {"method": mname, "classifier": clf, "status": "ok", "note": ""}
            row["group"] = "A_single_sample" if mname in GROUP_A else "B_cross_study"
            for proto in ("inflated", "loso"):
                sel = long[(long.method == mname) & (long.classifier == clf)
                           & (long.protocol == proto)]
                if sel.empty:
                    continue
                per = sel["_per_seed"].iloc[0]
                row[f"f1_{proto}_mean"] = sel["f1_mean"].iloc[0]
                row[f"f1_{proto}_sd"] = sel["f1_sd"].iloc[0]
                row[f"n_seeds"] = len(per)
                if proto == "loso":
                    row["_loso"] = per
                else:
                    row["_inflated"] = per
            if "f1_inflated_mean" in row and "f1_loso_mean" in row:
                row["f1_drop_mean"] = round(row["f1_inflated_mean"] - row["f1_loso_mean"], 4)

            # paired Wilcoxon across seeds, LOSO vs baseline
            if "_loso" in row:
                common = sorted(set(row["_loso"]) & set(base_loso))
                a = np.array([row["_loso"][s] for s in common])
                b = np.array([base_loso[s] for s in common])
                if len(common) >= 6 and np.any(a != b):
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        st = wilcoxon(a, b)
                    row["wilcoxon_vs_raw_p"] = round(float(st.pvalue), 4)
                    row["wilcoxon_stat"] = round(float(st.statistic), 3)
                else:
                    row["wilcoxon_vs_raw_p"] = None
                    row["wilcoxon_stat"] = None
                row["delta_loso_vs_raw"] = round(
                    float(np.mean(a) - np.mean(b)), 4) if len(common) else None
            out.append({k: v for k, v in row.items() if not k.startswith("_")})

    df = pd.DataFrame(out)
    order = ["method", "group", "classifier", "status", "n_seeds",
             "f1_inflated_mean", "f1_inflated_sd", "f1_loso_mean", "f1_loso_sd",
             "f1_drop_mean", "delta_loso_vs_raw", "wilcoxon_stat", "wilcoxon_vs_raw_p", "note"]
    return df[[c for c in order if c in df.columns]]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seeds", type=int, nargs="+", default=list(range(1, 11)))
    ap.add_argument("--classifiers", nargs="+", default=list(CLASSIFIERS))
    ap.add_argument("--n-genes", type=int, default=2000)
    ap.add_argument("--n-studies", type=int, default=8)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--out-dir", default=str(REPO_ROOT / "tasks" / "inbox" / "T06_norm_v2_and_snp"))
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = run(args.classifiers, args.seeds, args.n_genes, args.n_studies,
             args.folds, verbose=not args.quiet)

    csv_path = out_dir / "norm_v2_multiseed_summary.csv"
    df.to_csv(csv_path, index=False)

    print()
    show = df[df.status == "ok"][
        ["method", "classifier", "f1_inflated_mean", "f1_loso_mean",
         "f1_loso_sd", "wilcoxon_vs_raw_p"]
    ]
    print(show.to_string(index=False))
    print(f"\nwrote {csv_path}")
    print(f"seeds={args.seeds}  classifiers={args.classifiers}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
