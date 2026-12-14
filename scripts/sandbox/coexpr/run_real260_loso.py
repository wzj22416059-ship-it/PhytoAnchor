#!/usr/bin/env python
"""T15 Subtask 3 -- real 260-sample tissue LOSO on the AWS matrix.

Group A (strictly single-sample: ``raw_log2``, ``yugene``, ``upc_approx``,
``tsp_rank``) versus Group B (batch-alignment: ``combat_addon``, ``fsqn``,
``qn_target``), evaluated by leave-one-study-out tissue classification.

The guard from ``preflight_selfaudit.py`` is enforced in the fold loop: a
held-out study that contains only one tissue class scores a degenerate 1.000 and
says nothing about generalisation, so it is recorded as unscorable and excluded
from the mean. The same applies when holding a study out leaves one class in
training. Fold counts are reported explicitly so no mean rests on one fold.

CLI
---
    python scripts/sandbox/coexpr/run_real260_loso.py
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.coexpr.coexpr_engine import (  # noqa: E402
    filter_expressed,
    load_expression,
    load_metadata,
)
from scripts.sandbox.norm_bench.evaluate import _macro_f1, _classifier  # noqa: E402
from scripts.sandbox.norm_bench.methods_a import (  # noqa: E402
    RawLog2TPM, TSPRank, UPCApprox, YuGene,
)
from scripts.sandbox.norm_bench.methods_b import (  # noqa: E402
    ComBatAddon, FSQN, QNTarget,
)

TPM = REPO_ROOT / "data" / "pilot_260" / "tomato_full_tpm_matrix.tsv.gz"
QC = REPO_ROOT / "data" / "pilot_260" / "tomato_full_qc_fingerprints.csv"
CANON = REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
OUT = REPO_ROOT / "tasks" / "inbox" / "T15_coexpression_260"

METHODS = {
    "A": {"raw_log2": RawLog2TPM, "yugene": YuGene, "upc_approx": UPCApprox,
          "tsp_rank": TSPRank},
    "B": {"combat_addon": ComBatAddon, "fsqn": FSQN, "qn_target": QNTarget},
}


@dataclass
class Cohort:
    X: np.ndarray
    meta: pd.DataFrame
    n_genes: int
    source: str
    dropped: dict


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n-genes", type=int, default=2000,
                    help="most-variable genes used as classifier features")
    ap.add_argument("--classifier", default="logreg")
    ap.add_argument("--min-tissue-samples", type=int, default=5)
    ap.add_argument("--suffix", default="",
                    help="appended to output filenames (for sensitivity runs)")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    raw = load_expression(TPM)
    mat = filter_expressed(raw, min_tpm=1.0, min_samples=10)
    meta = load_metadata(QC, CANON, list(mat.columns))

    # ---- tissue labels: drop the catch-all bucket, keep organs with enough samples
    counts = meta["tissue"].value_counts()
    keep_tissues = [t for t in counts.index
                    if t != "other/unknown" and counts[t] >= args.min_tissue_samples]
    mask = meta["tissue"].isin(keep_tissues).to_numpy()
    meta2 = meta.loc[mask].reset_index()
    sub = mat.loc[:, meta2["gsm"].to_numpy()]
    print(f"tissue classes kept: {keep_tissues}")
    print(f"samples: {len(meta2)} (dropped {int((~mask).sum())} other/unknown or rare)")
    print("per tissue:", meta2["tissue"].value_counts().to_dict())

    # ---- features: most variable genes, samples x genes
    var = sub.var(axis=1).sort_values(ascending=False)
    feat = sub.loc[var.index[:args.n_genes]]
    X = feat.to_numpy(dtype=np.float64).T          # samples x genes
    print(f"features: {X.shape[1]} genes x {X.shape[0]} samples")

    cohort = Cohort(X=X, meta=pd.DataFrame({
        "study": meta2["study"].to_numpy(),
        "label": meta2["tissue"].to_numpy(),
    }), n_genes=X.shape[1], source="aws260", dropped={})

    # ---- which studies can be scored at all?
    per_study = cohort.meta.groupby("study")["label"].nunique()
    scorable_studies = sorted(per_study[per_study >= 2].index)
    print(f"studies: {len(per_study)} total | with >=2 tissue classes: "
          f"{len(scorable_studies)}")

    rows = []
    for group, methods in METHODS.items():
        for name, cls in methods.items():
            t1 = time.time()
            fold_rows = []
            for s in pd.unique(cohort.meta["study"]):
                te = np.where(cohort.meta["study"].to_numpy() == s)[0]
                tr = np.where(cohort.meta["study"].to_numpy() != s)[0]
                y = cohort.meta["label"].to_numpy()
                n_test_cls = int(len(np.unique(y[te])))
                n_train_cls = int(len(np.unique(y[tr])))
                if n_test_cls < 2 or n_train_cls < 2:
                    fold_rows.append({"study": s, "scorable": False,
                                      "n_test": int(len(te)), "n_classes": n_test_cls,
                                      "macro_f1": np.nan})
                    continue
                m = cls()
                m.fit(X[tr], cohort.meta.iloc[tr].reset_index(drop=True))
                Xtr = m.transform(X[tr], cohort.meta.iloc[tr].reset_index(drop=True))
                Xte = m.transform(X[te], cohort.meta.iloc[te].reset_index(drop=True))
                clf = _classifier(args.classifier).fit(Xtr, y[tr])
                pred = clf.predict(Xte)
                # A degenerate classifier that predicts one class in every fold
                # makes macro-F1 a function of the test-fold class mix alone, so
                # different methods land on identical means. Record the diversity
                # and the majority-class baseline so the table cannot be misread.
                n_pred_cls = int(len(np.unique(pred)))
                majority = pd.Series(y[te]).value_counts().idxmax()
                base_f1 = _macro_f1(y[te], np.full(len(te), majority))
                fold_rows.append({"study": s, "scorable": True, "n_test": int(len(te)),
                                  "n_classes": n_test_cls,
                                  "n_pred_classes": n_pred_cls,
                                  "majority_class_f1": round(float(base_f1), 4),
                                  "macro_f1": _macro_f1(y[te], pred)})
            fd = pd.DataFrame(fold_rows)
            fd["method"] = name
            fd["group"] = group
            fd.to_csv(OUT / f"real260_loso_folds_{name}{args.suffix}.csv", index=False,
                      encoding="utf-8-sig")
            sc = fd[fd["scorable"]]
            rows.append({
                "group": group,
                "method": name,
                "n_folds_total": int(len(fd)),
                "n_folds_scorable": int(len(sc)),
                "n_samples_scorable": int(sc["n_test"].sum()) if len(sc) else 0,
                "macro_f1_mean": (round(float(sc["macro_f1"].mean()), 4)
                                  if len(sc) else None),
                "macro_f1_sd": (round(float(sc["macro_f1"].std(ddof=1)), 4)
                                if len(sc) > 1 else None),
                "macro_f1_min": round(float(sc["macro_f1"].min()), 4) if len(sc) else None,
                "macro_f1_max": round(float(sc["macro_f1"].max()), 4) if len(sc) else None,
                "majority_baseline_mean": (round(float(sc["majority_class_f1"].mean()), 4)
                                           if len(sc) else None),
                "folds_predicting_one_class": (int((sc["n_pred_classes"] == 1).sum())
                                               if len(sc) else None),
                "delta_vs_majority": (round(float((sc["macro_f1"]
                                                   - sc["majority_class_f1"]).mean()), 4)
                                      if len(sc) else None),
                "seconds": round(time.time() - t1, 1),
            })
            print(f"  {group} {name:14s} scorable folds {len(sc):2d}/{len(fd)}  "
                  f"mean macro-F1 {rows[-1]['macro_f1_mean']}  ({rows[-1]['seconds']}s)")

    res = pd.DataFrame(rows)
    res.to_csv(OUT / f"real260_tissue_loso{args.suffix}.csv", index=False,
               encoding="utf-8-sig")

    summary = {
        "task": "T15.3 real 260-sample AWS tissue LOSO",
        "n_genes_used": int(X.shape[1]),
        "matrix": {"samples_used": int(X.shape[0]), "genes_used": int(X.shape[1]),
                   "samples_total": int(mat.shape[1])},
        "tissues": keep_tissues,
        "n_studies_total": int(len(per_study)),
        "n_studies_with_ge2_tissue_classes": int(len(scorable_studies)),
        "scorable_studies": [str(s) for s in scorable_studies],
        "guard": ("a held-out study with <2 tissue classes, or a training set left "
                  "with <2 classes, is recorded unscorable and excluded from the mean "
                  "(preflight_selfaudit.py rule)"),
        "results": rows,
        "group_means": {
            g: (round(float(res[res.group == g]["macro_f1_mean"].mean()), 4)
                if (res.group == g).any() else None) for g in ("A", "B")
        },
        "runtime_seconds": round(time.time() - t0, 1),
    }
    (OUT / f"real260_tissue_loso_summary{args.suffix}.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nwrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
