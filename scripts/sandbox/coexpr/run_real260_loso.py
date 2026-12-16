#!/usr/bin/env python
"""T19 canonical-study zero-leakage tissue_v2 leave-one-study-out (LOSO).

The original T18 LOSO used the first canonical metadata row per GSM, which is
ambiguous for the 35 GSMs that belong to multiple overlapping GSE series.  This
version uses the deterministic connected-component study ids from
``study_dedup.py`` (64 canonical studies); the M3/LOSO grouping is therefore
independent of metadata row order.

Fixes two T15 issues called out by the red-team audit:

1. Feature selection (expression filter TPM>=1 in >=10 training samples, then
   top-variance genes for n_features in {200, 2000}) is now performed **strictly
   inside each training fold**.  The held-out study never enters expression
   filtering, variance ranking, method fitting or classifier scaling.
2. Tissue labels use the curated ``tissue_v2`` column (17 multi-tissue studies,
   76 samples in those studies; 42 fruit samples overall), not the old coarse
   ``tissue`` column.

Reports per-fold sample size, uncovered tissue classes, per-class recall,
balanced accuracy and macro-F1 for Group A (single-sample normalisers) and
Group B (batch-alignment methods).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.coexpr.coexpr_engine import (  # noqa: E402
    load_expression,
    load_metadata,
)
from scripts.sandbox.coexpr.study_dedup import attach_canonical_studies  # noqa: E402
from scripts.sandbox.norm_bench.evaluate import _classifier, _macro_f1  # noqa: E402
from scripts.sandbox.norm_bench.methods_a import (  # noqa: E402
    RawLog2TPM, TSPRank, UPCApprox, YuGene,
)
from scripts.sandbox.norm_bench.methods_b import (  # noqa: E402
    ComBatAddon, FSQN, QNTarget,
)

TPM = REPO_ROOT / "data" / "pilot_260" / "tomato_full_tpm_matrix.tsv.gz"
QC = REPO_ROOT / "data" / "pilot_260" / "tomato_full_qc_fingerprints.csv"
CANON = REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
MANIFEST = REPO_ROOT / "data" / "manifests" / "tomato_pilot_284_srr_resolved.csv"
OUT = REPO_ROOT / "tasks" / "inbox" / "T19_evidence_cards"

METHODS = {
    "A": {"raw_log2": RawLog2TPM, "yugene": YuGene, "upc_approx": UPCApprox,
          "tsp_rank": TSPRank},
    "B": {"combat_addon": ComBatAddon, "fsqn": FSQN, "qn_target": QNTarget},
}


def select_fold_features(X_train_genes_by_samples: np.ndarray, n_features: int,
                         min_tpm: float = 1.0, min_samples: int = 10) -> np.ndarray:
    """Select feature gene indices using ONLY the training samples.

    ``X_train_genes_by_samples`` is the raw TPM matrix restricted to training
    samples (genes x samples).  Returns row indices into that gene axis: genes
    with TPM >= min_tpm in >= min_samples training samples, then the n_features
    with the largest variance (raw TPM, stable sort for deterministic ties).
    """
    X = np.asarray(X_train_genes_by_samples, dtype=np.float64)
    expressed = (X >= float(min_tpm)).sum(axis=1) >= int(min_samples)
    idx = np.flatnonzero(expressed)
    if len(idx) == 0:
        return idx
    var = X[idx].var(axis=1)
    order = np.argsort(-var, kind="stable")
    return idx[order[: min(int(n_features), len(order))]]


def per_class_recall(y_true: np.ndarray, y_pred: np.ndarray,
                     classes: list[str]) -> dict[str, float | None]:
    out = {}
    for c in classes:
        support = int((y_true == c).sum())
        out[str(c)] = (round(float(((y_pred == c) & (y_true == c)).sum() / support), 4)
                       if support else None)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--classifier", default="logreg")
    ap.add_argument("--feature-sizes", default="200,2000")
    ap.add_argument("--min-tpm", type=float, default=1.0)
    ap.add_argument("--min-samples", type=int, default=10)
    ap.add_argument("--out-dir", default=str(OUT))
    args = ap.parse_args()
    out_dir = Path(args.out_dir)
    feature_sizes = [int(x) for x in args.feature_sizes.split(",") if x.strip()]
    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    print("[T19 LOSO] loading 260-sample AWS matrix")
    raw = load_expression(TPM)
    meta = load_metadata(QC, CANON, list(raw.columns))
    meta = attach_canonical_studies(meta, canonical_path=CANON,
                                    manifest_path=MANIFEST)
    X_all = raw.to_numpy(dtype=np.float64)               # genes x samples
    studies = meta["study"].astype(str).to_numpy()
    y = meta["tissue_v2"].astype(str).to_numpy()
    unique_studies = list(pd.unique(studies))
    multi = sorted({s for s in unique_studies
                    if len(set(y[studies == s])) >= 2})
    print(f"  genes={X_all.shape[0]} samples={X_all.shape[1]} "
          f"studies={len(unique_studies)} multi-tissue studies={len(multi)} "
          f"samples in multi={int(np.isin(studies, multi).sum())}")
    print("  tissue_v2 counts:", pd.Series(y).value_counts().to_dict())

    fold_rows = []
    # Outer loop over held-out studies so feature selection is recomputed once
    # per fold and reused across all methods / feature sizes.
    for s in unique_studies:
        te = np.where(studies == s)[0]
        tr = np.where(studies != s)[0]
        classes_test = sorted(set(y[te]))
        classes_train = set(y[tr])
        uncovered = [c for c in classes_test if c not in classes_train]
        n_test_cls = len(classes_test)
        n_train_cls = len(classes_train)
        scorable = int(n_test_cls >= 2 and n_train_cls >= 2)
        reason = ""
        if not scorable:
            if n_test_cls < 2:
                reason = "test study has <2 tissue classes"
            if n_train_cls < 2:
                reason = (reason + "; " if reason else "") + "training set has <2 classes"

        X_train_genes = X_all[:, tr]
        X_test_genes = X_all[:, te]
        meta_tr = meta.iloc[tr].reset_index(drop=True)
        meta_te = meta.iloc[te].reset_index(drop=True)

        for n_features in feature_sizes:
            if not scorable:
                for group, methods in METHODS.items():
                    for name in methods:
                        fold_rows.append({
                            "n_features": n_features, "group": group,
                            "method": name, "study": s, "scorable": False,
                            "n_test": int(len(te)),
                            "n_test_classes": n_test_cls,
                            "n_train_classes": n_train_cls,
                            "classes_test": ";".join(classes_test),
                            "classes_uncovered": ";".join(uncovered),
                            "n_features_selected": 0,
                            "n_expressed_training": 0,
                            "balanced_accuracy": np.nan,
                            "macro_f1": np.nan,
                            "per_class_recall": "",
                            "n_pred_classes": 0,
                            "reason": reason,
                        })
                continue

            sel = select_fold_features(X_train_genes, n_features,
                                       min_tpm=args.min_tpm,
                                       min_samples=args.min_samples)
            Xtr_raw = X_train_genes[sel].T           # train samples x selected genes
            Xte_raw = X_test_genes[sel].T            # test samples x selected genes
            # number of genes passing the training-fold expression filter
            n_expressed = int(((X_train_genes >= args.min_tpm).sum(axis=1)
                               >= args.min_samples).sum())

            for group, methods in METHODS.items():
                for name, cls in methods.items():
                    m = cls()
                    m.fit(Xtr_raw, meta_tr)
                    Xtr = m.transform(Xtr_raw, meta_tr)
                    Xte = m.transform(Xte_raw, meta_te)
                    clf = _classifier(args.classifier).fit(Xtr, y[tr])
                    pred = clf.predict(Xte)
                    rec = per_class_recall(y[te], pred, classes_test)
                    fold_rows.append({
                        "n_features": n_features, "group": group,
                        "method": name, "study": s, "scorable": True,
                        "n_test": int(len(te)),
                        "n_test_classes": n_test_cls,
                        "n_train_classes": n_train_cls,
                        "classes_test": ";".join(classes_test),
                        "classes_uncovered": ";".join(uncovered),
                        "n_features_selected": int(len(sel)),
                        "n_expressed_training": n_expressed,
                        "balanced_accuracy": round(
                            float(balanced_accuracy_score(y[te], pred)), 4),
                        "macro_f1": round(float(_macro_f1(y[te], pred)), 4),
                        "per_class_recall": json.dumps(rec, ensure_ascii=False),
                        "n_pred_classes": int(len(np.unique(pred))),
                        "reason": "",
                    })

    folds = pd.DataFrame(fold_rows)
    # sort method order deterministically
    order = {name: i for i, name in enumerate(
        ["raw_log2", "yugene", "upc_approx", "tsp_rank",
         "combat_addon", "fsqn", "qn_target"])}
    folds["_ord"] = folds["method"].map(order)
    folds = folds.sort_values(["n_features", "_ord", "study"], kind="stable").drop(columns="_ord")
    cols = ["n_features", "group", "method", "study", "scorable", "n_test",
            "n_test_classes", "n_train_classes", "classes_test",
            "classes_uncovered", "n_features_selected", "n_expressed_training",
            "balanced_accuracy", "macro_f1", "per_class_recall",
            "n_pred_classes", "reason"]
    folds = folds[cols]
    folds.to_csv(out_dir / "real260_loso_canonical_study_folds.csv", index=False,
                 encoding="utf-8-sig")

    # ---- method-level summary ----
    summary_rows = []
    for n_features in feature_sizes:
        for group, methods in METHODS.items():
            for name in methods:
                sub = folds[(folds["n_features"] == n_features)
                            & (folds["method"] == name)]
                sc = sub[sub["scorable"]]
                # mean per-class recall across scorable folds where class occurred
                rec_all: dict[str, list[float]] = {}
                for s in sc["per_class_recall"]:
                    if not s:
                        continue
                    for k, v in json.loads(s).items():
                        if v is not None:
                            rec_all.setdefault(k, []).append(float(v))
                mean_rec = {k: round(float(np.mean(v)), 4) for k, v in sorted(rec_all.items())}
                summary_rows.append({
                    "n_features": n_features, "group": group, "method": name,
                    "n_folds_total": int(len(sub)),
                    "n_folds_scorable": int(len(sc)),
                    "n_samples_scorable": int(sc["n_test"].sum()) if len(sc) else 0,
                    "balanced_accuracy_mean": (
                        round(float(sc["balanced_accuracy"].mean()), 4)
                        if len(sc) else None),
                    "balanced_accuracy_sd": (
                        round(float(sc["balanced_accuracy"].std(ddof=1)), 4)
                        if len(sc) > 1 else None),
                    "macro_f1_mean": (
                        round(float(sc["macro_f1"].mean()), 4)
                        if len(sc) else None),
                    "macro_f1_sd": (
                        round(float(sc["macro_f1"].std(ddof=1)), 4)
                        if len(sc) > 1 else None),
                    "folds_predicting_one_class": (
                        int((sc["n_pred_classes"] == 1).sum()) if len(sc) else None),
                    "mean_per_class_recall": json.dumps(mean_rec, ensure_ascii=False),
                })
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(out_dir / "real260_loso_canonical_study.csv", index=False,
                   encoding="utf-8-sig")

    # ---- extra JSON summary + group stats ----
    out_json = {
        "task": "T19 canonical-study zero-leakage tissue_v2 LOSO",
        "study_source": "deterministic connected-component canonical studies (study_dedup.py)",
        "n_genes_total": int(X_all.shape[0]),
        "n_samples_total": int(X_all.shape[1]),
        "n_studies_total": int(len(unique_studies)),
        "n_multi_tissue_studies": int(len(multi)),
        "multi_tissue_studies": multi,
        "n_samples_in_multi_tissue_studies": int(np.isin(studies, multi).sum()),
        "tissue_v2_counts": pd.Series(y).value_counts().to_dict(),
        "feature_selection": ("in-fold: training samples only; expression "
                              "TPM>=1 in >=10 training samples, then top "
                              "variance (raw TPM)"),
        "feature_sizes": feature_sizes,
        "group_means_by_n_features": {
            str(nf): {
                g: {
                    "balanced_accuracy_mean": round(float(
                        summary[(summary.n_features == nf)
                                & (summary.group == g)]["balanced_accuracy_mean"].mean()), 4),
                    "macro_f1_mean": round(float(
                        summary[(summary.n_features == nf)
                                & (summary.group == g)]["macro_f1_mean"].mean()), 4),
                } for g in ("A", "B")
            } for nf in feature_sizes
        },
        "runtime_seconds": round(time.time() - t0, 1),
    }
    (out_dir / "real260_loso_canonical_study_summary.json").write_text(
        json.dumps(out_json, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(summary.to_string(index=False, max_colwidth=40))
    print(f"\nwrote {out_dir}  ({out_json['runtime_seconds']}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
