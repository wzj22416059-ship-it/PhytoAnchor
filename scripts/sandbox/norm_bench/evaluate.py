"""Benchmark harness: inflated (same-study split) vs LOSO (true generalisation).

The scientific point of the table is the *gap* between the two protocols. A
method that looks strong under a random split but collapses under
leave-one-study-out has simply learned the study, not the genotype -- which is
the failure mode documented for the B-group methods.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from .base import ATOL, CrossStudyNormalizer
from .methods_b import MethodUnavailable

CLASSIFIER_C = 1.0
MAX_ITER = 2000


def _classifier(name: str = "logreg") -> Pipeline:
    """Build the classifier pipeline. ``logreg`` is the historical default."""
    if name in ("logreg", "logistic"):
        est = LogisticRegression(C=CLASSIFIER_C, max_iter=MAX_ITER)
    elif name in ("linsvc", "svm"):
        from sklearn.svm import LinearSVC

        est = LinearSVC(C=0.1, max_iter=5000, dual="auto")
    elif name in ("centroid", "nearest_centroid"):
        from sklearn.neighbors import NearestCentroid

        est = NearestCentroid()
    else:
        raise ValueError(f"unknown classifier: {name}")
    return Pipeline([("scale", StandardScaler()), ("clf", est)])


def measure_single_sample_invariance(
    method: CrossStudyNormalizer,
    X_train: np.ndarray,
    meta_train,
    X_probe: np.ndarray,
    meta_probe,
    max_rows: int = 12,
) -> tuple[bool, float]:
    """Check ``transform(X[:1]) == transform(X)[:1]`` on a few probe rows.

    Returns ``(is_invariant, max_abs_diff)``.
    """
    method.fit(X_train, meta_train)
    probe = np.asarray(X_probe)[:max_rows]
    meta_p = meta_probe.iloc[:max_rows] if hasattr(meta_probe, "iloc") else meta_probe
    batch = method.transform(probe, meta_p)
    worst = 0.0
    for i in range(probe.shape[0]):
        one_meta = meta_p.iloc[[i]] if hasattr(meta_p, "iloc") else meta_p
        single = method.transform(probe[[i]], one_meta)
        worst = max(worst, float(np.max(np.abs(single[0] - batch[i]))))
    return worst < ATOL, worst


def _macro_f1(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    return float(f1_score(y_true, y_pred, average="macro", zero_division=0))


@dataclass
class FoldResult:
    protocol: str
    fold: str
    macro_f1: float
    n_test: int
    n_classes: int


@dataclass
class MethodResult:
    method: str
    group: str
    requires_test_batch: bool
    requires_pairing: bool
    status: str = "ok"
    note: str = ""
    single_sample_invariant: bool | None = None
    single_sample_max_diff: float | None = None
    folds: list[FoldResult] = field(default_factory=list)

    def summary(self) -> dict:
        d = {
            "method": self.method,
            "group": self.group,
            "requires_test_batch": self.requires_test_batch,
            "requires_pairing": self.requires_pairing,
            "status": self.status,
            "note": self.note,
            "single_sample_invariant": self.single_sample_invariant,
            "single_sample_max_abs_diff": (
                None if self.single_sample_max_diff is None
                else float(f"{self.single_sample_max_diff:.3e}")
            ),
        }
        for proto in ("inflated", "loso"):
            vals = [f.macro_f1 for f in self.folds
                    if f.protocol == proto and np.isfinite(f.macro_f1)]
            d[f"f1_{proto}_mean"] = round(float(np.mean(vals)), 4) if vals else None
            d[f"f1_{proto}_sd"] = round(float(np.std(vals, ddof=1)), 4) if len(vals) > 1 else None
            d[f"n_folds_{proto}"] = len(vals)
            if proto == "loso":
                all_loso = [f for f in self.folds if f.protocol == "loso"]
                d["n_folds_loso_unscorable"] = len(all_loso) - len(vals)
                d["unscorable_folds"] = [
                    f.fold for f in all_loso if not np.isfinite(f.macro_f1)
                ]
        if d.get("f1_inflated_mean") is not None and d.get("f1_loso_mean") is not None:
            d["f1_drop"] = round(d["f1_inflated_mean"] - d["f1_loso_mean"], 4)
        else:
            d["f1_drop"] = None
        return d


def _run_inflated(method: CrossStudyNormalizer, cohort, n_splits: int, seed: int,
                  classifier: str = "logreg") -> list[FoldResult]:
    y = cohort.meta["label"].to_numpy()
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    out: list[FoldResult] = []
    for k, (tr, te) in enumerate(skf.split(cohort.X, y)):
        m = type(method)(**method.hyperparams)
        m.fit(cohort.X[tr], cohort.meta.iloc[tr].reset_index(drop=True))
        Xtr = m.transform(cohort.X[tr], cohort.meta.iloc[tr].reset_index(drop=True))
        Xte = m.transform(cohort.X[te], cohort.meta.iloc[te].reset_index(drop=True))
        clf = _classifier(classifier).fit(Xtr, y[tr])
        pred = clf.predict(Xte)
        out.append(FoldResult("inflated", f"fold{k}", _macro_f1(y[te], pred),
                              len(te), len(np.unique(y[te]))))
    return out


def _run_loso(method: CrossStudyNormalizer, cohort,
              classifier: str = "logreg") -> list[FoldResult]:
    y = cohort.meta["label"].to_numpy()
    studies = cohort.meta["study"].to_numpy()
    out: list[FoldResult] = []
    for s in pd.unique(studies):
        te = np.where(studies == s)[0]
        tr = np.where(studies != s)[0]
        n_test_cls = int(len(np.unique(y[te])))
        # If the held-out study contains a single class, macro-F1 is degenerate:
        # predicting that one class scores 1.000 while saying nothing about
        # generalisation. Such a fold is recorded as unscorable (NaN) and left
        # out of the mean -- it must never be counted as a success.
        if n_test_cls < 2:
            out.append(FoldResult("loso", str(s), float("nan"), int(len(te)), n_test_cls))
            continue
        # Likewise, if holding the study out leaves a single class in training
        # the classifier cannot even be fitted.
        if len(np.unique(y[tr])) < 2:
            out.append(FoldResult("loso", str(s), float("nan"),
                                  int(len(te)), n_test_cls))
            continue
        m = type(method)(**method.hyperparams)
        m.fit(cohort.X[tr], cohort.meta.iloc[tr].reset_index(drop=True))
        Xtr = m.transform(cohort.X[tr], cohort.meta.iloc[tr].reset_index(drop=True))
        Xte = m.transform(cohort.X[te], cohort.meta.iloc[te].reset_index(drop=True))
        clf = _classifier(classifier).fit(Xtr, y[tr])
        pred = clf.predict(Xte)
        out.append(FoldResult("loso", str(s), _macro_f1(y[te], pred),
                              len(te), len(np.unique(y[te]))))
    return out


def evaluate_method(
    factory,
    cohort,
    group: str,
    n_splits: int = 5,
    seed: int = 2026,
    probe_rows: int = 12,
    classifier: str = "logreg",
) -> MethodResult:
    """Run one method through both protocols, recording why it may be N/A."""
    proto = factory()
    res = MethodResult(
        method=proto.name, group=group,
        requires_test_batch=bool(proto.requires_test_batch),
        requires_pairing=bool(proto.requires_pairing),
    )
    # Availability probe: fit on the FIRST TRAINING FOLD only. Fitting the probe
    # on the whole cohort (v1) would have handed held-out rows to fit(), even
    # though nothing was stored -- this keeps the probe honest too.
    y_all = cohort.meta["label"].to_numpy()
    skf0 = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    tr0, te0 = next(iter(skf0.split(cohort.X, y_all)))
    meta_tr0 = cohort.meta.iloc[tr0].reset_index(drop=True)
    try:
        proto.fit(cohort.X[tr0], meta_tr0)
    except MethodUnavailable as exc:
        res.status = "N/A"
        res.note = str(exc)
        return res

    # single-sample invariance probe: fit on the same training fold, probe on
    # rows drawn from that fold's own test side
    probe_idx = te0[:probe_rows]
    probe = cohort.X[probe_idx]
    meta_probe = cohort.meta.iloc[probe_idx].reset_index(drop=True)
    try:
        inv, diff = measure_single_sample_invariance(
            factory(), cohort.X[tr0], meta_tr0, probe, meta_probe,
        )
        res.single_sample_invariant = inv
        res.single_sample_max_diff = diff
    except Exception as exc:  # noqa: BLE001
        res.single_sample_invariant = None
        res.note = (res.note + " | invariance probe failed: " + type(exc).__name__).strip(" |")

    res.folds += _run_inflated(factory(), cohort, n_splits, seed, classifier)
    res.folds += _run_loso(factory(), cohort, classifier)
    return res


def benchmark(cohort, groups: dict[str, dict], n_splits: int = 5, seed: int = 2026) -> pd.DataFrame:
    rows = []
    for group, methods in groups.items():
        for name, factory in methods.items():
            res = evaluate_method(factory, cohort, group=group, n_splits=n_splits, seed=seed)
            rows.append(res.summary())
            flag = {"ok": "", "N/A": "  (N/A)"}.get(res.status, "")
            print(f"  {name:16s} inflated={res.summary().get('f1_inflated_mean')} "
                  f"loso={res.summary().get('f1_loso_mean')}{flag}")
    df = pd.DataFrame(rows)
    order = ["method", "group", "status", "requires_test_batch", "requires_pairing",
             "single_sample_invariant", "single_sample_max_abs_diff",
             "f1_inflated_mean", "f1_inflated_sd", "f1_loso_mean", "f1_loso_sd",
             "f1_drop", "n_folds_inflated", "n_folds_loso", "note"]
    return df[[c for c in order if c in df.columns]]
