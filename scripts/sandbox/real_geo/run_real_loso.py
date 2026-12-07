#!/usr/bin/env python
"""T07a.3 -- real-data LOSO on the per-study matched matrices.

Consumes ``tasks/inbox/T07a_real_geo_expr/per_study/<GSE>.matched.tsv.gz``
(genes x GSM, produced by the v2 fetcher) plus the audit row that records each
study's units, then runs the same A/B method grid used on synthetic data with
leave-one-study-out.

Why this file exists rather than re-parsing raw GEO: the per-study matrices are
already ID-normalised (``SolycNNgNNNNNN``) and already restricted to the GSMs
that appear in our manifests, so labels line up without guessing.

Power warning
-------------
After GEO's coverage reality (only a handful of tomato series publish a table,
and fewer still overlap our curated manifests) the labelled cohort is of order
20 samples across 5 studies. The table below is a *real-data pipeline proof*;
it is NOT a basis for ranking methods. Every number carries n and fold count.

CLI
---
    python scripts/sandbox/real_geo/run_real_loso.py
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.norm_bench import GROUP_A, GROUP_B, evaluate_method  # noqa: E402

INBOX = REPO_ROOT / "tasks" / "inbox" / "T07a_real_geo_expr"


@dataclass
class Cohort:
    X: np.ndarray
    meta: pd.DataFrame
    n_genes: int
    studies: list


def load_labels() -> pd.DataFrame:
    rows = []
    for rel, tissue_col, cv_col in (
        ("data/manifests/tomato_task4_cultivar_leaf_v1.csv", "tissue_v2", "canonical_cultivar"),
        ("data/manifests/tomato_task2_tissue_v1.csv", "tissue_v2", "canonical_cultivar"),
    ):
        p = REPO_ROOT / rel
        if not p.exists():
            continue
        d = pd.read_csv(p, low_memory=False)
        for _, r in d.iterrows():
            rows.append({
                "gsm": str(r.get("gsm", "")),
                "study": str(r.get("gse", "")),
                "tissue": r.get(tissue_col),
                "cultivar": r.get(cv_col),
            })
    return pd.DataFrame(rows).drop_duplicates("gsm")


def to_comparable(mat: pd.DataFrame, units: str) -> pd.DataFrame:
    """Put counts-based studies on a per-million scale; leave FPKM/TPM alone."""
    u = str(units).lower()
    if "count" in u or u in ("", "nan", "none"):
        tot = mat.sum(axis=1)
        return mat.div(tot.where(tot > 0), axis=0).mul(1e6).fillna(0.0)
    return mat


def build(label_kind: str) -> Cohort:
    audit_path = INBOX / "geo_suppl_audit.csv"
    if not audit_path.exists():
        raise SystemExit(f"missing {audit_path}")
    audit = pd.read_csv(audit_path)
    ok = audit[audit["status"] == "ok"]
    units_of = dict(zip(ok["gse"], ok["unit"]))

    labels = load_labels().set_index("gsm")
    frames, rows = {}, []
    for f in sorted((INBOX / "per_study").glob("*.matched.tsv.gz")):
        gse = f.name.split(".")[0]
        mat = pd.read_csv(f, sep="\t", index_col=0).T       # samples x genes
        mat.index = mat.index.astype(str)
        mat = to_comparable(mat, units_of.get(gse, ""))
        keep = []
        for gsm in mat.index:
            if gsm not in labels.index:
                continue
            lab = labels.loc[gsm, label_kind]
            if lab is None or lab != lab or str(lab).strip() in ("", "nan", "None"):
                continue
            rows.append({"sample": gsm, "study": gse, "label": str(lab),
                         "units": units_of.get(gse, "")})
            keep.append(gsm)
        if keep:
            frames[gse] = mat.loc[keep]
            print(f"  {gse}: {len(keep)}/{mat.shape[0]} labelled  "
                  f"genes={mat.shape[1]}  units={units_of.get(gse)}")

    if not rows:
        raise SystemExit(f"no {label_kind}-labelled samples in per_study matrices")

    meta = pd.DataFrame(rows)
    common = None
    for gse in meta["study"].unique():
        g = set(frames[gse].columns)
        common = g if common is None else (common & g)
    common = sorted(common or [])
    if len(common) < 1000:
        raise SystemExit(f"only {len(common)} genes shared across labelled studies")

    X = np.vstack([frames[g].loc[meta.loc[meta.study == g, "sample"]]
                   .reindex(columns=common).to_numpy(dtype=np.float64)
                   for g in meta["study"].unique()])
    X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
    keep = X.std(axis=0) > 0
    X, common = X[:, keep], [c for c, k in zip(common, keep) if k]
    return Cohort(X=X, meta=meta[["sample", "study", "label"]].reset_index(drop=True),
                  n_genes=len(common), studies=list(meta["study"].unique()))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--classifier", default="logreg")
    ap.add_argument("--folds", type=int, default=3)
    args = ap.parse_args()

    summary = {}
    for kind, fname in (("cultivar", "real_task4_loso.csv"),
                        ("tissue", "real_task2_loso.csv")):
        print(f"\n=== {kind} cohort ===")
        try:
            coh = build(kind)
        except SystemExit as exc:
            print(f"  skipped: {exc}")
            summary[kind] = {"status": "unavailable", "reason": str(exc)}
            continue

        n_studies = coh.meta["study"].nunique()
        classes = sorted(coh.meta["label"].unique())
        print(f"  cohort: {len(coh.meta)} samples x {coh.n_genes} genes, "
              f"{n_studies} studies, {len(classes)} classes {classes}")

        valid = [s for s in coh.studies
                 if len(set(coh.meta.loc[coh.meta.study != s, "label"])) >= 2]
        print(f"  studies scorable under LOSO: {len(valid)}/{n_studies}")
        if not valid:
            summary[kind] = {"status": "confounded", "n_samples": len(coh.meta),
                             "n_studies": int(n_studies), "classes": classes}
            print("  CONFOUNDED: holding out a study leaves one class; not scored")
            continue

        rows = []
        for group, methods in (("A_single_sample", GROUP_A), ("B_cross_study", GROUP_B)):
            for name, factory in methods.items():
                res = evaluate_method(factory, coh, group=group, n_splits=args.folds,
                                      seed=2026, classifier=args.classifier)
                d = res.summary()
                d.update({"cohort": kind, "classifier": args.classifier,
                          "n_samples": len(coh.meta), "n_genes": coh.n_genes,
                          "n_studies": int(n_studies), "n_classes": len(classes)})
                rows.append(d)
                print(f"    {name:16s} inflated={d.get('f1_inflated_mean')} "
                      f"loso={d.get('f1_loso_mean')} {d.get('status')}")
        df = pd.DataFrame(rows)
        df.to_csv(INBOX / fname, index=False)
        print(f"  wrote {INBOX/fname}")
        summary[kind] = {"status": "scored", "n_samples": len(coh.meta),
                         "n_genes": coh.n_genes, "n_studies": int(n_studies),
                         "classes": classes, "csv": fname,
                         "studies_scorable": len(valid)}

    (INBOX / "real_loso_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nwrote {INBOX/'real_loso_summary.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
