#!/usr/bin/env python
"""T07a.3 -- run the real-data LOSO benchmark on the assembled tomato cohort.

Takes the Solyc-keyed series parsed by ``build_real_cohort.py``, puts them on a
comparable scale, intersects genes, attaches the manifest labels, and runs the
same A/B method grid used on synthetic data.

**Read the power warning.** After the GEO coverage reality (only 8 of 71 series
publish a table at all) the labelled subset is small -- of order 10-20 samples
across 4 studies. The numbers below are therefore a *pipeline proof on real
data*, not a verdict on any method. The report marks them as such.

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
from scripts.sandbox.real_geo.build_real_cohort import (  # noqa: E402
    build_series, load_labels, sample_id_from_filename,
)

PURE_SOLYC = ("GSE102374", "GSE109672", "GSE119493", "GSE273944")


@dataclass
class Cohort:
    X: np.ndarray
    meta: pd.DataFrame
    n_genes: int


def to_cpm(mat: pd.DataFrame, units: str) -> pd.DataFrame:
    """Put every series on a per-sample-million scale when it is counts-based."""
    if "counts" in units or units == "unknown":
        tot = mat.sum(axis=1)
        scale = tot.where(tot > 0)                 # zero-sum samples -> NaN, filled below
        out = mat.div(scale, axis=0) * 1e6
        return out.fillna(0.0)
    return mat          # cpm / fpkm / tpm already per-million-ish


def build(root: Path, label_kind: str) -> Cohort:
    labels = load_labels()
    label_of = {r.gsm: r for r in labels.itertuples()}

    frames, metas = {}, []
    for gse in PURE_SOLYC:
        rec = build_series(root / gse)
        mat = rec.get("matrix")
        if mat is None:
            print(f"  {gse}: skipped ({rec.get('status')})")
            continue
        mat = to_cpm(mat, rec["units"])
        frames[gse] = mat
        for col in mat.index:
            sid = sample_id_from_filename(col)
            row = label_of.get(sid) if sid else None
            if row is None:
                continue
            lab = getattr(row, "tissue" if label_kind == "tissue" else "cultivar", None)
            if lab is None or lab != lab or str(lab).strip() in ("", "nan", "None"):
                continue
            metas.append({"sample": col, "gsm": sid, "study": gse,
                          "label": str(lab), "series_units": rec["units"]})
        print(f"  {gse}: {mat.shape[0]} samples, {mat.shape[1]} genes, "
              f"units={rec['units']}")

    if not metas:
        raise SystemExit(f"no {label_kind}-labelled samples found")

    meta_df = pd.DataFrame(metas)
    common = None
    for gse in meta_df["study"].unique():
        genes = set(frames[gse].columns) if gse in frames else set()
        common = genes if common is None else (common & genes)
    common = sorted(common or [])
    if len(common) < 1000:
        raise SystemExit(f"only {len(common)} common genes across labelled studies")

    X = np.vstack([frames[g].loc[meta_df.loc[meta_df.study == g, "sample"]]
                   .reindex(columns=common).to_numpy(dtype=np.float64)
                   for g in meta_df["study"].unique()])
    # a gene absent from one series arrives as NaN; treat it as "not expressed"
    X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
    keep = X.std(axis=0) > 0
    X, common = X[:, keep], [g for g, k in zip(common, keep) if k]
    meta_out = meta_df[["sample", "study", "label"]].reset_index(drop=True)
    return Cohort(X=X, meta=meta_out, n_genes=len(common))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=str(REPO_ROOT / "tmp" / "geo_suppl"))
    ap.add_argument("--out-dir", default=str(REPO_ROOT / "tasks" / "inbox"
                                             / "T07a_real_geo_expr"))
    ap.add_argument("--classifier", default="logreg")
    args = ap.parse_args()

    root = Path(args.root)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    summary = {}
    for kind, fname in (("tissue", "real_task2_loso.csv"),
                        ("cultivar", "real_task4_loso.csv")):
        print(f"\n=== {kind} cohort ===")
        try:
            coh = build(root, kind)
        except SystemExit as exc:
            print(f"  skipped: {exc}")
            summary[kind] = {"status": "skipped", "reason": str(exc)}
            continue

        n_studies = coh.meta["study"].nunique()
        n_classes = coh.meta["label"].nunique()
        print(f"  cohort: {len(coh.meta)} samples, {coh.n_genes} genes, "
              f"{n_studies} studies, {n_classes} classes")
        print("  labels:", coh.meta.groupby("study")["label"].unique().to_dict())

        if n_studies < 2 or n_classes < 2:
            summary[kind] = {"status": "degenerate", "n_samples": len(coh.meta),
                             "n_studies": int(n_studies), "n_classes": int(n_classes)}
            print("  degenerate (need >=2 studies and >=2 classes); not scored")
            continue

        # A study can only be held out if the remaining studies still contain at
        # least two classes; otherwise that fold cannot even be fitted. If no
        # study qualifies, the label is perfectly confounded with study.
        studies_all = list(coh.meta["study"].unique())
        valid = []
        for s in studies_all:
            rest = set(coh.meta.loc[coh.meta.study != s, "label"])
            if len(rest) >= 2:
                valid.append(s)
        if not valid:
            reason = ("label is perfectly confounded with study: holding out any "
                      "study leaves a single class in training, so LOSO cannot be "
                      "fitted at all")
            summary[kind] = {"status": "confounded", "n_samples": len(coh.meta),
                             "n_studies": int(n_studies), "n_classes": int(n_classes),
                             "reason": reason}
            print(f"  CONFOUNDED: {reason}")
            continue
        if len(valid) < n_studies:
            print(f"  note: {len(valid)}/{n_studies} studies are scorable under LOSO "
                  f"({sorted(set(studies_all) - set(valid))} would leave one class)")

        rows = []
        for group, methods in (("A_single_sample", GROUP_A), ("B_cross_study", GROUP_B)):
            for name, factory in methods.items():
                res = evaluate_method(factory, coh, group=group, n_splits=3,
                                      seed=2026, classifier=args.classifier)
                d = res.summary()
                d.update({"cohort": kind, "classifier": args.classifier,
                          "n_samples": len(coh.meta), "n_genes": coh.n_genes,
                          "n_studies": int(n_studies), "n_classes": int(n_classes)})
                rows.append(d)
                print(f"    {name:16s} inflated={d.get('f1_inflated_mean')} "
                      f"loso={d.get('f1_loso_mean')} {d.get('status')}")
        df = pd.DataFrame(rows)
        df.to_csv(out_dir / fname, index=False)
        print(f"  wrote {out_dir/fname}")
        summary[kind] = {"status": "scored", "n_samples": len(coh.meta),
                         "n_genes": coh.n_genes, "n_studies": int(n_studies),
                         "n_classes": int(n_classes), "csv": fname}

    (out_dir / "real_loso_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nwrote {out_dir/'real_loso_summary.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
