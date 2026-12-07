#!/usr/bin/env python
"""T07a.4 (expanded) -- LOSO on ALL samples of the fetched series.

The per-study ``*_matched.tsv.gz`` files only contain the GSMs that already sit
in our manifests (24 samples). That is far too few to say anything.

But ``data/canonical/tomato_samples_clean.csv`` carries a curated ``tissue``
label for 3,261 tomato GSMs, and it covers **131 / 131** of the samples in the
eight series we downloaded. Using that table instead of the manifest subset
lifts the cohort from 23 to 131 samples across 8 studies -- still small, but
finally enough for a LOSO run with more than one class per fold.

Labels come from ``data/canonical`` (the project's own curated table), NOT from
raw titles, so this is stronger than the "title-derived" fallback the outbox
suggested.

CLI
---
    python scripts/sandbox/real_geo/run_real_loso_expanded.py
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.norm_bench import GROUP_A, GROUP_B, evaluate_method  # noqa: E402
from scripts.sandbox.real_geo.build_real_cohort import (  # noqa: E402
    SOLYC_RE,
    parse_sample_table,
    series_tables,
)
from scripts.sandbox.real_geo.run_real_loso import to_comparable  # noqa: E402

INBOX = REPO_ROOT / "tasks" / "inbox" / "T07a_real_geo_expr"
CLEAN = REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
GSM_RE = re.compile(r"(GSM\d+)")

# units per series, taken from the shared audit CSV where available
UNIT_FALLBACK = {
    "GSE109672": "counts", "GSE117766": "counts", "GSE119493": "fpkm",
    "GSE273944": "counts", "GSE102374": "unknown", "GSE106337": "log2_cpm",
    "GSE200978": "counts", "GSE117733": "counts",
}


class Cohort:
    def __init__(self, X, meta, n_genes, studies):
        self.X, self.meta, self.n_genes, self.studies = X, meta, n_genes, studies


def build(root: Path, label_col: str = "tissue",
          min_solyc_genes: int = 5000) -> Cohort:
    meta_tbl = pd.read_csv(CLEAN, low_memory=False)
    meta_tbl["gsm"] = meta_tbl["gsm"].astype(str)
    label_of = dict(zip(meta_tbl["gsm"], meta_tbl[label_col].fillna("").astype(str)))

    frames, rows = {}, []
    for sd in sorted(p for p in root.iterdir() if p.is_dir()):
        gse = sd.name
        mats = {}
        for t in series_tables(sd):
            m = GSM_RE.match(t.name)
            if not m:
                continue
            try:
                s, _ns = parse_sample_table(t)
            except Exception:  # noqa: BLE001
                continue
            mats[m.group(1)] = s
        if not mats:
            continue
        mat = pd.DataFrame(mats).T
        # Only Solyc-keyed genes can be joined across studies. GSE106337 ships
        # Entrez/GenBank ids and GSE200978 ships exon ids -- including them would
        # silently collapse the common gene set to zero.
        solyc_cols = [c for c in mat.columns if SOLYC_RE.match(str(c))]
        if len(solyc_cols) < min_solyc_genes:
            print(f"  {gse}: skipped ({len(solyc_cols)} Solyc genes < {min_solyc_genes}; "
                  f"id space is {mat.columns[0] if len(mat.columns) else 'empty'!r}-like)")
            continue
        mat = mat[solyc_cols]
        mat = to_comparable(mat, UNIT_FALLBACK.get(gse, ""))
        keep = [g for g in mat.index if label_of.get(g, "").strip() not in ("", "nan", "None")]
        for g in keep:
            rows.append({"sample": g, "study": gse, "label": label_of[g]})
        if keep:
            frames[gse] = mat.loc[keep]
            print(f"  {gse}: {len(keep)}/{mat.shape[0]} labelled, genes={mat.shape[1]}")

    if not rows:
        raise SystemExit("no labelled samples")
    meta = pd.DataFrame(rows)
    common = None
    for gse in meta["study"].unique():
        g = set(frames[gse].columns)
        common = g if common is None else (common & g)
    common = sorted(common or [])
    if len(common) < 1000:
        raise SystemExit(
            f"only {len(common)} genes shared across the Solyc-keyed studies; "
            "the id spaces probably do not line up"
        )
    X = np.vstack([frames[g].loc[meta.loc[meta.study == g, "sample"]]
                   .reindex(columns=common).to_numpy(dtype=np.float64)
                   for g in meta["study"].unique()])
    X = np.nan_to_num(X, nan=0.0)
    keep = X.std(axis=0) > 0
    X, common = X[:, keep], [c for c, k in zip(common, keep) if k]
    return Cohort(X, meta[["sample", "study", "label"]].reset_index(drop=True),
                  len(common), list(meta["study"].unique()))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=str(REPO_ROOT / "tmp" / "geo_suppl"))
    ap.add_argument("--label-col", default="tissue")
    ap.add_argument("--classifier", default="logreg")
    ap.add_argument("--folds", type=int, default=3)
    ap.add_argument("--out", default=str(INBOX / "real_expanded_loso.csv"))
    args = ap.parse_args()

    print(f"label column: {args.label_col} (from data/canonical/tomato_samples_clean.csv)")
    coh = build(Path(args.root), args.label_col)
    classes = sorted(coh.meta["label"].unique())
    n_studies = coh.meta["study"].nunique()
    print(f"\ncohort: {len(coh.meta)} samples x {coh.n_genes} genes, "
          f"{n_studies} studies, {len(classes)} classes")
    print("per-study composition:")
    for s in coh.studies:
        vc = coh.meta.loc[coh.meta.study == s, "label"].value_counts()
        print(f"  {s}: " + ", ".join(f"{k}={v}" for k, v in vc.items()))

    valid = [s for s in coh.studies
             if len(set(coh.meta.loc[coh.meta.study != s, "label"])) >= 2]
    print(f"\nstudies scorable under LOSO: {len(valid)}/{n_studies}")

    rows = []
    for group, methods in (("A_single_sample", GROUP_A), ("B_cross_study", GROUP_B)):
        for name, factory in methods.items():
            res = evaluate_method(factory, coh, group=group, n_splits=args.folds,
                                  seed=2026, classifier=args.classifier)
            d = res.summary()
            d.update({"cohort": args.label_col, "classifier": args.classifier,
                      "n_samples": len(coh.meta), "n_genes": coh.n_genes,
                      "n_studies": int(n_studies), "n_classes": len(classes),
                      "studies_scorable": len(valid)})
            rows.append(d)
            print(f"  {name:16s} inflated={d.get('f1_inflated_mean')} "
                  f"loso={d.get('f1_loso_mean')} (folds={d.get('n_folds_loso')})")

    df = pd.DataFrame(rows)
    out = Path(args.out)
    df.to_csv(out, index=False)
    # NOTE: `studies_scorable` counts studies with >=2 training classes. The
    # number that actually matters is the TEST-side fold count: in this cohort
    # only one study has >=2 classes in its held-out set, so most LOSO folds are
    # marked unscorable by evaluate.py's guard. Record it so nobody reads the
    # mean as a 6-fold result (see REPORT_T07a_REAL_GEO.md 3.4).
    folds_by_method = {r["method"]: r.get("n_folds_loso") for r in rows}
    summary = {"label_col": args.label_col, "n_samples": len(coh.meta),
               "n_genes": coh.n_genes, "n_studies": int(n_studies),
               "classes": classes, "studies_scorable": len(valid),
               "loso_folds_per_method": folds_by_method,
               "caveat": ("test-side single-class guard leaves very few scorable "
                          "folds; do NOT read these means as a multi-fold result"),
               "csv": out.name}
    (INBOX / "real_expanded_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
