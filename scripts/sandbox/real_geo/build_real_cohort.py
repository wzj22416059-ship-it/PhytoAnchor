#!/usr/bin/env python
"""T07a.2 -- turn fetched GEO per-sample tables into one labelled matrix.

The eight tomato series that publish expression data use **eight different
layouts**. This module normalises them:

* detect the delimiter (tab / semicolon / comma) and the gene-id column;
* pull a ``SolycNNgNNNNNN`` token out of whatever ID the study used
  (Solyc directly, or ``GeneID:...,Genbank:...`` which has no Solyc and is
  therefore kept in a separate namespace rather than silently mis-joined);
* tag the measurement units from the filename (counts / CPM / FPKM / TPM, log2);
* stack samples into ``genes x samples`` and report what was assembled.

It deliberately does **not** invent labels. A sample only gets a tissue or
cultivar label if the manifest names it; otherwise it is left unlabelled and the
LOSO benchmark is skipped for that series, with the reason recorded.

CLI
---
    python scripts/sandbox/real_geo/build_real_cohort.py
    python scripts/sandbox/real_geo/build_real_cohort.py --root tmp/geo_suppl
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

SOLYC_RE = re.compile(r"(Solyc\d{2}g\d{6})", re.I)
ENTREZ_RE = re.compile(r"GeneID:(\d+)")
UNIT_PATTERNS = [
    ("log2_cpm", re.compile(r"log2.*cpm|cpm.*log2", re.I)),
    ("cpm", re.compile(r"cpm", re.I)),
    ("tpm", re.compile(r"tpm", re.I)),
    ("fpkm", re.compile(r"fpkm", re.I)),
    ("rpkm", re.compile(r"rpkm", re.I)),
    ("counts", re.compile(r"count|hit", re.I)),
]


def detect_units(filename: str) -> str:
    for name, pat in UNIT_PATTERNS:
        if pat.search(filename):
            return name
    return "unknown"


def split_row(line: str) -> list[str]:
    for delim in ("\t", ";", ","):
        if delim in line:
            return [c.strip().strip('"') for c in line.split(delim)]
    return line.split()


def parse_sample_table(path: Path) -> tuple[pd.Series, str]:
    """Return (gene_id -> value, id_namespace) for one per-sample table.

    Handles the two layouts seen in practice::

        Gene_ID <tab> sample_id          (GSE106337, Entrez/GenBank ids)
        geneID;counts                    (GSE109672, Solyc ids)
        gene_id <tab> value              (generic fallback)
    """
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        # featureCounts/HTSeq prepend '#' program banners before the real header
        lines = [ln.rstrip("\n") for ln in fh if ln.strip() and not ln.startswith("#")]
    if not lines:
        raise ValueError("empty table (only comments)")

    header = split_row(lines[0])
    # find the first column whose body is mostly numeric -> the value column
    body = [split_row(ln) for ln in lines[1: min(len(lines), 400)]]
    ncol = len(header)
    numeric_frac = []
    for c in range(ncol):
        vals = [r[c] for r in body if len(r) > c]
        ok = 0
        for v in vals:
            try:
                float(v)
                ok += 1
            except ValueError:
                pass
        numeric_frac.append(ok / max(1, len(vals)))

    id_col = next((c for c in range(ncol) if numeric_frac[c] < 0.5), 0)
    val_col = next((c for c in range(ncol) if numeric_frac[c] > 0.9 and c != id_col), None)
    if val_col is None:
        raise ValueError(f"no numeric column found; header={header[:5]}")

    ids, vals, ns = [], [], "unknown"
    for ln in lines[1:]:
        r = split_row(ln)
        if len(r) <= max(id_col, val_col):
            continue
        raw = r[id_col]
        m = SOLYC_RE.search(raw)
        if m:
            ids.append(m.group(1).lower().replace("solyc", "Solyc"))
            ns = "solyc" if ns == "unknown" else ns
        else:
            me = ENTREZ_RE.search(raw)
            if me:
                ids.append(f"entrez:{me.group(1)}")
                ns = "entrez" if ns == "unknown" else ns
            else:
                ids.append(raw)
                ns = "raw" if ns == "unknown" else ns
        try:
            vals.append(float(r[val_col]))
        except ValueError:
            vals.append(np.nan)

    s = pd.Series(vals, index=ids, name=path.name)
    s = s[~s.index.duplicated(keep="first")]
    return s, ns


def series_tables(series_dir: Path) -> list[Path]:
    files = []
    for p in sorted(series_dir.glob("*")):
        if not p.is_file() or p.stat().st_size == 0:
            continue
        if "series_matrix" in p.name.lower():
            continue
        if p.name.lower().endswith((".tar", ".part")):
            continue
        files.append(p)
    return files


def build_series(series_dir: Path) -> dict:
    tables = series_tables(series_dir)
    cols, namespaces, units, failures = {}, set(), set(), []
    for p in tables:
        try:
            s, ns = parse_sample_table(p)
        except Exception as exc:  # noqa: BLE001
            failures.append(f"{p.name}: {type(exc).__name__}")
            continue
        col = s.name
        cols[col] = s
        namespaces.add(ns)
        units.add(detect_units(p.name))
    if not cols:
        return {"gse": series_dir.name, "n_samples": 0, "n_genes": 0,
                "id_space": "", "units": "", "status": "no-parsable-tables",
                "failures": ";".join(failures[:4])}
    mat = pd.DataFrame(cols).T          # samples x genes
    return {
        "gse": series_dir.name,
        "n_samples": int(mat.shape[0]),
        "n_genes": int(mat.shape[1]),
        "id_space": "+".join(sorted(namespaces)),
        "units": "+".join(sorted(units)),
        "status": "ok",
        "failures": ";".join(failures[:4]),
        "matrix": mat,
    }


def load_labels() -> pd.DataFrame:
    """sample_id -> (study, tissue, cultivar) from the curated manifests."""
    want = {
        "data/manifests/tomato_task2_tissue_v1.csv": ("tissue_v2", "canonical_cultivar"),
        "data/manifests/tomato_task4_cultivar_leaf_v1.csv": ("tissue_v2", "canonical_cultivar"),
    }
    frames = []
    for rel, (tissue_col, cv_col) in want.items():
        p = REPO_ROOT / rel
        if not p.exists():
            continue
        d = pd.read_csv(p, low_memory=False)
        frames.append(pd.DataFrame({
            "gsm": d["gsm"].astype(str),
            "study": d["gse"].astype(str),
            "tissue": d.get(tissue_col, pd.Series([None] * len(d))).astype(object),
            "cultivar": d.get(cv_col, pd.Series([None] * len(d))).astype(object),
        }))
    return pd.concat(frames).drop_duplicates("gsm") if frames else pd.DataFrame(
        columns=["gsm", "study", "tissue", "cultivar"])


def sample_id_from_filename(name: str) -> str | None:
    m = re.match(r"(GSM\d+)", name)
    return m.group(1) if m else None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=str(REPO_ROOT / "tmp" / "geo_suppl"))
    ap.add_argument("--out-dir", default=str(REPO_ROOT / "tasks" / "inbox" / "T07a_real_geo_expr"))
    ap.add_argument("--min-genes", type=int, default=5000)
    ap.add_argument("--min-studies", type=int, default=2)
    args = ap.parse_args()

    root = Path(args.root)
    if not root.exists():
        raise SystemExit(f"no fetched data at {root}; run fetch_geo_tomato_matrices.py first")

    labels = load_labels()
    label_of = {r.gsm: r for r in labels.itertuples()} if len(labels) else {}

    rows, built = [], {}
    for sd in sorted(p for p in root.iterdir() if p.is_dir()):
        rec = build_series(sd)
        mat = rec.pop("matrix", None)

        # attach labels where we have them
        if mat is not None:
            sids = {c: sample_id_from_filename(c) for c in mat.index}
            lbl = [label_of.get(sids[c]).tissue if sids[c] in label_of else None
                   for c in mat.index]
            cvl = [label_of.get(sids[c]).cultivar if sids[c] in label_of else None
                   for c in mat.index]
            rec["n_labelled_tissue"] = int(sum(x is not None and x == x for x in lbl))
            rec["n_labelled_cultivar"] = int(sum(x is not None and x == x for x in cvl))
            rec["tissues"] = ";".join(sorted({str(x) for x in lbl if x is not None and x == x}))
            rec["cultivars"] = ";".join(sorted({str(x) for x in cvl if x is not None and x == x}))
            rec["_matrix"] = mat
        rows.append(rec)
        built[sd.name] = rec

    summary = pd.DataFrame([{k: v for k, v in r.items() if not k.startswith("_")} for r in rows])
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    summary.to_csv(out_dir / "geo_series_parsed.csv", index=False)

    ok = summary[summary["status"] == "ok"]
    print(f"parsed {len(ok)}/{len(summary)} extracted series")
    if len(ok):
        print(ok[["gse", "n_samples", "n_genes", "id_space", "units",
                  "n_labelled_tissue", "n_labelled_cultivar"]].to_string(index=False))

    # ---- can we assemble a cross-study cohort?
    solyc = summary[(summary["status"] == "ok") & (summary["id_space"] == "solyc")]
    print(f"\nseries with Solyc IDs: {len(solyc)} / {len(ok)}")
    for space in summary.loc[summary["status"] == "ok", "id_space"].unique():
        n = int((summary["id_space"] == space).sum())
        print(f"  id_space={space:8s} series={n}")

    verdict = {
        "n_extracted_series": int(len(summary)),
        "n_parsed_ok": int(len(ok)),
        "n_solyc_series": int(len(solyc)),
        "min_studies_required": args.min_studies,
        "loso_possible": bool(len(solyc) >= args.min_studies),
    }
    if verdict["loso_possible"]:
        common = None
        for r in solyc.itertuples():
            idx = set(built[r.gse]["_matrix"].columns)
            common = idx if common is None else (common & idx)
        verdict["common_genes"] = len(common or [])
        verdict["loso_possible"] = bool(verdict["common_genes"] >= args.min_genes)
        print(f"\ncommon Solyc genes across Solyc series: {verdict['common_genes']}")
    (out_dir / "assembly_verdict.json").write_text(
        json.dumps(verdict, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nwrote {out_dir/'geo_series_parsed.csv'}")
    print(f"wrote {out_dir/'assembly_verdict.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
