#!/usr/bin/env python
"""T07b.1 -- pick the 12-sample local mini-pilot cohort.

Constraints from ``tasks/outbox/T07a_real_geo_expr_and_wsl_minipilot.md``:

* 12 samples, ideally < 0.8 GB of compressed SRA each, ~6-10 GB total;
* must include the leaf bridge study ``GSE206365`` with **both M82 and
  Moneymaker**, plus ``GSE64087`` (Ailsa Craig) and ``GSE56610`` (flower + leaf).

Selection strategy: take the forced inclusions at their smallest available run,
then fill the remainder with the smallest runs that come from *distinct* studies,
so a 12-sample pilot still spans as many technical contexts as possible.

CLI
---
    python scripts/sandbox/wsl_minipilot/select_minipilot_samples.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

MANIFEST = REPO_ROOT / "data" / "manifests" / "tomato_pilot_284_srr_resolved.csv"
OUT_DIR = REPO_ROOT / "tasks" / "inbox" / "T07b_minipilot"


def load() -> pd.DataFrame:
    d = pd.read_csv(MANIFEST)
    d["gse"] = d["gse"].astype(str)
    keep = d["run_accession"].notna() & d["sra_gb_est"].fillna(0).gt(0)
    d = d[keep].copy()
    d["sra_gb_est"] = d["sra_gb_est"].astype(float)
    d["fastq_gb"] = pd.to_numeric(d["fastq_gb"], errors="coerce")
    return d.sort_values("sra_gb_est")


def pick(d: pd.DataFrame, n: int = 12) -> pd.DataFrame:
    chosen: list[pd.Series] = []
    used_gsm: set[str] = set()
    used_study_count: dict[str, int] = {}

    def take(row: pd.Series, why: str) -> None:
        r = row.copy()
        r["why"] = why
        chosen.append(r)
        used_gsm.add(str(r["gsm"]))
        used_study_count[r["gse"]] = used_study_count.get(r["gse"], 0) + 1

    # --- forced: GSE206365 M82 + Moneymaker (the only multi-cultivar anchor)
    for cultivar, tag in (("M82", "GSE206365 M82 anchor"),
                          ("Moneymaker", "GSE206365 Moneymaker anchor")):
        sub = d[(d.gse == "GSE206365") & (d.canonical_cultivar.astype(str) == cultivar)]
        if len(sub):
            take(sub.iloc[0], tag)
        else:
            print(f"  WARN: no {cultivar} run in GSE206365")

    # --- forced: GSE64087 (Ailsa Craig)
    sub = d[d.gse == "GSE64087"]
    if len(sub):
        take(sub.iloc[0], "GSE64087 Ailsa Craig cross-study")

    # --- forced: GSE56610 flower + leaf
    sub = d[d.gse == "GSE56610"]
    for tissue in ("flower/anther", "leaf", "flower", "fruit"):
        cand = sub[sub.tissue_v2.astype(str) == tissue]
        if len(cand):
            take(cand.iloc[0], f"GSE56610 {tissue}")
    if len(sub) and not any(str(r["gse"]) == "GSE56610" for r in chosen):
        take(sub.iloc[0], "GSE56610 fallback")

    # --- fill: smallest first, at most 2 per study, distinct studies preferred
    for _, row in d.iterrows():
        if len(chosen) >= n:
            break
        if str(row["gsm"]) in used_gsm:
            continue
        g = row["gse"]
        if used_study_count.get(g, 0) >= 2:
            continue
        take(row, "smallest-diverse-fill")

    return pd.DataFrame(chosen).sort_values("sra_gb_est").reset_index(drop=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-n", type=int, default=12)
    ap.add_argument("--out", default=str(OUT_DIR / "minipilot_12_samples.csv"))
    args = ap.parse_args()

    d = load()
    print(f"eligible runs (size known): {len(d)}")
    sel = pick(d, args.n)

    cols = ["gsm", "gse", "tissue_v2", "canonical_cultivar", "run_accession",
            "study_accession", "library_layout", "instrument_model",
            "sra_gb_est", "fastq_gb", "s3_odp_uri", "why"]
    cols = [c for c in cols if c in sel.columns]
    sel = sel[cols]

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    sel.to_csv(out, index=False)

    print(f"\nselected {len(sel)} runs across {sel.gse.nunique()} studies")
    print(sel[["gsm", "gse", "tissue_v2", "canonical_cultivar", "run_accession",
               "sra_gb_est", "fastq_gb"]].to_string(index=False))
    print(f"\ntotal SRA  : {sel.sra_gb_est.sum():.2f} GB")
    print(f"total FASTQ: {sel.fastq_gb.fillna(0).sum():.2f} GB  (uncompressed estimate)")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
