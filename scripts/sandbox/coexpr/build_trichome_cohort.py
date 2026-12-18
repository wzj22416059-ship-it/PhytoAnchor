#!/usr/bin/env python
"""T17 Subtask 3 -- curate the trichome / IL-BIL / pericarp-ripening cohort manifest.

What the PI wants: the next AWS expansion should cover (a) trichome/glandular
epidermis, (b) M82 x S. pennellii LA0716 introgression lines (IL/BIL), and
(c) fruit pericarp ripening series.

Findings that shaped this script (both reported honestly in the T17 report):

* ``data/canonical/tomato_samples_clean.csv`` has 3,206 non-EXCLUDE rows
  (3,099 unique GSM after dedupe) and contains **zero** IL / BIL / S. pennellii /
  LA0716 samples.  It does contain 357 samples that mention ``M82`` -- M82 is
  the recurrent parent cultivar, not an introgression line.
* Real IL/BIL material lives in the DAT01 M82/LA0716/IL-BIL metadata table
  (``IL_BIL_other_donor_or_background_runs.csv`` / ``M82_LA0716_RNAseq_runs.csv``,
  859 unique GSM across 7 GSE).  Those rows are appended with
  ``source=DAT01_metadata`` so the distinction is explicit.

The manifest keeps all matches and flags ``already_in_pilot260`` rather than
silently dropping pilot samples; the expansion set is the
``already_in_pilot260 == False`` subset (counts in the report/summary).

CLI
---
    python scripts/sandbox/coexpr/build_trichome_cohort.py
"""

from __future__ import annotations

import json
import os
import re
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
CANON = REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
QC = REPO_ROOT / "data" / "pilot_260" / "tomato_full_qc_fingerprints.csv"
OUT = REPO_ROOT / "data" / "manifests" / "tomato_trichome_il_coexpr_v1.csv"
SUMMARY = REPO_ROOT / "tasks" / "inbox" / "T17_coexpr_m4_and_cohort" / "cohort_manifest_summary.json"

#: DAT01 metadata is external to this clone.  Point to it with the environment
#: variable PHYTOANCHOR_DAT01_DIR; the fallback is the repository-relative
#: tasks/inbox/DAT01_m82_la0716_rnaseq_metadata import path.
DAT01_DIR = Path(os.environ.get(
    "PHYTOANCHOR_DAT01_DIR",
    REPO_ROOT / "tasks" / "inbox" / "DAT01_m82_la0716_rnaseq_metadata"))

TXT_COLS = ["title", "source", "chars", "tissue_raw", "tissue_v2",
            "label", "treatment", "stage"]

TRICHOME_PATTERNS = {
    "trichome": r"trichome",
    "glandular": r"glandular",
    "acylsugar": r"acyl.?sugar",
    "epidermis": r"epiderm",
}
PERICARP_PATTERNS = {
    "pericarp": r"pericarp",
    "breaker": r"breaker",
    "turning": r"turning",
    "red_ripe": r"red ripe",
    "mature_green": r"mature green",
    "ripening": r"ripening",
}
IL_STRICT_PATTERNS = {
    "IL": r"\bil\b",
    "BIL": r"\bbil\b",
    "pennellii": r"pennellii",
    "LA0716": r"la0716",
}

TISSUE_MAP = {
    "Skin fruit tissue": "fruit",
    "Pericarp": "fruit",
    "fruit": "fruit",
    "Root": "root",
    "Roots": "root",
    "root": "root",
    "leaf": "leaf",
    "Leaf": "leaf",
    "young seedlings aerial tissue": "whole_plant/seedling",
    "aerial part": "whole_plant/seedling",
}


def matched_names(text: pd.Series, patterns: dict[str, str]) -> pd.Series:
    out = []
    for t in text:
        hits = [name for name, pat in patterns.items() if re.search(pat, t)]
        out.append(";".join(hits))
    return pd.Series(out, index=text.index)


def main() -> int:
    canon = pd.read_csv(CANON, low_memory=False)
    qc = pd.read_csv(QC)
    pilot = set(qc["gsm"].astype(str))
    clean = canon[canon["qc_status"] != "EXCLUDE"].drop_duplicates("gsm").copy()
    clean["gsm"] = clean["gsm"].astype(str)
    text = (clean[TXT_COLS].fillna("").astype(str).agg(" ".join, axis=1)).str.lower()

    rows = []

    def add_rows(mask: pd.Series, category: str, matched: pd.Series,
                 source: str = "canonical", sub_basis: str = "") -> None:
        sub = clean[mask]
        for (_, r), mt in zip(sub.iterrows(), matched[mask].tolist()):
            rows.append({
                "gsm": r["gsm"],
                "gse": r["gse"],
                "tissue_v2": r.get("tissue_v2"),
                "canonical_cultivar": r.get("canonical_cultivar"),
                "category": category,
                "already_in_pilot260": bool(r["gsm"] in pilot),
                "source": source,
                "match_basis": (mt + (f"|{sub_basis}" if sub_basis else "")),
                "line_name": "",
                "line_class": "",
            })

    # ---- canonical trichome / glandular / epidermis ----
    tr = matched_names(text, TRICHOME_PATTERNS)
    add_rows(tr != "", "trichome", tr)

    # ---- canonical pericarp / ripening ----
    pe = matched_names(text, PERICARP_PATTERNS)
    add_rows(pe != "", "pericarp_ripening", pe)

    # ---- canonical strict IL/BIL/pennellii/LA0716 ----
    ils = matched_names(text, IL_STRICT_PATTERNS)
    add_rows(ils != "", "il_bil", ils, sub_basis="strict_IL_BIL_keyword")

    # ---- canonical M82 keyword (parent cultivar, not an IL line) ----
    is_m82 = text.str.contains(r"m82", regex=True)
    m82_names = pd.Series(["M82"] * len(clean), index=clean.index)
    add_rows(is_m82, "il_bil", m82_names, sub_basis="M82_parent_cultivar_only")

    # ---- DAT01 real IL/BIL lines ----
    dat01_used = False
    dat01 = DAT01_DIR / "M82_LA0716_RNAseq_runs.csv"
    if dat01.exists():
        big = pd.read_csv(dat01, dtype=str, low_memory=False)
        il = big[big["material_class"].isin(["IL", "BIL"])].dropna(
            subset=["gsm", "gse"]).copy()
        if len(il):
            dat01_used = True
            il["gsm"] = il["gsm"].astype(str)

            def mode_tissue(s: pd.Series) -> str:
                vals = s.dropna().astype(str).str.strip()
                vals = vals[vals != ""]
                if not len(vals):
                    return ""
                return str(vals.value_counts().idxmax())

            grp = il.groupby("gsm").agg(
                gse=("gse", "first"),
                il_name=("il_name", "first"),
                material_class=("material_class", "first"),
                tissue_text=("tissue_text", mode_tissue),
            ).reset_index()
            for _, r in grp.iterrows():
                tissue = TISSUE_MAP.get(str(r["tissue_text"]).strip(), "other/unknown")
                rows.append({
                    "gsm": r["gsm"],
                    "gse": r["gse"],
                    "tissue_v2": tissue,
                    "canonical_cultivar": "M82 x S. pennellii LA0716",
                    "category": "il_bil",
                    "already_in_pilot260": bool(r["gsm"] in pilot),
                    "source": "DAT01_metadata",
                    "match_basis": f"{r['material_class']} line ({r['il_name']})",
                    "line_name": r["il_name"],
                    "line_class": r["material_class"],
                })

    man = pd.DataFrame(rows)
    # canonical rows may carry NaN canonical_cultivar; make blank for readability
    man["canonical_cultivar"] = man["canonical_cultivar"].fillna("")
    man["tissue_v2"] = man["tissue_v2"].fillna("other/unknown")
    man = man.drop_duplicates(subset=["gsm", "category"])
    cols = ["gsm", "gse", "tissue_v2", "canonical_cultivar", "category",
            "already_in_pilot260", "source", "match_basis", "line_name",
            "line_class"]
    man = man[cols].sort_values(["category", "gse", "gsm"], kind="stable")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    man.to_csv(OUT, index=False, encoding="utf-8-sig")

    # ---- summary ----
    def summ(df: pd.DataFrame) -> dict:
        return {
            "n_samples": int(len(df)),
            "n_studies": int(df["gse"].nunique()),
            "n_new_not_in_pilot": int((~df["already_in_pilot260"]).sum()),
            "n_studies_new": int(df[~df["already_in_pilot260"]]["gse"].nunique()),
            "studies": sorted(df["gse"].dropna().astype(str).unique().tolist()),
        }

    summary = {
        "manifest": str(OUT.relative_to(REPO_ROOT)),
        "canonical_rows_total": int(len(canon)),
        "canonical_clean_rows_qc_ne_exclude": int((canon["qc_status"] != "EXCLUDE").sum()),
        "canonical_clean_unique_gsm": int(len(clean)),
        "pilot260_n": int(len(pilot)),
        "by_category": {c: summ(man[man["category"] == c])
                        for c in ["trichome", "il_bil", "pericarp_ripening"]},
        "by_source": {s: summ(man[man["source"] == s])
                      for s in man["source"].unique()},
        "il_bil_breakdown": {
            "canonical_strict_IL_BIL_pennellii_LA0716": int(
                (man["match_basis"].str.contains("strict_IL_BIL_keyword")).sum()),
            "canonical_M82_parent_only": int(
                (man["match_basis"] == "M82|M82_parent_cultivar_only").sum()),
            "DAT01_true_IL_BIL": int((man["source"] == "DAT01_metadata").sum()),
        },
        "dat01_used": bool(dat01_used),
        "dat01_path": str(dat01),
        "note": ("canonical has zero IL/BIL/S. pennellii/LA0716 samples; the "
                 "IL/BIL rows come from the DAT01 metadata table and are flagged "
                 "source=DAT01_metadata. M82 keyword hits are the recurrent "
                 "parent cultivar, flagged match_basis ...M82_parent_cultivar_only."),
    }
    SUMMARY.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
                       encoding="utf-8")
    print(f"wrote {OUT}  rows={len(man)}")
    print(json.dumps(summary["by_category"], indent=1))
    print("il_bil_breakdown:", summary["il_bil_breakdown"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
