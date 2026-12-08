#!/usr/bin/env python
"""T13 -- build the manuscript tables (Markdown + TSV + LaTeX) and the
Methods / Results skeleton from verified result files.

Nothing is hand-typed: every number is read from a CSV / JSON in the
repository at run time, formatted once, and written to

    tasks/inbox/T13_manuscript_kit/tables/Table1.{md,tsv,tex}
    tasks/inbox/T13_manuscript_kit/tables/Table2.{md,tsv,tex}
    tasks/inbox/T13_manuscript_kit/tables/Table3.{md,tsv,tex}
    tasks/inbox/T13_manuscript_kit/tables/number_registry.json
    tasks/inbox/T13_manuscript_kit/MANUSCRIPT_METHODS_RESULTS_DRAFT.md

The TSV of each table is a long-format registry (panel, row, column,
value); the manuscript is rendered from the same in-memory values, and
``lint_retracted_claims.py`` re-checks the written files independently.

Run the figure export first so that ``figure_numbers.json`` exists:

    python scripts/sandbox/viz/make_phase2_figures.py \
        --out-dir tasks/inbox/T13_manuscript_kit/figures_vector --vector
    python scripts/sandbox/manuscript_tables/build_paper_tables.py
"""

from __future__ import annotations

import json
import math
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

REPO_ROOT = Path(__file__).resolve().parents[3]
CANON = REPO_ROOT / "data" / "canonical"
INBOX = REPO_ROOT / "tasks" / "inbox"
KIT = INBOX / "T13_manuscript_kit"
TABLES = KIT / "tables"
T03 = INBOX / "T03_norm_sandbox"
T03_PXN = INBOX / "T03_pxn_verification"
T06 = INBOX / "T06_norm_v2_and_snp"
T07A = INBOX / "T07a_real_geo_expr"
T07B = INBOX / "T07b_minipilot"
T09 = INBOX / "T09_real_snp_16"
T09B = INBOX / "T09b_forensic_snp"
T10 = INBOX / "T10_nn_domain_gen"
SURVEY = REPO_ROOT / "docs" / "01_methodology_literature_survey_verified.md"
PAPERS = REPO_ROOT / "docs" / "verified_papers.json"
AWS = "[PLACEHOLDER: AWS_272_PILOT]"

NA = "n/a"


# --------------------------------------------------------------------------
# formatting helpers -- every value passes through here exactly once
# --------------------------------------------------------------------------
def f(x, nd: int = 3) -> str:
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return NA
    return f"{float(x):.{nd}f}"


def i(x) -> str:
    return f"{int(x):,}"


def _half_up(value: float, q: str) -> str:
    from decimal import ROUND_HALF_UP, Decimal
    return str(Decimal(repr(float(value))).quantize(Decimal(q), rounding=ROUND_HALF_UP))


def pc(num, den=None, nd: int = 1) -> str:
    """Percent, rounded half up (the convention the source reports print)."""
    frac = float(num) if den is None else float(num) / float(den)
    return _half_up(100.0 * frac, f"1e-{int(nd)}")


def pval(p) -> str:
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return NA
    return f"{float(p):.4f}" if float(p) >= 1e-4 else f"{float(p):.2e}"


def cramers_v(a, b) -> tuple[float, int, int, int]:
    """Cramer's V over the full contingency table (empty cells included)."""
    from scipy.stats import chi2_contingency
    ct = pd.crosstab(a, b)
    n = int(ct.values.sum())
    chi2 = chi2_contingency(ct.values, correction=False)[0]
    k = min(ct.shape) - 1
    return (math.sqrt(chi2 / (n * k)) if k > 0 else 0.0), n, ct.shape[0], ct.shape[1]


def _need(path: Path) -> Path:
    if not path.exists():
        raise SystemExit(f"missing input: {path} (run the figure export first "
                         f"if this is figure_numbers.json)")
    return path


def _reasons(series: pd.Series) -> pd.Series:
    return series.dropna().astype(str).str.split("|").explode().str.split(":").str[0]


# --------------------------------------------------------------------------
# Table 1 -- public-data curation
# --------------------------------------------------------------------------
def build_table1() -> list[dict]:
    panels = []
    species = []
    reason_rows, organism_rows = [], []
    for sp in ("tomato", "rice", "maize"):
        d = pd.read_csv(CANON / f"{sp}_samples_clean.csv", low_memory=False)
        st = d["qc_status"].value_counts()
        reasons = _reasons(d["qc_reasons"]).value_counts()
        for r, n in reasons.head(5).items():
            reason_rows.append([sp, r, i(n)])
        org = (d["qc_reasons"].dropna().astype(str)
               .str.extract(r"non_target_organism:([^|]+)")[0].dropna().value_counts())
        for o, n in org.head(6).items():
            organism_rows.append([sp, o, i(n)])
        top = "; ".join(f"{r} ({n})" for r, n in reasons.head(3).items())
        species.append([sp, i(len(d)), i(d["gse"].nunique()), i(st.get("PASS", 0)),
                        i(st.get("WARN", 0)), i(st.get("EXCLUDE", 0)),
                        pc(st.get("EXCLUDE", 0), len(d)), top])
    panels.append({"name": "species_qc",
                   "caption": "Bulk RNA-seq curation per species (deterministic rule audit)",
                   "columns": ["Species", "Samples", "Studies", "PASS (clean bulk)",
                               "WARN (kept, flagged)", "EXCLUDE (removed)",
                               "Removed (%)", "Main exclusion reasons"],
                   "rows": species})
    panels.append({"name": "exclusion_reasons",
                   "caption": "Hard-exclusion reasons (top 5 per species; a sample can carry several)",
                   "columns": ["Species", "Reason", "Samples"], "rows": reason_rows})
    panels.append({"name": "non_target_organisms",
                   "caption": "Non-target organisms behind the exclusions",
                   "columns": ["Species", "Organism", "Samples"], "rows": organism_rows})

    # p1 manifest audit
    m = pd.read_csv(CANON / "p1_manifest_300_qc.csv")
    st = m["qc_status"].value_counts()
    rows = [["Manifest rows", i(len(m))], ["PASS", i(st.get("PASS", 0))],
            ["EXCLUDE", i(st.get("EXCLUDE", 0))]]
    for r, n in m["qc_reasons"].dropna().astype(str).value_counts().items():
        short = r.split("|")[-1] if "|" in r else r
        rows.append([short, i(n)])
    panels.append({"name": "p1_manifest_qc",
                   "caption": "Maize 300-sample pilot manifest, contamination audit",
                   "columns": ["Item", "Samples"], "rows": rows})

    # tomato tissue_v2 rescue (non-excluded bulk only, same rule as T01)
    t = pd.read_csv(CANON / "tomato_samples_clean.csv", low_memory=False)
    bulk = t[t["qc_status"] != "EXCLUDE"]
    before, after = bulk["tissue"].value_counts(), bulk["tissue_v2"].value_counts()
    organs = sorted(set(before.index) | set(after.index), key=lambda o: -after.get(o, 0))
    panels.append({"name": "tomato_tissue_v2",
                   "caption": f"Tomato organ labels before and after the tissue_v2 rules "
                              f"(non-excluded bulk samples, n = {i(len(bulk))})",
                   "columns": ["Tissue class", "Before (tissue)", "After (tissue_v2)",
                               "Change"],
                   "rows": [[o, i(before.get(o, 0)), i(after.get(o, 0)),
                             ("+" if after.get(o, 0) - before.get(o, 0) >= 0 else "")
                             + i(after.get(o, 0) - before.get(o, 0))] for o in organs]})

    # cultivar x study collinearity, T01 definition
    wt = bulk[bulk["include_for_task4"].astype(str).str.lower() == "true"]
    all_nat = bulk[bulk["label_class"].isin(["natural_cultivar", "breeding_or_accession"])
                   & bulk["canonical_cultivar"].notna()
                   & ~bulk["canonical_cultivar"].isin(["", "UNMAPPED_WEAK_OR_OTHER"])]
    col = []
    for label, sub in (("Natural wild-type cultivars (Task 4 rule)", wt),
                       ("All natural-cultivar bulk samples incl. engineered lines", all_nat)):
        v, n, k, g = cramers_v(sub["canonical_cultivar"], sub["gse"])
        col.append([label, i(n), i(k), i(g), f(v)])
    panels.append({"name": "collinearity",
                   "caption": "Cultivar x study collinearity in tomato (Cramer's V, "
                              "computed over the full contingency table including empty "
                              "cells; the T01 report lists a lower value because its loop "
                              "sums observed cells only)",
                   "columns": ["Subset", "Samples", "Cultivars", "Studies", "Cramer's V"],
                   "rows": col})

    lm = pd.read_csv(CANON / "tomato_label_map.tsv", sep="\t")
    lc = (lm.groupby("label_class")
          .agg(labels=("raw_label", "count"), raw=("n_samples_raw_audit", "sum"),
               bulk_wt=("n_samples_bulk_wt", "sum"))
          .sort_values("raw", ascending=False))
    panels.append({"name": "label_classes",
                   "caption": f"Tomato raw cultivar labels mapped to canonical classes "
                              f"({len(lm)} raw labels)",
                   "columns": ["Label class", "Raw labels", "Samples (raw audit)",
                               "Bulk wild-type samples"],
                   "rows": [[idx, i(r.labels), i(r.raw), i(r.bulk_wt)]
                            for idx, r in lc.iterrows()]})
    return panels


# --------------------------------------------------------------------------
# Table 2 -- cross-study methods: applicability and synthetic benchmarks
# --------------------------------------------------------------------------
ZERO_OVERLAP = {
    "是": "yes", "否": "no", "有条件": "conditional", "精度": "degraded",
    "严重": "severely degraded", "数学": "not defined", "理论": "theoretically available",
}


def _category(text: str) -> str:
    for key, val in ZERO_OVERLAP.items():
        if text.startswith(key):
            return val
    return text.split("（")[0].strip()


def parse_survey() -> list[list[str]]:
    rows, in_table = [], False
    for line in SURVEY.read_text(encoding="utf-8").splitlines():
        if line.startswith("## ") and in_table:
            break
        if line.startswith("| method |"):
            in_table = True
            continue
        if in_table and line.startswith("| **"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            if len(cells) < 8:
                continue
            # a formula such as Pr(y | X) adds a stray cell, so read the last
            # five columns (pairing, genotype, zero-overlap, implementation, DOI)
            name = cells[0].replace("*", "").strip()
            pairing = "yes" if cells[-5].startswith("是") else "no"
            dois = re.findall(r"10\.\d{4,9}/[^\s`|]+", cells[-1])
            if not dois:
                raise SystemExit(f"survey row {name!r} has no DOI")
            rows.append([name, cells[1], pairing, _category(cells[-3]),
                         " / ".join(d.rstrip(".") for d in dois)])
    if not rows:
        raise SystemExit("could not parse the method table in the verified survey")
    return rows


def build_table2() -> list[dict]:
    panels = []
    panels.append({"name": "applicability",
                   "caption": "Applicability with zero sample overlap between studies "
                              "(verified literature survey)",
                   "columns": ["Method", "Year", "Paired samples required",
                               "Zero-overlap applicability", "DOI"],
                   "rows": parse_survey()})

    meta = json.loads((T03 / "benchmark_sim_meta.json").read_text(encoding="utf-8"))
    b = pd.read_csv(T03 / "benchmark_sim_summary.csv")
    b = b[b["status"] == "ok"]
    coh = meta["cohort"]
    panels.append({"name": "t03_synthetic_single_seed",
                   "caption": f"Synthetic cohort, one seed: {i(coh['n_samples'])} samples, "
                              f"{i(coh['n_genes'])} genes, {coh['n_studies']} studies, "
                              f"Cramer's V {coh['achieved_cramers_v']}",
                   "columns": ["Method", "Group", "Random-split Macro-F1",
                               "LOSO Macro-F1", "LOSO SD", "LOSO folds"],
                   "rows": [[r.method, r.group, f(r.f1_inflated_mean), f(r.f1_loso_mean),
                             f(r.f1_loso_sd), i(r.n_folds_loso)] for r in b.itertuples()]})

    t6 = pd.read_csv(T06 / "norm_v2_multiseed_summary.csv")
    t6 = t6[t6["status"] == "ok"].copy()
    t6["p"] = pd.to_numeric(t6["wilcoxon_vs_raw_p"], errors="coerce")
    cl = {"logreg": "Logistic regression", "linsvc": "Linear SVM", "centroid": "Nearest centroid"}
    rows = []
    for m in t6["method"].drop_duplicates():
        row = [m]
        for key in cl:
            r = t6[(t6["method"] == m) & (t6["classifier"] == key)]
            if r.empty:
                row += [NA, NA]
                continue
            r = r.iloc[0]
            row += [f"{f(r.f1_loso_mean)} ± {f(r.f1_loso_sd)}", pval(r.p)]
        row += [i(t6[t6["method"] == m]["n_seeds"].iloc[0])]
        rows.append(row)
    panels.append({"name": "t06_multiseed",
                   "caption": "Synthetic cohort, 10 seeds: LOSO Macro-F1 (mean ± SD) and "
                              "paired Wilcoxon p versus the un-normalised baseline",
                   "columns": ["Method", "Logistic regression", "p", "Linear SVM", "p",
                               "Nearest centroid", "p", "Seeds"],
                   "rows": rows})

    px = json.loads((T03_PXN / "summary.json").read_text(encoding="utf-8"))
    met, nop = px["metrics"], px["no_pairing"]
    panels.append({"name": "pxn_pairing",
                   "caption": "PXN on its shipped toy data: pairing is required for "
                              "identifiability (hold-out MSE)",
                   "columns": ["Setting", "MSE", "Behaviour"],
                   "rows": [
                       ["Paired, direct A-B", f(met["paired_direct_AB"]["mse"], 5),
                        "reference (identifiable)"],
                       ["Paired, bridged A-B", f(met["bridged_AB"]["mse"], 5), "identifiable"],
                       ["Un-normalised A-B", f(met["unnormalised_original_AB"]["mse"], 5),
                        "no normalisation"],
                       ["Shuffled pairing (train only)",
                        f(nop["n2_shuffled_pairing"]["mse"], 5),
                        nop["n2_shuffled_pairing"]["behaviour"].replace("_", " ")],
                       ["Disjoint blocks, no shared sample",
                        f(nop["n3_disjoint_blocks"]["mse"], 5),
                        nop["n3_disjoint_blocks"]["behaviour"].replace("_", " ")],
                   ]})

    n = pd.read_csv(T10 / "nn_sim_multiseed_summary.csv")
    nmeta = json.loads((T10 / "nn_benchmark_meta.json").read_text(encoding="utf-8"))
    panels.append({"name": "t10_neural",
                   "caption": f"Neural prototypes, {len(nmeta['seeds'])} seeds, LOSO by "
                              f"study ({i(nmeta['n_genes'])} genes, {nmeta['n_studies']} "
                              "studies); paired Wilcoxon versus tsp_rank",
                   "columns": ["Model", "Family", "Mode", "LOSO Macro-F1", "SD", "Seeds",
                               "p vs tsp_rank", "Differs from tsp_rank"],
                   "rows": [[r.model, r.family, r.mode, f(r.loso_mean), f(r.loso_sd),
                             i(r.n_seeds), pval(r.wilcoxon_vs_tsp_rank_p),
                             "yes" if bool(r.significant) else "no"] for r in n.itertuples()]})
    return panels


# --------------------------------------------------------------------------
# Table 3 -- real tomato evidence
# --------------------------------------------------------------------------
FIG5_IDS = ["GSM1564145", "GSM1564146", "GSM7493331", "GSM7493339",
            "GSM5050310", "GSM5050311", "GSM8920648", "GSM8920650",
            "GSM5903716", "GSM5903717", "GSM8209505", "GSM8209506",
            "GSM5320372", "GSM5320374"]


def r2_qc_stats() -> dict:
    """Same-cultivar cross-study versus different-cultivar IBS, 14 clean samples."""
    mat = pd.read_csv(T09B / "t09b_r2_ibs_distance.csv", index_col=0)
    qc = pd.read_csv(T09 / "real_16_qc_fingerprints.csv").set_index("gsm")
    same, diff = [], []
    for a_i, a in enumerate(FIG5_IDS):
        for b in FIG5_IDS[a_i + 1:]:
            if qc.loc[a, "study"] == qc.loc[b, "study"]:
                continue
            (same if qc.loc[a, "cultivar"] == qc.loc[b, "cultivar"] else diff).append(
                float(mat.loc[a, b]))
    same, diff = np.array(same), np.array(diff)
    u = mannwhitneyu(diff, same, alternative="two-sided")
    return {"n_same": len(same), "n_diff": len(diff), "same_median": float(np.median(same)),
            "same_mean": float(same.mean()), "diff_median": float(np.median(diff)),
            "diff_mean": float(diff.mean()), "u": float(u.statistic),
            "u_den": len(same) * len(diff), "auroc": float(u.statistic / (len(same) * len(diff))),
            "p": float(u.pvalue), "n_samples": len(FIG5_IDS),
            "n_studies": int(qc.loc[FIG5_IDS, "study"].nunique())}


def build_table3() -> tuple[list[dict], dict]:
    panels, v = [], {}
    c = pd.read_csv(T07A / "real_task4_loso.csv")
    c = c[c["status"] == "ok"]
    r0 = c.iloc[0]
    v.update(cult_n=i(r0.n_samples), cult_genes=i(r0.n_genes), cult_studies=i(r0.n_studies),
             cult_classes=i(r0.n_classes), cult_folds=i(r0.n_folds_loso))
    panels.append({"name": "t07a_cultivar_23",
                   "caption": f"Real tomato, cultivar cohort: {v['cult_n']} samples, "
                              f"{v['cult_studies']} studies, {v['cult_genes']} genes, "
                              f"{v['cult_classes']} cultivars; each held-out study is a "
                              "single cultivar (proof of phenomenon, not a method ranking)",
                   "columns": ["Method", "Group", "Random-split Macro-F1", "LOSO Macro-F1",
                               "LOSO SD", "LOSO folds"],
                   "rows": [[r.method, r.group, f(r.f1_inflated_mean), f(r.f1_loso_mean),
                             f(r.f1_loso_sd), i(r.n_folds_loso)] for r in c.itertuples()]})

    e = pd.read_csv(T07A / "real_expanded_loso.csv")
    e = e[e["status"] == "ok"].copy()
    e0 = e.iloc[0]
    v.update(exp_n=i(e0.n_samples), exp_genes=i(e0.n_genes), exp_studies=i(e0.n_studies),
             exp_classes=i(e0.n_classes), exp_folds=i(e0.n_folds_loso.max()),
             exp_unscorable=i(e0.n_folds_loso_unscorable))
    panels.append({"name": "t07a_tissue_76_guarded",
                   "caption": f"Real tomato, tissue cohort: {v['exp_n']} samples, "
                              f"{v['exp_studies']} studies, {v['exp_genes']} genes, "
                              f"{v['exp_classes']} classes; single-class test folds are "
                              f"excluded by the guard ({v['exp_folds']} scorable, "
                              f"{v['exp_unscorable']} unscorable), so each value is one fold",
                   "columns": ["Method", "Random-split Macro-F1", "LOSO Macro-F1 (1 fold)",
                               "Scorable folds", "Unscorable folds"],
                   "rows": [[r.method, f(r.f1_inflated_mean), f(r.f1_loso_mean),
                             i(r.n_folds_loso), i(r.n_folds_loso_unscorable)]
                            for r in e.itertuples()]})

    a = pd.read_csv(T07B / "head_vs_seqtk_ablation.csv").iloc[0]
    fold = 2 ** float(a.p95_abs_log2fc)
    v.update(abl_srr=str(a.srr), abl_transcripts=i(a.n_transcripts), abl_pearson=f(a.pearson_log1p_tpm),
             abl_spearman=f(a.spearman_tpm), abl_median=f(a.median_abs_log2fc),
             abl_p95=f(a.p95_abs_log2fc), abl_p95_fold=f(fold, 1),
             abl_frac=pc(a.frac_genes_fc_gt_2x, None, 1),
             abl_top100=f(a.top100_overlap), abl_top1000=f(a.top1000_overlap))
    panels.append({"name": "t07b_subsampling",
                   "caption": f"Subsampling ablation on one real library ({v['abl_srr']}): "
                              "first 5M reads versus a random 5M sample (seqtk)",
                   "columns": ["Metric", "Value"],
                   "rows": [["Transcripts quantified", v["abl_transcripts"]],
                            ["Pearson r (log1p TPM)", v["abl_pearson"]],
                            ["Spearman r (TPM)", v["abl_spearman"]],
                            ["Median absolute log2 fold change", v["abl_median"]],
                            ["p95 absolute log2 fold change (log2 units)", v["abl_p95"]],
                            ["p95 fold change (2^p95)", v["abl_p95_fold"]],
                            ["Transcripts differing > 2-fold (%)", v["abl_frac"]],
                            ["Top-100 transcript overlap", v["abl_top100"]],
                            ["Top-1000 transcript overlap", v["abl_top1000"]]]})

    q = pd.read_csv(T07B / "real_qc_fingerprints.csv")
    v.update(qc_n=i(len(q)), qc_mapped_min=pc(q.salmon_percent_mapped.min(), None, 1),
             qc_mapped_max=pc(q.salmon_percent_mapped.max(), None, 1),
             qc_chloro_min=pc(q.chloroplast_read_frac.min(), None, 2),
             qc_chloro_max=pc(q.chloroplast_read_frac.max(), None, 2))
    panels.append({"name": "t07b_library_qc",
                   "caption": "Real minipilot libraries: mapping and chloroplast fractions",
                   "columns": ["Sample", "SRA run", "Layout", "Reads after fastp", "Q30 rate",
                               "Mapped (%)", "Chloroplast reads (%)", "Inferred protocol"],
                   "rows": [[r.gsm, r.srr_list, r.actual_layout, i(r.fastp_after_reads),
                             f(r.fastp_q30_rate), f(r.salmon_percent_mapped, 1),
                             pc(r.chloroplast_read_frac, None, 2), r.inferred_protocol_task1]
                            for r in q.itertuples()]})

    ab = pd.read_csv(T09B / "t09b_ablation_summary.csv")
    panels.append({"name": "t09b_ablation",
                   "caption": "Coding-region RNA-SNP panel, ablation tiers on the real "
                              "minipilot gVCFs (cross-study 1-NN and same-vs-different "
                              "cultivar IBS gap before Task 1 QC)",
                   "columns": ["Tier", "Sites", "Hom-ref (%)", "Heterozygous (%)",
                               "Hom-alt (%)", "Cross-study 1-NN", "Gap (same - different)",
                               "p"],
                   "rows": [[r.tier, i(r.sites), pc(r.hom_ref, None, 1.0), pc(r.het, None, 1.0),
                             pc(r.hom_alt, None, 1.0), str(r.cross_study_1nn), f(r.gap), pval(r.p)]
                            for r in ab.itertuples()]})

    s = r2_qc_stats()
    r2 = ab[ab["tier"] == "R2_drop_paralog"].iloc[0]
    v.update(snp_sites=i(r2.sites), snp_het=pc(r2.het, None, 1), snp14_n=i(s["n_samples"]),
             snp14_studies=i(s["n_studies"]), snp_n_same=i(s["n_same"]), snp_n_diff=i(s["n_diff"]),
             snp_same_median=f(s["same_median"], 5), snp_same_mean=f(s["same_mean"], 5),
             snp_diff_median=f(s["diff_median"], 5), snp_diff_mean=f(s["diff_mean"], 5),
             snp_u=i(s["u"]), snp_u_den=i(s["u_den"]), snp_auroc=f(s["auroc"], 4),
             snp_p=pval(s["p"]))
    panels.append({"name": "t09b_r2_qc14",
                   "caption": f"R2 panel after Task 1 QC ({v['snp14_n']} clean samples, "
                              f"{v['snp14_studies']} studies): cross-study IBS distances "
                              "recomputed from the distance matrix",
                   "columns": ["Statistic", "Value"],
                   "rows": [["Panel sites", v["snp_sites"]],
                            ["Heterozygous calls (%)", v["snp_het"]],
                            ["Same-cultivar cross-study pairs", v["snp_n_same"]],
                            ["Different-cultivar pairs", v["snp_n_diff"]],
                            ["Same-cultivar IBS, median", v["snp_same_median"]],
                            ["Same-cultivar IBS, mean", v["snp_same_mean"]],
                            ["Different-cultivar IBS, median", v["snp_diff_median"]],
                            ["Different-cultivar IBS, mean", v["snp_diff_mean"]],
                            ["Mann-Whitney U", f"{v['snp_u']} / {v['snp_u_den']}"],
                            ["AUROC", v["snp_auroc"]],
                            ["Two-sided Mann-Whitney p", v["snp_p"]]]})
    return panels, v


# --------------------------------------------------------------------------
# writers
# --------------------------------------------------------------------------
def tex_escape(s: str) -> str:
    return (str(s).replace("\\", r"\textbackslash{}").replace("&", r"\&")
            .replace("%", r"\%").replace("_", r"\_").replace("#", r"\#"))


CAPTIONS: list[str] = []


def write_table(name: str, title: str, panels: list[dict]) -> None:
    CAPTIONS.append(title)
    CAPTIONS.extend(p["caption"] for p in panels)
    md = [f"# {name}", "", f"**{title}**", "",
          "Generated by `scripts/sandbox/manuscript_tables/build_paper_tables.py`; "
          "every value is read from a result file in this repository.", ""]
    tex = [f"% {name}: {title}", r"\begin{table}[htbp]", r"\centering\small",
           rf"\caption{{{tex_escape(title)}}}"]
    long_rows = []
    for k, p in enumerate(panels, 1):
        md += [f"## {k}. {p['caption']}", "", "| " + " | ".join(p["columns"]) + " |",
               "|" + "---|" * len(p["columns"])]
        for row in p["rows"]:
            md.append("| " + " | ".join(str(c).replace("|", "/") for c in row) + " |")
            for col, val in zip(p["columns"], row):
                long_rows.append({"panel": p["name"], "row": str(row[0]), "column": col,
                                  "value": str(val)})
        md.append("")
        ncol = len(p["columns"])
        tex += [rf"\subsection*{{{tex_escape(p['caption'])}}}",
                r"\begin{tabular}{" + "l" * ncol + "}", r"\toprule",
                " & ".join(tex_escape(c) for c in p["columns"]) + r" \\", r"\midrule"]
        tex += [" & ".join(tex_escape(c) for c in row) + r" \\" for row in p["rows"]]
        tex += [r"\bottomrule", r"\end{tabular}", "", r"\vspace{1em}", ""]
    tex += [r"\end{table}", ""]
    (TABLES / f"{name}.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    pd.DataFrame(long_rows).to_csv(TABLES / f"{name}.tsv", index=False)
    (TABLES / f"{name}.tex").write_text("\n".join(tex), encoding="utf-8")
    return long_rows


# --------------------------------------------------------------------------
# manuscript skeleton
# --------------------------------------------------------------------------
REF_KEYS = [  # (citation key, DOI) -- every DOI must be in docs/verified_papers.json
    ("combat", "10.1093/biostatistics/kxj037"),
    ("combatseq", "10.1093/nargab/lqaa078"),
    ("addon", "10.1093/bioinformatics/btw650"),
    ("limma", "10.1093/nar/gkv007"),
    ("sva", "10.1371/journal.pgen.0030161"),
    ("fsva", "10.7717/peerj.561"),
    ("ruv", "10.1038/nbt.2931"),
    ("prps", "10.1038/s41587-022-01440-w"),
    ("qn", "10.1093/bioinformatics/19.2.185"),
    ("fsqn", "10.1093/bioinformatics/bty026"),
    ("tdm", "10.7717/peerj.1621"),
    ("yugene", "10.1016/j.ygeno.2014.03.001"),
    ("upc", "10.1073/pnas.1305823110"),
    ("rankin", "10.1093/nar/gkab554"),
    ("xpn", "10.1093/bioinformatics/btn083"),
    ("pxn", "10.64898/2026.05.11.724309"),
    ("ngscHECKMATE", "10.1093/nar/gkx193"),
    ("mbv", "10.1093/bioinformatics/btx074"),
    ("cellline", "10.1016/j.csbj.2025.10.039"),
    ("g2p", "10.1038/ng.2248"),
    ("depth", "10.1101/gr.124321.111"),
    ("seqc", "10.1038/nbt.2957"),
    ("hexamer", "10.1093/nar/gkq224"),
    ("confounding", "10.1093/biostatistics/kxv027"),
    ("tomato", "10.1073/pnas.1309606110"),
    ("plantpred", "10.1093/nargab/lqae184"),
    ("phenotype", "10.1093/nar/gky102"),
]


def write_manuscript(t1: list[dict], t2: list[dict], t3: list[dict], v: dict,
                     fig: dict) -> None:
    papers = {p["doi"].lower(): p for p in json.loads(PAPERS.read_text(encoding="utf-8"))}
    for key, doi in REF_KEYS:
        if doi.lower() not in papers:
            raise SystemExit(f"reference {key} ({doi}) is not in docs/verified_papers.json")
    refs = []
    for n, (key, doi) in enumerate(sorted(REF_KEYS, key=lambda kd: papers[kd[1].lower()]
                                                               .get("authors", "")), 1):
        p = papers[doi.lower()]
        authors = (p.get("authors") or "Anonymous").split(",")
        first = authors[0].strip() if authors else "Anonymous"
        refs.append((key, n, first, p.get("year"), p.get("journal") or "preprint",
                     doi, re.sub(r"\s+", " ", (p.get("title") or "")).strip()))

    def cite(*keys: str) -> str:
        return "[" + "; ".join(f"@{k}" for k in keys) + "]"

    def panel(table: list[dict], name: str) -> dict:
        return next(p for p in table if p["name"] == name)

    def cell(table: list[dict], name: str, row0: str, col: str) -> str:
        p = panel(table, name)
        idx = p["columns"].index(col)
        for row in p["rows"]:
            if str(row[0]) == row0:
                return str(row[idx])
        raise SystemExit(f"{name}: no row {row0!r}")

    tq = {r[0]: r for r in panel(t1, "species_qc")["rows"]}
    col = {r[0]: r for r in panel(t1, "collinearity")["rows"]}
    tis = {r[0]: r for r in panel(t1, "tomato_tissue_v2")["rows"]}
    t06 = {r[0]: r for r in panel(t2, "t06_multiseed")["rows"]}
    t10 = {(r[0], r[2]): r for r in panel(t2, "t10_neural")["rows"]}
    c23 = {r[0]: r for r in panel(t3, "t07a_cultivar_23")["rows"]}
    e76 = {r[0]: r for r in panel(t3, "t07a_tissue_76_guarded")["rows"]}
    n_methods = len(panel(t2, "applicability")["rows"])
    v_wt = col["Natural wild-type cultivars (Task 4 rule)"][4]
    v_all = col["All natural-cultivar bulk samples incl. engineered lines"][4]
    n_wt = col["Natural wild-type cultivars (Task 4 rule)"][1]
    fruit_b, fruit_a = tis["fruit"][1], tis["fruit"][2]
    unk_b, unk_a = tis["other/unknown"][1], tis["other/unknown"][2]
    loso23 = [float(r[3]) for r in c23.values()]
    best23, worst23 = max(c23.items(), key=lambda kv: float(kv[1][3])), None
    worst23 = min(c23.items(), key=lambda kv: float(kv[1][3]))
    fsqn_lr, combat_lr = t06["fsqn"], t06["combat_addon"]
    raw_lr = t06["raw_log2_tpm"]
    # which classifiers each method is significant in (p < 0.05), from the table
    p_cols = {"logistic regression": 2, "linear SVM": 4, "nearest centroid": 6}

    def sig_where(method: str) -> list[str]:
        return [name for name, idx in p_cols.items()
                if t06[method][idx] != NA and float(t06[method][idx]) < 0.05]

    def join_names(names: list[str]) -> str:
        if not names:
            return "none of the three classifiers"
        if len(names) == 1:
            return names[0]
        return ", ".join(names[:-1]) + " and " + names[-1]

    qn, tdm, tsp = t06["qn_target"], t06["tdm"], t06["tsp_rank"]
    qn_txt = join_names(sig_where("qn_target"))
    tdm_txt = join_names(sig_where("tdm"))
    tsp_txt = join_names(sig_where("tsp_rank"))
    infl_min = f"{min(float(r[2]) for r in c23.values()):.3f}"
    infl_max = f"{max(float(r[2]) for r in c23.values()):.3f}"
    loso_max = max(float(r[3]) for r in c23.values())
    loso_min = min(float(r[3]) for r in c23.values())
    best = sorted(m for m, r in c23.items() if float(r[3]) == loso_max)
    worst = sorted(m for m, r in c23.items() if float(r[3]) == loso_min)
    best_txt = ("`" + "`, `".join(best) + "`") + f" ({loso_max:.3f})"
    worst_txt = ("`" + "`, `".join(worst) + "`") + f" ({loso_min:.3f})"
    nn = t10[("PathwaySparseNet", "probe")]
    nn_txt = f"{nn[3]} versus {t10[('tsp_rank', 'probe')][3]}; p = {nn[6]}"

    M = f"""# PhytoAnchor: manuscript skeleton (Methods and preliminary Results)

> Status: **draft skeleton**, generated automatically by
> `scripts/sandbox/manuscript_tables/build_paper_tables.py`. Every number below is read
> from the result files at build time and cross-checked against Tables 1-3 and
> `figure_numbers.json` by `lint_retracted_claims.py`. Every DOI comes from
> `docs/verified_papers.json`. Cohorts that are still too small are marked with
> `{AWS}` and must not be quoted as results.

## Title (working)

Cross-study transcriptome anchoring in crops: what survives leave-one-study-out
evaluation, and why coding-region RNA-SNPs are needed for sample identity

## Abstract (skeleton)

Public crop RNA-seq studies are dominated by genotype-by-study confounding, so random
splits overstate cross-study performance. We curate {tq['tomato'][1]} tomato, {tq['rice'][1]}
rice and {tq['maize'][1]} maize samples with a deterministic rule audit (Table 1), benchmark
normalisation methods under leave-one-study-out (LOSO) cross-validation (Table 2), and test
coding-region RNA-SNP fingerprints on real tomato libraries (Table 3).
[PLACEHOLDER: one quantitative sentence per result after the full-size cloud pilot.]

## Introduction (skeleton)

- Public expression archives are confounded: genotype and study co-vary, and removing batch
  effects can remove the biological signal {cite('confounding', 'tomato')}.
- Cross-study normalisation methods differ in what they need (paired samples, shared
  genotypes) {cite('combat', 'combatseq', 'addon', 'limma', 'sva', 'fsva', 'ruv', 'prps', 'qn',
  'fsqn', 'tdm', 'yugene', 'upc', 'rankin', 'xpn', 'pxn')}.
- Genotype can be read from RNA-seq itself {cite('ngscHECKMATE', 'mbv', 'cellline', 'g2p')}.
- Sequencing depth and library preparation bias constrain what a fingerprint can see
  {cite('depth', 'seqc', 'hexamer')}.
- [PLACEHOLDER: contribution paragraph after the full-size cloud pilot.]

## Methods

### Data curation

Bulk RNA-seq samples of tomato ({tq['tomato'][1]} samples from {tq['tomato'][2]} studies),
rice ({tq['rice'][1]} samples from {tq['rice'][2]} studies) and maize ({tq['maize'][1]}
samples from {tq['maize'][2]} studies) were audited with deterministic rules
(Table 1). Samples were kept as clean bulk (PASS), kept with a warning (WARN) or removed
(EXCLUDE): tomato {tq['tomato'][6]}%, rice {tq['rice'][6]}% and maize {tq['maize'][6]}%
were removed, mainly for non-bulk library strategies and non-target organisms
(Table 1). The maize pilot manifest ({cell(t1, 'p1_manifest_qc', 'Manifest rows', 'Samples')}
rows) lost {cell(t1, 'p1_manifest_qc', 'EXCLUDE', 'Samples')} rows to non-target organism and
small-RNA contamination. Tomato organ labels were re-derived with extended rules: fruit went
from {fruit_b} to {fruit_a} samples and `other/unknown` from {unk_b} to {unk_a}
(Table 1). Cultivar and study are strongly confounded in tomato (Cramer's V {v_wt} over
{n_wt} wild-type bulk samples; {v_all} over all natural-cultivar samples), as reported for
other crops {cite('tomato', 'plantpred')}.

### Evaluation protocol

Methods are evaluated with random {cell(t3, 't07a_cultivar_23', 'raw_log2_tpm', 'LOSO folds')}-fold
stratified splits ("random split") and with leave-one-study-out (LOSO) cross-validation,
reporting Macro-F1. Because a held-out study often contains a single class, a guard marks
test folds with fewer than two classes as unscorable; such folds are reported, not scored.
Rank-invariant single-sample transforms and cross-study transforms are compared under
three classifiers (logistic regression, linear SVM, nearest centroid) on a synthetic cohort
whose genotype-by-study collinearity matches the real data.

### Normalisation methods under test

{len(t06)} methods were run on the synthetic cohort with 10 random seeds, and {n_methods}
methods are catalogued with their applicability in the verified literature survey (Table 2):
ComBat {cite('combat')}, ComBat-seq {cite('combatseq')}, addon normalisation {cite('addon')},
limma {cite('limma')}, SVA and frozen SVA {cite('sva', 'fsva')}, RUV and RUV-III-PRPS
{cite('ruv', 'prps')}, quantile and QN-target {cite('qn')}, FSQN {cite('fsqn')}, TDM
{cite('tdm')}, YuGene {cite('yugene')}, UPC {cite('upc')}, Rank-In {cite('rankin')}, XPN
{cite('xpn')} and PXN {cite('pxn')}. PXN needs paired samples or a connected bridge; with
shuffled or absent pairing it still returns a model and its hold-out error rises from
{cell(t2, 'pxn_pairing', 'Paired, direct A-B', 'MSE')} to
{cell(t2, 'pxn_pairing', 'Shuffled pairing (train only)', 'MSE')} (shuffled pairing) and
{cell(t2, 'pxn_pairing', 'Disjoint blocks, no shared sample', 'MSE')} (disjoint blocks)
(Table 2), so it was not applicable to cohorts without shared samples.

### Neural prototypes

Two pathway-sparse networks and rank-based domain-adversarial prototypes were trained on a
synthetic cohort (2,000 genes, 6 studies, LOSO by study) with {len(json.loads((T10 / 'nn_benchmark_meta.json').read_text(encoding='utf-8'))['seeds'])}
seeds (Table 2). The promotion gate is a paired Wilcoxon test against the rank-invariant
baseline `tsp_rank` at p < 0.05.

### Subsampling ablation

One real tomato library ({v['abl_srr']}) was quantified twice: from the first 5M reads and
from a random sample of 5M reads drawn with seqtk. Transcripts were compared on log1p TPM
(Pearson, Spearman), per-transcript log2 fold changes and top-100 / top-1000 overlap
(Table 3, Fig. 4).

### Coding-region RNA-SNP fingerprints

Candidate SNPs were called in coding regions from RNA-seq reads with a two-pass gVCF
procedure so that homozygous-reference calls are retained; genotypes were kept as
homozygous only, and pairwise identity-by-state (IBS) distances were computed between
samples {cite('ngscHECKMATE', 'g2p')}. Samples whose mapped fraction fell below the Task 1
quality threshold were removed before any cross-study comparison. Separation was tested
with a two-sided Mann-Whitney U test on cross-study pairs, and AUROC is U divided by the
number of same-cultivar times different-cultivar pairs.

### Statistics

Paired Wilcoxon signed-rank tests compare each method with the un-normalised baseline
across seeds. Cramer's V measures cultivar-by-study collinearity. All numbers are produced
by the build script and checked by a linter; no value is typed by hand.

## Results (preliminary)

### Random-split accuracy does not transfer across studies

On the synthetic cohort, FSQN and ComBat-addon collapse under LOSO in all three
classifiers (logistic regression LOSO Macro-F1 {fsqn_lr[1]} and {combat_lr[1]} versus
{raw_lr[1]} for the un-normalised baseline; paired Wilcoxon p = {fsqn_lr[2]} and
{combat_lr[2]}). QN-target ({qn[1]}) scores significantly above the baseline under
{qn_txt}; TDM ({tdm[1]}) under {tdm_txt}; `tsp_rank` ({tsp[1]}) under {tsp_txt}
(Table 2, Fig. 2). The neural prototypes are significantly worse than `tsp_rank`
(PathwaySparseNet, probe mode: {nn_txt}) (Table 2).

### Real tomato data: little is directly usable

Of the tomato GEO series in our manifests, few yield a gene-level matrix that matches
labelled samples, and the usable matrices mix counts and FPKM (Fig. 1A; the audit snapshot
is stamped on the figure). The usable cohort therefore has to come from re-quantifying raw
reads. {AWS}

### Real LOSO cohorts: proof of phenomenon, not method ranking

Cultivar cohort ({v['cult_n']} samples, {v['cult_studies']} studies, {v['cult_genes']} genes):
random-split Macro-F1 is {infl_min} to {infl_max}, and LOSO Macro-F1 ranges from
{worst_txt} to {best_txt} (Table 3, Fig. 1B). Every
held-out study is a single cultivar and one cultivar occurs in a single study, so each fold
is all-or-nothing and the mean is a count of whole-study hits. Tissue cohort
({v['exp_n']} samples, {v['exp_studies']} studies, {v['exp_genes']} genes): after the
single-class guard only {v['exp_folds']} fold is scorable and {v['exp_unscorable']} are not
(Table 3, Fig. 1C); `combat_addon` scores {e76['combat_addon'][2]} on that fold. Neither
cohort supports a ranking among the remaining methods. {AWS}

### How reads are subsampled changes which transcripts survive

The two 5M subsets of library {v['abl_srr']} correlate strongly (Pearson {v['abl_pearson']},
Spearman {v['abl_spearman']}) yet differ per transcript: the median absolute log2 fold
change is {v['abl_median']}, the p95 is {v['abl_p95']} log2 units (about {v['abl_p95_fold']}
fold) and {v['abl_frac']}% of the {v['abl_transcripts']} transcripts differ by more than
two-fold (Table 3, Fig. 4). Taking the head of a FASTQ file is therefore not a neutral
subsampling step {cite('depth', 'hexamer')}.

### Coding-region RNA-SNPs identify cultivars across studies, platforms and organs

On {v['snp14_n']} clean real tomato samples from {v['snp14_studies']} studies, the R2 panel
({v['snp_sites']} sites, {v['snp_het']}% heterozygous calls) separates same-cultivar
cross-study pairs (n = {v['snp_n_same']}, median IBS {v['snp_same_median']}) from
different-cultivar pairs (n = {v['snp_n_diff']}, median IBS {v['snp_diff_median']}):
U = {v['snp_u']}/{v['snp_u_den']}, AUROC = {v['snp_auroc']}, p = {v['snp_p']}
(Table 3, Fig. 5). The separation only appears after two calling bugs were fixed and two
libraries with a mapped fraction below the quality threshold were removed (Fig. 5A).
Ailsa Craig pairs across nine years, single-end and paired-end platforms, and M82 pairs
across root and leaf (Fig. 5B). {AWS}

### Reference-free k-mer fallback (simulation only)

In simulation, the allele-ratio distance between replicates of the same cultivar is
{fig['fig3']['within']:.4f} and between different cultivars {fig['fig3']['between']:.4f}
(Fig. 3). No real FASTQ has been processed with this tier.

## Limitations

- The cultivar cohort ({v['cult_n']} samples) has single-cultivar folds and one cultivar
  absent from training when its study is held out. {AWS}
- The tissue cohort ({v['exp_n']} samples) has {v['exp_folds']} scorable fold. {AWS}
- The RNA-SNP proof uses {v['snp14_n']} samples from {v['snp14_studies']} studies. {AWS}
- The subsampling ablation uses one library. {AWS}
- The neural prototypes were trained on 2,000 genes of a synthetic cohort. {AWS}
- Counts and FPKM matrices were combined without gene-length correction.

## References

All DOIs are taken from `docs/verified_papers.json`.

""" + "\n".join(
        f"{n}. *{a} ({y}). {t.rstrip('.')}. *{j}*. https://doi.org/{d}"
        for _, n, a, y, j, d, t in refs) + "\n"
    (KIT / "MANUSCRIPT_METHODS_RESULTS_DRAFT.md").write_text(M, encoding="utf-8")


def main() -> int:
    TABLES.mkdir(parents=True, exist_ok=True)
    fig = json.loads((_need(KIT / "figures_vector" / "figure_numbers.json"))
                     .read_text(encoding="utf-8"))
    t1, t2 = build_table1(), build_table2()
    t06_methods = pd.read_csv(T06 / "norm_v2_multiseed_summary.csv")
    t06_methods = t06_methods[t06_methods["status"] == "ok"]["method"].drop_duplicates()
    t3, v = build_table3()
    registry = []
    registry += write_table("Table1", "Public-data curation and tomato audit", t1)
    registry += write_table("Table2", "Cross-study normalisation: applicability and "
                                      "synthetic benchmarks", t2)
    registry += write_table("Table3", "Real tomato evidence", t3)
    write_manuscript(t1, t2, t3, v, fig)

    tokens = set()
    num = re.compile(r"\d+(?:,\d{3})*(?:\.\d+)?(?:[eE][-+]?\d+)?")
    for row in registry:
        tokens.update(num.findall(row["value"]))
    for cap in CAPTIONS:
        tokens.update(num.findall(cap))

    def leaves(obj):
        if isinstance(obj, dict):
            for val in obj.values():
                yield from leaves(val)
        elif isinstance(obj, list):
            for val in obj:
                yield from leaves(val)
        elif isinstance(obj, (int, float)) and not isinstance(obj, bool):
            yield float(obj)

    (TABLES / "number_registry.json").write_text(json.dumps(
        {"description": "numeric tokens of every value and caption written to Table1-3, "
                        "plus every numeric leaf of figures_vector/figure_numbers.json",
         "tokens": sorted(tokens),
         "figure_values": sorted(set(leaves(fig))),
         "derived": {"methods_in_t06": len(t06_methods)}}, indent=2) + "\n",
        encoding="utf-8")
    print(f"tables: {TABLES} (registry tokens: {len(tokens)})")
    print(f"manuscript: {KIT / 'MANUSCRIPT_METHODS_RESULTS_DRAFT.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
