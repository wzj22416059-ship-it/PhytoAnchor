#!/usr/bin/env python
"""T15 benchmarks on the real 260-sample AWS tomato matrix.

Runs three things in one pass (they share the expensive matrix load):

A. ``ASAT1-4`` positive control -- where the acylsugar acyltransferases sit in
   each method's co-expression ranking, and which genes are rescued by the
   batch-resistant estimator.
B. 445 tomato GO pathways -- intra- vs inter-pathway gene-pair AUROC per method,
   with a paired Wilcoxon across pathways.
C. Technical-artefact leakage -- what fraction of each method's strongest edges
   survives partialling out protocol, organelle fractions and study.

CLI
---
    python scripts/sandbox/coexpr/run_coexpr_benchmarks.py
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.coexpr.coexpr_engine import (  # noqa: E402
    METHOD_NAMES,
    auroc,
    auroc_from_ranks,
    compute_method,
    edge_attenuation,
    filter_expressed,
    full_pair_matrix,
    load_expression,
    load_metadata,
    mutual_rank,
    percentile_from_rank,
    rank_of,
    residualize_technical,
    standardize_rows,
    top_edge_pairs,
)

TPM = REPO_ROOT / "data" / "pilot_260" / "tomato_full_tpm_matrix.tsv.gz"
QC = REPO_ROOT / "data" / "pilot_260" / "tomato_full_qc_fingerprints.csv"
CANON = REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
GMT = REPO_ROOT / "data" / "reference" / "tomato_itag4_go.gmt"
OUT = REPO_ROOT / "tasks" / "inbox" / "T15_coexpression_260"

#: PI-specified acylsugar acyltransferase module (ITAG ids).
ASAT = {
    "SlASAT1": "Solyc12g006330",
    "SlASAT2": "Solyc04g012020",
    "SlASAT3": "Solyc11g067270",
    "SlASAT4": "Solyc01g105580",
}

ARTIFACT_GENES = 4000       # most-variable genes used for the top-edge analysis
TOP_EDGES = 1000
MIN_PATHWAY_GENES = 5
MAX_PAIRS_PER_PATHWAY = 600


def load_gmt(path: Path) -> dict[str, dict]:
    out: dict[str, dict] = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            out[p[0]] = {"name": p[1], "genes": [g for g in p[2:] if g]}
    return out


def go_index(gmt: dict[str, dict]) -> dict[str, list[str]]:
    idx: dict[str, list[str]] = {}
    for gid, rec in gmt.items():
        for g in rec["genes"]:
            idx.setdefault(g, []).append(f"{gid}|{rec['name'].split('|')[-1]}")
    return idx


# ---------------------------------------------------------------------------
def benchmark_asat(mat: pd.DataFrame, raw: pd.DataFrame, meta: pd.DataFrame,
                   go_idx, rng) -> tuple[pd.DataFrame, pd.DataFrame, object]:
    genes = list(mat.index)
    gpos = {g: i for i, g in enumerate(genes)}

    # expression prevalence for every PI bait, whether or not it survived filtering
    prev_rows = []
    for name, gid in ASAT.items():
        if gid in raw.index:
            v = raw.loc[gid]
            prev_rows.append({
                "bait": name, "gene_id": gid, "in_matrix": True,
                "n_tpm_gt0": int((v > 0).sum()), "n_tpm_ge1": int((v >= 1).sum()),
                "median_tpm": round(float(v.median()), 3),
                "max_tpm": round(float(v.max()), 2),
                "mean_tpm": round(float(v.mean()), 2),
                "survived_expression_filter": gid in set(genes),
            })
        else:
            prev_rows.append({
                "bait": name, "gene_id": gid, "in_matrix": False,
                "n_tpm_gt0": 0, "n_tpm_ge1": 0, "median_tpm": None,
                "max_tpm": None, "mean_tpm": None,
                "survived_expression_filter": False,
            })
    prevalence = pd.DataFrame(prev_rows)

    module = [g for g in ASAT.values() if g in gpos]
    print(f"  ASAT module present in analysis matrix: {module}")
    if len(module) < 2:
        return prevalence, pd.DataFrame(), {"evaluable": False,
                                            "reason": "fewer than 2 baits present"}

    # correlation of every bait against every gene, for each method
    all_idx = np.arange(len(genes))
    recov_rows = []
    bait_rank_tables: dict[str, pd.DataFrame] = {}
    for method in METHOD_NAMES:
        for bait in module:
            bi = gpos[bait]
            res = compute_method(method, mat, meta, np.full(len(genes), bi), all_idx)
            r = res.r.copy()
            r[bi] = np.nan                       # never rank the bait against itself
            partners = [gpos[g] for g in module if g != bait]
            ranks, _ = rank_of(r, partners)
            n_genes = len(genes)
            recov_rows.append({
                "method": method,
                "bait": bait,
                "n_partners": len(partners),
                "mutual_rank": round(mutual_rank(ranks), 1),
                "mean_percentile": round(float(np.mean(
                    [percentile_from_rank(x, n_genes) for x in ranks])), 5),
                "auroc_recovery": round(auroc_from_ranks(ranks, n_genes), 5),
                "partner_ranks": ";".join(str(int(x)) for x in ranks),
                "n_genes_ranked": n_genes,
                "n_studies_used": res.n_studies_used,
            })
            if method in ("M3_phytoanchor_within_study_meta", "M0_naive_tpm_pearson"):
                bait_rank_tables[f"{method}|{bait}"] = pd.DataFrame(
                    {"gene_id": genes, "r": r})
    recovery = pd.DataFrame(recov_rows)

    # ---- module-level top-50 candidates under M3, with M0 comparison ----
    m3_ranks, m0_ranks = [], []
    for bait in module:
        t3 = bait_rank_tables[f"M3_phytoanchor_within_study_meta|{bait}"]
        t0 = bait_rank_tables[f"M0_naive_tpm_pearson|{bait}"]
        r3 = t3.set_index("gene_id")["r"].reindex(genes)
        r0 = t0.set_index("gene_id")["r"].reindex(genes)
        m3_ranks.append(pd.Series(rank_of(r3.to_numpy(), np.arange(len(genes)))[0],
                                  index=genes))
        m0_ranks.append(pd.Series(rank_of(r0.to_numpy(), np.arange(len(genes)))[0],
                                  index=genes))
    m3_mean = pd.concat(m3_ranks, axis=1).mean(axis=1)
    m0_mean = pd.concat(m0_ranks, axis=1).mean(axis=1)
    cand = pd.DataFrame({"gene_id": m3_mean.index,
                         "mean_rank_M3": m3_mean.values,
                         "mean_rank_M0": m0_mean.values})
    cand["rank_gain_M3_vs_M0"] = cand["mean_rank_M0"] - cand["mean_rank_M3"]
    cand = cand[~cand["gene_id"].isin(module)]
    cand = cand.sort_values("mean_rank_M3", kind="stable").head(50).reset_index(drop=True)
    cand["rank_M3"] = np.arange(1, len(cand) + 1)
    cand["go_terms"] = [(";".join(go_idx.get(g, [])[:4]) or "NA") for g in cand["gene_id"]]
    cand["is_known_asat"] = cand["gene_id"].isin(module)
    cand = cand[["rank_M3", "gene_id", "mean_rank_M3", "mean_rank_M0",
                 "rank_gain_M3_vs_M0", "go_terms", "is_known_asat"]]
    for c in ("mean_rank_M3", "mean_rank_M0", "rank_gain_M3_vs_M0"):
        cand[c] = cand[c].round(1)

    summary = {
        "evaluable": True,
        "module_present": module,
        "module_absent": [v for v in ASAT.values() if v not in gpos],
        "baits_evaluated": len(module),
        "top50_rescued_from_batch_noise": int((cand["rank_gain_M3_vs_M0"] > 1000).sum()),
    }
    return prevalence, recovery, (cand, summary)


# ---------------------------------------------------------------------------
def benchmark_go(mat: pd.DataFrame, meta: pd.DataFrame, gmt, rng) -> tuple[pd.DataFrame, dict]:
    genes = list(mat.index)
    gpos = {g: i for i, g in enumerate(genes)}
    usable = {}
    for gid, rec in gmt.items():
        mem = [g for g in rec["genes"] if g in gpos]
        if len(mem) >= MIN_PATHWAY_GENES:
            usable[gid] = mem
    print(f"  pathways with >= {MIN_PATHWAY_GENES} expressed genes: {len(usable)}")
    if not usable:
        return pd.DataFrame(), {"n_pathways": 0}, pd.DataFrame()

    all_genes = np.arange(len(genes))
    pair_i, pair_j, pair_lab, pair_path = [], [], [], []
    for gid, mem in usable.items():
        m_idx = np.array([gpos[g] for g in mem])
        k = len(m_idx)
        if k * (k - 1) // 2 <= MAX_PAIRS_PER_PATHWAY:
            a, b = np.triu_indices(k, k=1)
            ii, jj = m_idx[a], m_idx[b]
        else:
            a = rng.integers(0, k, MAX_PAIRS_PER_PATHWAY)
            b = rng.integers(0, k, MAX_PAIRS_PER_PATHWAY)
            keep = a != b
            ii, jj = m_idx[a[keep]], m_idx[b[keep]]
        n_intra = len(ii)
        members = rng.choice(m_idx, size=n_intra, replace=True)
        outside = rng.choice(np.setdiff1d(all_genes, m_idx, assume_unique=False),
                             size=n_intra, replace=True)
        pair_i.append(np.concatenate([ii, members]))
        pair_j.append(np.concatenate([jj, outside]))
        pair_lab.append(np.concatenate([np.ones(n_intra, int), np.zeros(n_intra, int)]))
        pair_path.append(np.array([gid] * (2 * n_intra), dtype=object))
    pi = np.concatenate(pair_i)
    pj = np.concatenate(pair_j)
    lab = np.concatenate(pair_lab)
    path = np.concatenate(pair_path)
    print(f"  total gene pairs scored: {len(pi):,} "
          f"({int(lab.sum()):,} intra / {int((1 - lab).sum()):,} inter)")

    rows = []
    per_pathway: dict[str, dict[str, float]] = {m: {} for m in METHOD_NAMES}
    for method in METHOD_NAMES:
        t0 = time.time()
        res = compute_method(method, mat, meta, pi, pj)
        r = res.r
        for gid in usable:
            sel = path == gid
            pos, neg = r[sel & (lab == 1)], r[sel & (lab == 0)]
            a = auroc(pos, neg)
            per_pathway[method][gid] = a
        rows.append({
            "method": method,
            "global_auroc": round(auroc(r[lab == 1], r[lab == 0]), 5),
            "n_pairs": int(len(r)),
            "n_studies_used": res.n_studies_used,
            "seconds": round(time.time() - t0, 1),
        })
    glob = pd.DataFrame(rows)

    pw = pd.DataFrame(per_pathway)
    pw.index.name = "pathway_id"
    pw = pw.reset_index()
    pw["pathway_name"] = [gmt[p]["name"].split("|")[-1][:80] for p in pw["pathway_id"]]
    pw["n_genes"] = [len(usable[p]) for p in pw["pathway_id"]]

    stats = []
    base = "M3_phytoanchor_within_study_meta"
    for other in ("M0_naive_tpm_pearson", "M1_log2_pearson", "M2_global_spearman",
                  "M3b_protocol_clean"):
        a = pw[base].to_numpy(float)
        b = pw[other].to_numpy(float)
        ok = np.isfinite(a) & np.isfinite(b)
        if ok.sum() < 8:
            stats.append({"comparison": f"{base} vs {other}", "n_pathways": int(ok.sum()),
                          "note": "too few pathways for a paired test"})
            continue
        p = wilcoxon(a[ok], b[ok], alternative="two-sided").pvalue
        stats.append({
            "comparison": f"{base} vs {other}",
            "n_pathways": int(ok.sum()),
            "median_M3": round(float(np.median(a[ok])), 5),
            "median_other": round(float(np.median(b[ok])), 5),
            "median_delta": round(float(np.median(a[ok] - b[ok])), 5),
            "wilcoxon_p_two_sided": float(f"{p:.6g}"),
            "M3_better_pathways": int((a[ok] > b[ok]).sum()),
            "M3_worse_pathways": int((a[ok] < b[ok]).sum()),
        })
    summary = {
        "n_pathways": len(usable),
        "n_pairs": int(len(pi)),
        "global": glob.to_dict("records"),
        "per_pathway_median": {m: round(float(np.nanmedian(pw[m])), 5) for m in METHOD_NAMES},
        "per_pathway_mean": {m: round(float(np.nanmean(pw[m])), 5) for m in METHOD_NAMES},
        "paired_wilcoxon": stats,
    }
    return pw, summary, glob


# ---------------------------------------------------------------------------
def benchmark_artifact(mat: pd.DataFrame, meta: pd.DataFrame,
                       rng: np.random.Generator) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """How much of each method's co-expression signal is technical?

    Two complementary views, because they answer different questions:

    * ``top_edge_profile`` -- what the *strongest* edges look like. In real TPM
      matrices the very top is dominated by gene pairs whose profiles are
      near-identical (duplicate/paralog annotations), so this table mostly
      characterises redundancy, not batch leakage. Reported for transparency.
    * ``artifact_leakage`` -- the question that matters: among edges a method
      would actually *call* co-expressed (|r| >= 0.5) on a fixed random sample
      of gene pairs, what fraction loses more than half its correlation once
      protocol, organelle fractions and study are partialled out?
    """
    # ---- per-gene study explainability (one-way ANOVA R^2) ----
    X = np.log2(mat.to_numpy(dtype=np.float64) + 1.0)
    studies = meta["study"].astype(str).to_numpy()
    grand = X.mean(axis=1, keepdims=True)
    ss_tot = ((X - grand) ** 2).sum(axis=1)
    ss_between = np.zeros(X.shape[0])
    for s in pd.unique(studies):
        idx = np.where(studies == s)[0]
        if len(idx) == 0:
            continue
        mu = X[:, idx].mean(axis=1)
        ss_between += len(idx) * (mu - grand[:, 0]) ** 2
    with np.errstate(invalid="ignore", divide="ignore"):
        study_r2 = np.where(ss_tot > 0, ss_between / ss_tot, 0.0)
    study_r2 = pd.Series(study_r2, index=mat.index)

    # ---- view 1: strongest edges (with the redundancy caveat) ----
    var = mat.var(axis=1).sort_values(ascending=False)
    sub = mat.loc[var.index[:ARTIFACT_GENES]]
    print(f"  artefact analysis on the {sub.shape[0]} most-variable genes")
    top_rows = []
    for method in METHOD_NAMES:
        R = full_pair_matrix(sub, method, meta)
        ii, jj = top_edge_pairs(R, TOP_EDGES)
        r_raw = R[ii, jj]
        g1 = sub.index[ii]
        g2 = sub.index[jj]
        r2_1 = study_r2.reindex(g1).to_numpy()
        r2_2 = study_r2.reindex(g2).to_numpy()
        top_rows.append({
            "method": method,
            "n_edges": int(len(r_raw)),
            "median_abs_r": round(float(np.nanmedian(np.abs(r_raw))), 4),
            "frac_abs_r_gt_0.95": round(float(np.nanmean(np.abs(r_raw) > 0.95)), 4),
            "mean_study_r2_of_endpoints": round(float(np.nanmean(
                (r2_1 + r2_2) / 2)), 4),
            "frac_both_endpoints_study_r2_gt_0.5": round(float(np.nanmean(
                (r2_1 > 0.5) & (r2_2 > 0.5))), 4),
        })
    top_df = pd.DataFrame(top_rows)

    # ---- view 2: technical attenuation among called edges ----
    genes = list(mat.index)
    n = len(genes)
    n_pairs = 500_000
    pi = rng.integers(0, n, n_pairs)
    pj = rng.integers(0, n, n_pairs)
    keep = pi != pj
    pi, pj = pi[keep], pj[keep]
    print(f"  attenuation measured on {len(pi):,} random gene pairs")

    resid = residualize_technical(mat, meta, include_study=True)
    Z_resid = standardize_rows(resid)
    r_part = (Z_resid[pi] * Z_resid[pj]).sum(axis=1)

    rows = []
    for method in METHOD_NAMES:
        res = compute_method(method, mat, meta, pi, pj)
        r_raw = res.r
        ok = np.isfinite(r_raw)
        strong = ok & (np.abs(r_raw) >= 0.5)
        att = edge_attenuation(r_raw[strong], r_part[strong])
        att = att[np.isfinite(att)]
        rows.append({
            "method": method,
            "n_pairs_scored": int(ok.sum()),
            "n_strong_edges": int(strong.sum()),
            "frac_pairs_strong": round(float(strong.sum() / max(1, ok.sum())), 5),
            "median_abs_r_strong": (round(float(np.median(np.abs(r_raw[strong]))), 4)
                                    if strong.any() else None),
            "median_attenuation_strong": (round(float(np.median(att)), 4)
                                          if len(att) else None),
            "frac_technical_strong": (round(float((att > 0.5).mean()), 4)
                                      if len(att) else None),
            "frac_vanished_strong": (round(float((np.abs(
                r_part[strong][np.isfinite(r_part[strong])]) < 0.3).mean()), 4)
                if strong.any() else None),
            "n_studies_used": res.n_studies_used,
        })
    df = pd.DataFrame(rows)

    summary = {
        "n_genes_used_top_edges": int(sub.shape[0]),
        "top_edges": TOP_EDGES,
        "n_random_pairs": int(len(pi)),
        "definition_technical": ("a called edge (|r|>=0.5) is 'technical' when "
                                 "partialling out protocol + chloroplast + rRNA + "
                                 "study removes more than half its |r|"),
        "top_edge_profile": top_rows,
        "attenuation": rows,
        "lowest_technical_fraction": str(
            df.sort_values("frac_technical_strong").iloc[0]["method"]),
        "caveat": ("the strongest edges are near-duplicate gene annotations "
                   "(median |r| ~0.99), so top-edge composition says little about "
                   "batch leakage; use the random-pair attenuation table for that"),
    }
    return df, top_df, summary


# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    t0 = time.time()
    print("[1/4] loading matrix")
    raw = load_expression(TPM)
    mat = filter_expressed(raw, min_tpm=1.0, min_samples=10)
    meta = load_metadata(QC, CANON, list(mat.columns))
    print(f"  {raw.shape[0]} genes total -> {mat.shape[0]} expressed x {mat.shape[1]} samples")
    print(f"  studies: {meta['study'].nunique()}  tissues: {meta['tissue'].nunique()}")
    gmt = load_gmt(GMT)
    go_idx = go_index(gmt)

    print("[2/4] ASAT positive control")
    # The PI baits must be rankable even when they fail the expression filter;
    # their low prevalence is itself a headline result, not a reason to drop them.
    baits_present = [g for g in ASAT.values() if g in raw.index]
    extra = [g for g in baits_present if g not in mat.index]
    if extra:
        print(f"  force-including {len(extra)} bait gene(s) that fail the filter: {extra}")
        mat_asat = pd.concat([mat, raw.loc[extra]])
    else:
        mat_asat = mat
    prevalence, recovery, asat_extra = benchmark_asat(mat_asat, raw, meta, go_idx, rng)
    prevalence.to_csv(OUT / "asat_expression_prevalence.csv", index=False, encoding="utf-8-sig")
    if isinstance(recovery, pd.DataFrame) and not recovery.empty:
        recovery.to_csv(OUT / "asat_bait_recovery.csv", index=False, encoding="utf-8-sig")
    if isinstance(asat_extra, tuple):
        cand, asat_sum = asat_extra
        cand.to_csv(OUT / "asat_top50_candidates.csv", index=False, encoding="utf-8-sig")
    else:
        asat_sum = asat_extra

    print("[3/4] GO pathway benchmark")
    go_res = benchmark_go(mat, meta, gmt, rng)
    pw, go_sum, glob = go_res
    if not pw.empty:
        pw.to_csv(OUT / "go_pathway_auroc_by_method.csv", index=False, encoding="utf-8-sig")
        glob.to_csv(OUT / "go_global_auroc.csv", index=False, encoding="utf-8-sig")

    print("[4/4] technical-artefact leakage")
    art_df, top_df, art_sum = benchmark_artifact(mat, meta, rng)
    art_df.to_csv(OUT / "artifact_leakage.csv", index=False, encoding="utf-8-sig")
    top_df.to_csv(OUT / "artifact_top_edge_profile.csv", index=False,
                  encoding="utf-8-sig")

    summary = {
        "task": "T15 co-expression engine on 260 real AWS tomato samples",
        "matrix": {"genes_expressed": int(mat.shape[0]), "samples": int(mat.shape[1]),
                   "genes_total": int(raw.shape[0]),
                   "filter": "TPM>=1 in >=10 samples"},
        "metadata": {"n_studies": int(meta["study"].nunique()),
                     "n_tissues": int(meta["tissue"].nunique()),
                     "studies_with_ge4": int((meta["study"].value_counts() >= 4).sum())},
        "asat": asat_sum,
        "go": go_sum,
        "artifact": art_sum,
        "seed": args.seed,
        "runtime_seconds": round(time.time() - t0, 1),
    }
    (OUT / "coexpr_benchmark_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nwrote {OUT}  ({summary['runtime_seconds']}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
