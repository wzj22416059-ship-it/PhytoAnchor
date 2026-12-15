#!/usr/bin/env python
"""T17 M4 co-expression benchmarks on the real 260-sample tomato matrix.

Reproduces the T15 GO pair sample and the T15 500k random-pair artifact sample
(same seed 2026, same code path), then scores:

* the T15 estimators M0..M3b (sanity check against T15's published numbers),
* M4a tech-covariate residual (protocol + chloroplast + rRNA + map rate + GC),
* M4b weighted Fisher-z consensus of M2 and M3 (w=0.25/0.5/0.75),
* M4c within-organ M3 for leaf-only and fruit-only subcohorts.

Also audits the ITAG4.0 `Solyc12g006*` band for SlASAT1 and re-scores the
ASAT2/3/4 bait module under the M4 estimators.

CLI
---
    python scripts/sandbox/coexpr/run_m4_benchmarks.py
"""

from __future__ import annotations

import argparse
import json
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
    load_expression,
    load_metadata,
    mutual_rank,
    pair_corr,
    percentile_from_rank,
    rank_of,
    residualize_technical,
    standardize_rows,
)
from scripts.sandbox.coexpr.m4_engine import (  # noqa: E402
    WithinOrganM3,
    combine_fisher,
    combine_rank_consensus,
    m4a_standardized,
)
from scripts.sandbox.coexpr.run_coexpr_benchmarks import (  # noqa: E402
    ARTIFACT_GENES,
    ASAT,
    MAX_PAIRS_PER_PATHWAY,
    MIN_PATHWAY_GENES,
    TOP_EDGES,
    go_index,
    load_gmt,
)

TPM = REPO_ROOT / "data" / "pilot_260" / "tomato_full_tpm_matrix.tsv.gz"
QC = REPO_ROOT / "data" / "pilot_260" / "tomato_full_qc_fingerprints.csv"
CANON = REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
GMT = REPO_ROOT / "data" / "reference" / "tomato_itag4_go.gmt"
OUT = REPO_ROOT / "tasks" / "inbox" / "T17_coexpr_m4_and_cohort"

M4_NAMES = [
    "M4a_tech_residual",
    "M4b_dual_consensus_w50",
    "M4b_dual_consensus_w25",
    "M4b_dual_consensus_w75",
    "M4b_rank_consensus",
    "M4c_organ_leaf",
    "M4c_organ_fruit",
]
ALL_METHODS = list(METHOD_NAMES) + M4_NAMES
# rank-consensus is an ordering score, not a correlation: its GO AUROC is valid
# (AUROC only needs an ordering) but the |r|>=0.5 attenuation metric needs a
# correlation scale, so it is excluded from the artifact-table / Pareto column.
ARTIFACT_METHODS = [m for m in ALL_METHODS if m != 'M4b_rank_consensus']


# ---------------------------------------------------------------------------
def build_go_pairs(mat: pd.DataFrame, gmt: dict, rng: np.random.Generator):
    """Exact copy of the T15 sampling loop (same rng consumption order)."""
    genes = list(mat.index)
    gpos = {g: i for i, g in enumerate(genes)}
    usable: dict[str, list[str]] = {}
    for gid, rec in gmt.items():
        mem = [g for g in rec["genes"] if g in gpos]
        if len(mem) >= MIN_PATHWAY_GENES:
            usable[gid] = mem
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
    return (usable, np.concatenate(pair_i), np.concatenate(pair_j),
            np.concatenate(pair_lab), np.concatenate(pair_path))


def per_pathway_auroc(r: np.ndarray, lab: np.ndarray, path: np.ndarray,
                      usable: dict) -> dict[str, float]:
    out = {}
    for gid in usable:
        sel = path == gid
        out[gid] = auroc(r[sel & (lab == 1)], r[sel & (lab == 0)])
    return out


def artifact_metrics(r_raw: np.ndarray, r_part: np.ndarray) -> dict:
    ok = np.isfinite(r_raw)
    strong = ok & (np.abs(r_raw) >= 0.5)
    att = edge_attenuation(r_raw[strong], r_part[strong])
    att = att[np.isfinite(att)]
    return {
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
    }


# ---------------------------------------------------------------------------
def slasat1_audit(raw: pd.DataFrame, gmt: dict) -> tuple[pd.DataFrame, dict]:
    go_map: dict[str, list[str]] = {}
    for gid, rec in gmt.items():
        for g in rec["genes"]:
            go_map.setdefault(g, []).append(f"{gid}|{rec['name'].split('|')[-1]}")
    go_0016747 = set(gmt.get("GO:0016747", {}).get("genes", []))
    band = sorted(g for g in raw.index if str(g).startswith("Solyc12g006"))
    rows = []
    for g in band:
        v = raw.loc[g]
        rows.append({
            "gene_id": g,
            "n_tpm_gt0": int((v > 0).sum()),
            "n_tpm_ge1": int((v >= 1).sum()),
            "median_tpm": round(float(v.median()), 3),
            "mean_tpm": round(float(v.mean()), 2),
            "max_tpm": round(float(v.max()), 2),
            "in_GO_0016747": bool(g in go_0016747),
            "go_terms": ";".join(go_map.get(g, [])[:6]) or "NA",
        })
    df = pd.DataFrame(rows)
    target = ASAT["SlASAT1"]
    info = {
        "target_id": target,
        "target_in_matrix": bool(target in raw.index),
        "target_in_gmt_genes": bool(any(target in rec["genes"] for rec in gmt.values())),
        "target_in_GO_0016747": bool(target in go_0016747),
        "band_prefix": "Solyc12g006",
        "band_genes_in_matrix": int(len(band)),
        "band_genes_in_GO_0016747": int(df["in_GO_0016747"].sum()) if len(df) else 0,
        "band_GO_0016747_ids": df[df["in_GO_0016747"]]["gene_id"].tolist() if len(df) else [],
        "go_0016747_total_genes": int(len(go_0016747)),
        "caveat": ("candidates are CANDIDATE_PENDING_BLAST: an ID in the same "
                   "band with an acyltransferase annotation is not SlASAT1 until "
                   "verified by sequence homology"),
    }
    return df, info


# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    t_start = time.time()

    print("[1/5] load matrix + metadata")
    raw = load_expression(TPM)
    mat = filter_expressed(raw, min_tpm=1.0, min_samples=10)
    meta = load_metadata(QC, CANON, list(mat.columns))
    gmt = load_gmt(GMT)
    go_idx = go_index(gmt)
    print(f"  {raw.shape[0]} genes -> {mat.shape[0]} expressed x {mat.shape[1]} samples")
    print(f"  tissues_v2: {meta['tissue_v2'].value_counts().to_dict()}")

    # ---- shared M4a matrix (on the expressed matrix) ----
    print("[2/5] M4a residualised ranks")
    Z4a = m4a_standardized(mat, meta)

    # ---- organ models ----
    organ_leaf = WithinOrganM3(mat, meta, "leaf", 4)
    organ_fruit = WithinOrganM3(mat, meta, "fruit", 4)
    print(f"  leaf  organ: studies={organ_leaf.n_studies} samples={organ_leaf.n_samples}")
    print(f"  fruit organ: studies={organ_fruit.n_studies} samples={organ_fruit.n_samples}")

    # ---- GO pairs: exact T15 loop ----
    print("[3/5] GO pathway benchmark (reproducing T15 pair sample)")
    usable, pi, pj, lab, path = build_go_pairs(mat, gmt, rng)
    print(f"  pathways={len(usable)} pairs={len(pi):,}")

    go_pairs: dict[str, np.ndarray] = {}
    for m in METHOD_NAMES:
        go_pairs[m] = compute_method(m, mat, meta, pi, pj).r
    go_pairs["M4a_tech_residual"] = pair_corr(Z4a, pi, pj)
    go_pairs["M4b_dual_consensus_w50"] = combine_fisher(
        go_pairs["M2_global_spearman"], go_pairs["M3_phytoanchor_within_study_meta"], 0.5)
    go_pairs["M4b_dual_consensus_w25"] = combine_fisher(
        go_pairs["M2_global_spearman"], go_pairs["M3_phytoanchor_within_study_meta"], 0.25)
    go_pairs["M4b_dual_consensus_w75"] = combine_fisher(
        go_pairs["M2_global_spearman"], go_pairs["M3_phytoanchor_within_study_meta"], 0.75)
    go_pairs["M4b_rank_consensus"] = combine_rank_consensus(
        go_pairs["M2_global_spearman"], go_pairs["M3_phytoanchor_within_study_meta"])
    go_pairs["M4c_organ_leaf"] = organ_leaf.pair_corr(pi, pj)
    go_pairs["M4c_organ_fruit"] = organ_fruit.pair_corr(pi, pj)

    pw = pd.DataFrame({"pathway_id": list(usable)})
    pw["pathway_name"] = [gmt[g]["name"].split("|")[-1][:80] for g in usable]
    pw["n_genes"] = [len(usable[g]) for g in usable]
    global_auroc = {}
    median_auroc = {}
    mean_auroc = {}
    for m in ALL_METHODS:
        r = go_pairs[m]
        vals = per_pathway_auroc(r, lab, path, usable)
        pw[m] = [vals[g] for g in usable]
        global_auroc[m] = round(auroc(r[lab == 1], r[lab == 0]), 5)
        median_auroc[m] = round(float(np.nanmedian(pw[m])), 5)
        mean_auroc[m] = round(float(np.nanmean(pw[m])), 5)
    pw.to_csv(OUT / "m4_go_pathway_auroc.csv", index=False, encoding="utf-8-sig")

    # sanity check against T15
    t15 = json.loads((REPO_ROOT / "tasks" / "inbox" / "T15_coexpression_260" /
                      "coexpr_benchmark_summary.json").read_text(encoding="utf-8"))
    sanity = {
        "T15_M0_median": t15["go"]["per_pathway_median"]["M0_naive_tpm_pearson"],
        "recomputed_M0_median": median_auroc["M0_naive_tpm_pearson"],
        "T15_M2_median": t15["go"]["per_pathway_median"]["M2_global_spearman"],
        "recomputed_M2_median": median_auroc["M2_global_spearman"],
        "T15_M3_median": t15["go"]["per_pathway_median"]["M3_phytoanchor_within_study_meta"],
        "recomputed_M3_median": median_auroc["M3_phytoanchor_within_study_meta"],
    }
    print("  T15 sanity:", json.dumps(sanity))

    # paired Wilcoxon across the same 421 pathways: every M4 method vs every
    # T15 method, plus pairwise among the M4 variants
    wy = []
    pairs_to_test = [(a, b) for a in M4_NAMES for b in METHOD_NAMES]
    pairs_to_test += [(M4_NAMES[i], M4_NAMES[j])
                      for i in range(len(M4_NAMES)) for j in range(i + 1, len(M4_NAMES))]
    for a, b in pairs_to_test:
        x = pw[a].to_numpy(float)
        y = pw[b].to_numpy(float)
        ok = np.isfinite(x) & np.isfinite(y)
        if ok.sum() < 8:
            continue
        p = wilcoxon(x[ok], y[ok], alternative="two-sided").pvalue
        wy.append({
            "comparison": f"{a} vs {b}",
            "n_pathways": int(ok.sum()),
            "median_a": round(float(np.median(x[ok])), 5),
            "median_b": round(float(np.median(y[ok])), 5),
            "median_delta": round(float(np.median(x[ok] - y[ok])), 5),
            "mean_a": round(float(np.mean(x[ok])), 5),
            "mean_b": round(float(np.mean(y[ok])), 5),
            "mean_delta": round(float(np.mean(x[ok] - y[ok])), 5),
            "wilcoxon_p_two_sided": float(f"{p:.6g}"),
            "a_better_pathways": int((x[ok] > y[ok]).sum()),
            "a_worse_pathways": int((x[ok] < y[ok]).sum()),
        })

    # ---- artifact leakage: exact T15 500k pair sample ----
    print("[4/5] artifact leakage (reproducing T15 pair sample)")
    genes = list(mat.index)
    n = len(genes)
    pi2 = rng.integers(0, n, 500_000)
    pj2 = rng.integers(0, n, 500_000)
    keep = pi2 != pj2
    pi2, pj2 = pi2[keep], pj2[keep]
    print(f"  random pairs: {len(pi2):,}")

    # T15 partial reference (protocol + chloro + rrna + study dummies)
    Z_part_full = standardize_rows(
        residualize_technical(mat, meta, include_study=True))
    r_part_full = (Z_part_full[pi2] * Z_part_full[pj2]).sum(axis=1)
    Z_part_leaf = standardize_rows(
        residualize_technical(mat.loc[:, meta["tissue_v2"].to_numpy() == "leaf"],
                              meta.loc[meta["tissue_v2"].to_numpy() == "leaf"]
                              .reset_index(drop=True), include_study=True))
    Z_part_fruit = standardize_rows(
        residualize_technical(mat.loc[:, meta["tissue_v2"].to_numpy() == "fruit"],
                              meta.loc[meta["tissue_v2"].to_numpy() == "fruit"]
                              .reset_index(drop=True), include_study=True))
    r_part_leaf = (Z_part_leaf[pi2] * Z_part_leaf[pj2]).sum(axis=1)
    r_part_fruit = (Z_part_fruit[pi2] * Z_part_fruit[pj2]).sum(axis=1)

    art_rows = []
    for m in ARTIFACT_METHODS:
        if m.startswith("M4c_organ_leaf"):
            r = organ_leaf.pair_corr(pi2, pj2)
            rp = r_part_leaf
        elif m.startswith("M4c_organ_fruit"):
            r = organ_fruit.pair_corr(pi2, pj2)
            rp = r_part_fruit
        elif m == "M4a_tech_residual":
            r = pair_corr(Z4a, pi2, pj2)
            rp = r_part_full
        elif m.startswith("M4b_"):
            # recompute M2/M3 on artifact pairs (not the GO pair values)
            r = None
            rp = r_part_full
        else:
            r = compute_method(m, mat, meta, pi2, pj2).r
            rp = r_part_full
        if r is None:
            r2 = compute_method("M2_global_spearman", mat, meta, pi2, pj2).r
            r3 = compute_method("M3_phytoanchor_within_study_meta", mat, meta, pi2, pj2).r
            if m == "M4b_dual_consensus_w50":
                r = combine_fisher(r2, r3, 0.5)
            elif m == "M4b_dual_consensus_w25":
                r = combine_fisher(r2, r3, 0.25)
            elif m == "M4b_dual_consensus_w75":
                r = combine_fisher(r2, r3, 0.75)
            elif m == "M4b_rank_consensus":
                r = combine_rank_consensus(r2, r3)
            else:
                raise ValueError(m)
        rec = {"method": m}
        rec.update(artifact_metrics(r, rp))
        art_rows.append(rec)
    art = pd.DataFrame(art_rows)
    art.to_csv(OUT / "m4_artifact_leakage.csv", index=False, encoding="utf-8-sig")

    # ---- ASAT module under M4 ----
    print("[5/5] ASAT module + SlASAT1 locus audit")
    baits_present = [g for g in ASAT.values() if g in raw.index]
    extra = [g for g in baits_present if g not in mat.index]
    mat_asat = pd.concat([mat, raw.loc[extra]]) if extra else mat
    module = [g for g in ASAT.values() if g in mat_asat.index]
    gpos_asat = {g: i for i, g in enumerate(mat_asat.index)}
    all_idx = np.arange(len(mat_asat))
    Z4a_asat = m4a_standardized(mat_asat, meta)

    def asat_rec(method: str) -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
        rows = []
        tables: dict[str, np.ndarray] = {}
        for bait in module:
            bi = gpos_asat[bait]
            ii = np.full(len(mat_asat), bi)
            if method in METHOD_NAMES:
                r = compute_method(method, mat_asat, meta, ii, all_idx).r
            elif method == "M4a_tech_residual":
                r = pair_corr(Z4a_asat, ii, all_idx)
            elif method.startswith("M4b_"):
                r2 = compute_method("M2_global_spearman", mat_asat, meta, ii, all_idx).r
                r3 = compute_method("M3_phytoanchor_within_study_meta", mat_asat,
                                    meta, ii, all_idx).r
                if method == "M4b_dual_consensus_w50":
                    r = combine_fisher(r2, r3, 0.5)
                elif method == "M4b_rank_consensus":
                    r = combine_rank_consensus(r2, r3)
                elif method == "M4b_dual_consensus_w25":
                    r = combine_fisher(r2, r3, 0.25)
                else:
                    r = combine_fisher(r2, r3, 0.75)
            elif method == "M4c_organ_leaf":
                r = WithinOrganM3(mat_asat, meta, "leaf", 4).pair_corr(ii, all_idx)
            elif method == "M4c_organ_fruit":
                r = WithinOrganM3(mat_asat, meta, "fruit", 4).pair_corr(ii, all_idx)
            else:
                raise ValueError(method)
            r = np.asarray(r, dtype=float).copy()
            r[bi] = np.nan
            partners = [gpos_asat[g] for g in module if g != bait]
            ranks, _ = rank_of(r, partners)
            rows.append({
                "method": method, "bait": bait, "n_partners": len(partners),
                "mutual_rank": round(mutual_rank(ranks), 1),
                "mean_percentile": round(float(np.mean(
                    [percentile_from_rank(x, len(mat_asat)) for x in ranks])), 5),
                "auroc_recovery": round(auroc_from_ranks(ranks, len(mat_asat)), 5),
                "partner_ranks": ";".join(str(int(x)) for x in ranks),
                "n_genes_ranked": len(mat_asat),
            })
            tables[bait] = r
        return pd.DataFrame(rows), tables

    asat_methods = ["M0_naive_tpm_pearson", "M1_log2_pearson", "M2_global_spearman",
                    "M3_phytoanchor_within_study_meta", "M3b_protocol_clean",
                    "M4a_tech_residual", "M4b_dual_consensus_w50",
                    "M4c_organ_leaf", "M4c_organ_fruit"]
    rec_frames, tables_by = [], {}
    for m in asat_methods:
        df, tables = asat_rec(m)
        rec_frames.append(df)
        tables_by[m] = tables
    asat_rec_df = pd.concat(rec_frames, ignore_index=True)
    asat_rec_df.to_csv(OUT / "asat_m4_bait_recovery.csv", index=False,
                       encoding="utf-8-sig")

    # top-50 candidates under the best M4 method (by mean percentile over baits)
    m4_candidates = ["M4a_tech_residual", "M4b_dual_consensus_w50",
                     "M4c_organ_leaf", "M4c_organ_fruit"]
    best_m4 = max(m4_candidates, key=lambda m: float(
        asat_rec_df[asat_rec_df["method"] == m]["mean_percentile"].mean()))
    m0_tabs = tables_by["M0_naive_tpm_pearson"]
    m3_tabs = tables_by["M3_phytoanchor_within_study_meta"]
    best_tabs = tables_by[best_m4]
    ranks_best, ranks_m0, ranks_m3 = [], [], []
    for bait in module:
        ranks_best.append(pd.Series(
            rank_of(best_tabs[bait], np.arange(len(mat_asat)))[0],
            index=mat_asat.index))
        ranks_m0.append(pd.Series(
            rank_of(m0_tabs[bait], np.arange(len(mat_asat)))[0],
            index=mat_asat.index))
        ranks_m3.append(pd.Series(
            rank_of(m3_tabs[bait], np.arange(len(mat_asat)))[0],
            index=mat_asat.index))
    mean_best = pd.concat(ranks_best, axis=1).mean(axis=1)
    mean_m0 = pd.concat(ranks_m0, axis=1).mean(axis=1)
    mean_m3 = pd.concat(ranks_m3, axis=1).mean(axis=1)
    cand = pd.DataFrame({
        "gene_id": mean_best.index,
        "mean_rank_best_M4": mean_best.values,
        "mean_rank_M0": mean_m0.values,
        "mean_rank_M3": mean_m3.values,
    })
    cand["rank_gain_bestM4_vs_M0"] = cand["mean_rank_M0"] - cand["mean_rank_best_M4"]
    cand = cand[~cand["gene_id"].isin(module)]
    cand = cand.sort_values("mean_rank_best_M4", kind="stable").head(50).reset_index(drop=True)
    cand["rank_M4"] = np.arange(1, len(cand) + 1)
    cand["best_M4_method"] = best_m4
    cand["go_terms"] = [(";".join(go_idx.get(g, [])[:4]) or "NA") for g in cand["gene_id"]]
    cand["is_known_asat"] = cand["gene_id"].isin(module)
    cand = cand[["rank_M4", "gene_id", "mean_rank_best_M4", "mean_rank_M0",
                 "mean_rank_M3", "rank_gain_bestM4_vs_M0", "best_M4_method",
                 "go_terms", "is_known_asat"]]
    cand.to_csv(OUT / "asat_m4_top50_candidates.csv", index=False,
                encoding="utf-8-sig")

    # SlASAT1 locus audit
    audit_df, audit_info = slasat1_audit(raw, gmt)
    audit_df.to_csv(OUT / "slasat1_itag4_locus_audit.csv", index=False,
                    encoding="utf-8-sig")

    # ---- Pareto evaluation ----
    pareto = []
    for m in ARTIFACT_METHODS:
        pareto.append({
            "method": m,
            "go_median_auroc_n421": median_auroc[m],
            "go_mean_auroc_n421": mean_auroc[m],
            "go_global_auroc_n151696": global_auroc[m],
            "artifact_frac_technical_n500k": float(
                art.set_index("method").loc[m, "frac_technical_strong"])
            if pd.notna(art.set_index("method").loc[m, "frac_technical_strong"]) else None,
            "artifact_n_strong": int(art.set_index("method").loc[m, "n_strong_edges"]),
        })
    ptab = pd.DataFrame(pareto)

    # Pareto frontier: higher GO, lower artifact fraction. Reported under BOTH
    # GO aggregations (median and mean) because they can disagree on the frontier.
    def _frontier(col: str) -> list[str]:
        out = []
        for i, row in ptab.iterrows():
            dom = False
            for j, other in ptab.iterrows():
                if i == j:
                    continue
                if (other[col] >= row[col]
                        and other["artifact_frac_technical_n500k"]
                        <= row["artifact_frac_technical_n500k"]
                        and (other[col] > row[col]
                             or other["artifact_frac_technical_n500k"]
                             < row["artifact_frac_technical_n500k"])):
                    dom = True
                    break
            if not dom:
                out.append(row["method"])
        return out

    def _dominates(a: str, b: str, col: str) -> bool:
        ra = ptab[ptab["method"] == a].iloc[0]
        rb = ptab[ptab["method"] == b].iloc[0]
        return bool(
            ra[col] >= rb[col]
            and ra["artifact_frac_technical_n500k"] <= rb["artifact_frac_technical_n500k"]
            and (ra[col] > rb[col]
                 or ra["artifact_frac_technical_n500k"] < rb["artifact_frac_technical_n500k"]))

    frontier_median = _frontier("go_median_auroc_n421")
    frontier_mean = _frontier("go_mean_auroc_n421")
    m2 = ptab[ptab["method"] == "M2_global_spearman"].iloc[0]
    m3 = ptab[ptab["method"] == "M3_phytoanchor_within_study_meta"].iloc[0]
    target_pass = []
    for _, row in ptab.iterrows():
        if (row["go_median_auroc_n421"] >= m2["go_median_auroc_n421"]
                and row["artifact_frac_technical_n500k"] <= 0.12):
            target_pass.append({
                "method": row["method"],
                "go_median": row["go_median_auroc_n421"],
                "go_mean": row["go_mean_auroc_n421"],
                "global_auroc": row["go_global_auroc_n151696"],
                "artifact_frac": row["artifact_frac_technical_n500k"],
                "ge_M2_median": bool(row["go_median_auroc_n421"] >= m2["go_median_auroc_n421"]),
                "ge_M2_mean": bool(row["go_mean_auroc_n421"] >= m2["go_mean_auroc_n421"]),
                "ge_M3_median": bool(row["go_median_auroc_n421"] >= m3["go_median_auroc_n421"]),
                "ge_M3_mean": bool(row["go_mean_auroc_n421"] >= m3["go_mean_auroc_n421"]),
                "dominates_M2_median": _dominates(row["method"], "M2_global_spearman",
                                                  "go_median_auroc_n421"),
                "dominates_M3_median": _dominates(row["method"], "M3_phytoanchor_within_study_meta",
                                                  "go_median_auroc_n421"),
                "dominates_M2_mean": _dominates(row["method"], "M2_global_spearman",
                                                "go_mean_auroc_n421"),
                "dominates_M3_mean": _dominates(row["method"], "M3_phytoanchor_within_study_meta",
                                                "go_mean_auroc_n421"),
            })

    summary = {
        "task": "T17 M4 co-expression Pareto + SlASAT1 audit + ASAT re-score",
        "matrix": {"genes_expressed": int(mat.shape[0]), "samples": int(mat.shape[1])},
        "seed": args.seed,
        "t15_sanity": sanity,
        "go": {
            "n_pathways": int(len(usable)),
            "n_pairs": int(len(pi)),
            "per_pathway_median_auroc_n421": median_auroc,
            "per_pathway_mean_auroc_n421": mean_auroc,
            "global_auroc_n151696": global_auroc,
            "paired_wilcoxon": wy,
        },
        "artifact": {
            "n_random_pairs": int(len(pi2)),
            "definition": ("strong edge |r|>=0.5; technical when partialling "
                           "out protocol+chloro+rrna+study (T15 reference) "
                           "removes >50% of |r|"),
            "rows": art.to_dict("records"),
        },
        "m4c": {"leaf": organ_leaf.info(), "fruit": organ_fruit.info()},
        "pareto": {
            "table": pareto,
            "frontier_go_median": frontier_median,
            "frontier_go_mean": frontier_mean,
            "M2_reference": {"go_median": float(m2["go_median_auroc_n421"]),
                             "go_mean": float(m2["go_mean_auroc_n421"]),
                             "artifact_frac": float(m2["artifact_frac_technical_n500k"])},
            "M3_reference": {"go_median": float(m3["go_median_auroc_n421"]),
                             "go_mean": float(m3["go_mean_auroc_n421"]),
                             "artifact_frac": float(m3["artifact_frac_technical_n500k"])},
            "target_pass_vs_M2_median_artifact_le_0.12": target_pass,
            "dominance_question": ("does any M4 dominate both M2 and M3 on "
                                   "GO + artifact frac? See target_pass booleans"),
        },
        "asat": {
            "module": module,
            "baits_present": baits_present,
            "best_m4_method": best_m4,
            "recovery_table": asat_rec_df.to_dict("records"),
        },
        "slasat1": audit_info,
        "rank_consensus_note": ("M4b_rank_consensus is a min-percentile ordering "
                                "score, not a correlation; its GO AUROC is reported "
                                "but it is excluded from the attenuation/Pareto table."),
        "runtime_seconds": round(time.time() - t_start, 1),
    }
    (OUT / "m4_coexpr_pareto_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nwrote {OUT}  ({summary['runtime_seconds']}s)")
    print("Pareto frontier (GO median):", frontier_median)
    print("Pareto frontier (GO mean):", frontier_mean)
    print("target pass:", [t["method"] for t in target_pass])
    print("best M4 for ASAT top50:", best_m4)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
