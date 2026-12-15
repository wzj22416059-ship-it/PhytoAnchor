#!/usr/bin/env python
"""T18 (v2, audit-revised) co-expression audit & independent replication.

Implements the five red-team corrections without merging the two cohorts:

* M3 zero-variance fix (``nan_mask``) vs legacy zero-fill on 421 GO pathways and
  low-expression modules (ASAT2/3/4, 12-gene carotenoid/ripening module).
* Matched-K (23,878 / 10,000) three-axis evaluation on the AWS-260 matrix:
  Axis A technical-only partial, Axis B study-partial (inter-study), Axis C
  independent external replication on GSE151451.
* GSE151451 (507 >=50k-read samples, CPM) kept completely separate from AWS-260;
  frozen AWS edges + signs are tested for sign concordance / replication.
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
    R_CLIP,
    auroc,
    auroc_from_ranks,
    corr_within_study,
    edge_attenuation,
    filter_expressed,
    fisher_aggregate,
    load_expression,
    load_metadata,
    mutual_rank,
    pair_corr,
    percentile_from_rank,
    rank_of,
    rank_rows,
    residualize_technical,
    standardize_rows,
    study_weight,
)
from scripts.sandbox.coexpr.m4_engine import combine_fisher  # noqa: E402
from scripts.sandbox.coexpr.joint_engine import (  # noqa: E402
    counts_to_cpm,
    load_gse151451_counts,
)
from scripts.sandbox.coexpr.run_m4_benchmarks import (  # noqa: E402
    build_go_pairs,
    load_gmt,
    per_pathway_auroc,
)

TPM = REPO_ROOT / "data" / "pilot_260" / "tomato_full_tpm_matrix.tsv.gz"
GSE = REPO_ROOT / "data" / "pilot_260" / "GSE151451_processed_ind-count.tsv.gz"
QC = REPO_ROOT / "data" / "pilot_260" / "tomato_full_qc_fingerprints.csv"
CANON = REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
GMT = REPO_ROOT / "data" / "reference" / "tomato_itag4_go.gmt"
OUT = REPO_ROOT / "tasks" / "inbox" / "T18_joint_767_coexpr"

CAROTENOID = {
    "PSY1": "Solyc03g031860", "PDS": "Solyc03g123760",
    "ZDS": "Solyc01g097810", "CRTISO": "Solyc10g081650",
    "LCYE": "Solyc12g008980", "CYCB": "Solyc06g074240",
    "CCD4B": "Solyc08g075490", "RIN": "Solyc05g012020",
    "NOR": "Solyc10g006880", "FUL1": "Solyc06g069430",
    "TAGL1": "Solyc07g055920", "SlDML2": "Solyc10g083630",
}
CAROTENOID_ABSENT = {"SGR1": "Solyc08g080090", "Z-ISO": "Solyc12g098710"}
ASAT = {
    "SlASAT2": "Solyc04g012020", "SlASAT3": "Solyc11g067270",
    "SlASAT4": "Solyc01g105580",
}
WEIGHTS = {"M4b_w25": 0.25, "M4b_w50": 0.50, "M4b_w75": 0.75}
REQUIRED_REPL_METHODS = ["M2", "M3_fix", "M4b_w25_fix", "M4b_w50_fix"]
MATCHED_METHODS = ["M2", "M3_fix", "M4b_w25_fix", "M4b_w50_fix", "M4b_w75_fix"]


# ---------------------------------------------------------------------------
def top_k_indices(r: np.ndarray, k: int) -> np.ndarray:
    """Indices of the top-k |r| finite values (stable descending)."""
    r = np.asarray(r, dtype=float)
    finite = np.where(np.isfinite(r))[0]
    if len(finite) == 0:
        return np.array([], dtype=int)
    order = finite[np.argsort(-np.abs(r[finite]), kind="stable")]
    return order[: min(int(k), len(order))]


def matched_k_metrics(r_raw: np.ndarray, r_part_a: np.ndarray,
                      r_part_b: np.ndarray, k: int) -> dict:
    r_raw = np.asarray(r_raw, dtype=float)
    sel = top_k_indices(r_raw, k)
    if len(sel) == 0:
        return {"n_edges": 0}
    r = r_raw[sel]
    abs_r = np.abs(r)
    out = {
        "n_edges": int(len(sel)),
        "median_abs_r": round(float(np.median(abs_r)), 4),
    }
    for tag, rp_all in (("A", r_part_a), ("B", r_part_b)):
        rp = np.asarray(rp_all, dtype=float)[sel]
        ok = np.isfinite(rp) & np.isfinite(r)
        att = edge_attenuation(r[ok], rp[ok]) if ok.any() else np.array([])
        out[f"axis{tag}_n"] = int(ok.sum())
        out[f"axis{tag}_median_attenuation"] = (
            round(float(np.median(att)), 4) if len(att) else None)
        if tag == "A":
            out["axisA_frac_technical_only_gt0.5"] = (
                round(float((att > 0.5).mean()), 4) if len(att) else None)
        else:
            out["axisB_frac_interstudy_gt0.5"] = (
                round(float((att > 0.5).mean()), 4) if len(att) else None)
        out[f"axis{tag}_frac_vanished"] = (
            round(float((np.abs(rp[ok]) < 0.3).mean()), 4) if ok.any() else None)
    return out


def replication_metrics(r_aws: np.ndarray, r_ext: np.ndarray) -> dict:
    r_aws = np.asarray(r_aws, dtype=float)
    r_ext = np.asarray(r_ext, dtype=float)
    ok = np.isfinite(r_ext) & np.isfinite(r_aws)
    if not ok.any():
        return {"n_tested": 0, "sign_concordance_rate": None,
                "replication_rate": None,
                "median_external_abs_r_replicated": None,
                "median_external_abs_r_all": None}
    a = r_aws[ok]
    e = r_ext[ok]
    concord = (a * e) > 0
    replicated = concord & (np.abs(e) >= 0.3)
    return {
        "n_tested": int(ok.sum()),
        "sign_concordance_rate": round(float(concord.mean()), 5),
        "replication_rate": round(float(replicated.mean()), 5),
        "median_external_abs_r_replicated": (
            round(float(np.median(np.abs(e[replicated]))), 4)
            if replicated.any() else None),
        "median_external_abs_r_all": round(float(np.median(np.abs(e))), 4),
    }


def recovery_summary(r_bait: np.ndarray, bait_ids: list[str],
                     module_ids: list[str], gene_list: list[str]) -> dict:
    """Mean rank percentile / mutual rank / AUROC over all baits in a module."""
    gpos = {g: i for i, g in enumerate(gene_list)}
    n = len(gene_list)
    pcts, mrs, aucs = [], [], []
    for bi, bait in enumerate(bait_ids):
        r = np.asarray(r_bait[bi], dtype=float).copy()
        r[gpos[bait]] = np.nan
        partners = [gpos[g] for g in module_ids if g != bait]
        ranks, _ = rank_of(r, partners)
        pcts.append(float(np.mean([percentile_from_rank(x, n) for x in ranks])))
        mrs.append(mutual_rank(ranks))
        aucs.append(auroc_from_ranks(ranks, n))
    return {
        "n_baits": len(bait_ids),
        "mean_percentile": round(float(np.mean(pcts)), 5) if pcts else None,
        "mean_mutual_rank": round(float(np.mean(mrs)), 1) if mrs else None,
        "mean_auroc_recovery": round(float(np.mean(aucs)), 5) if aucs else None,
    }


def bait_corr_within_study(mat: pd.DataFrame, meta: pd.DataFrame,
                           bait_idx: np.ndarray, zero_var_mode: str,
                           weighting: str = "linear_df",
                           min_n: int = 4,
                           min_valid_studies: int = 2) -> np.ndarray:
    """Bait-vs-all-genes within-study Fisher-z, with M3 zero-var handling.

    Returns (n_baits, n_genes). Mirrors ``corr_within_study`` exactly but
    evaluates all targets in one matrix multiply per study.
    """
    X = mat.to_numpy(dtype=np.float64)
    studies = meta["study"].astype(str).to_numpy()
    nb, ng = len(bait_idx), X.shape[0]
    acc = np.zeros((nb, ng), dtype=np.float64)
    wsum = np.zeros((nb, ng), dtype=np.float64)
    nvalid = np.zeros((nb, ng), dtype=np.int16)
    used = 0
    for s in pd.unique(studies):
        idx = np.where(studies == s)[0]
        if len(idx) < min_n:
            continue
        Xs_raw = X[:, idx]
        if zero_var_mode == "nan_mask":
            valid = np.ptp(Xs_raw, axis=1) > 0
            ok = valid[bait_idx][:, None] & valid[None, :]
        else:
            ok = None
        Z = standardize_rows(rank_rows(Xs_raw))
        r = Z[bait_idx] @ Z.T
        w = study_weight(len(idx), weighting)
        z = np.arctanh(np.clip(r, -R_CLIP, R_CLIP))
        if ok is not None:
            acc += np.where(ok, z * w, 0.0)
            wsum += np.where(ok, w, 0.0)
            nvalid += ok.astype(np.int16)
        else:
            acc += z * w
            wsum += w
            nvalid += 1
        used += 1
    if used == 0:
        return np.full((nb, ng), np.nan)
    min_std = min_valid_studies if zero_var_mode == "nan_mask" else 1
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where((wsum > 0) & (nvalid >= min_std),
                        np.tanh(acc / wsum), np.nan)


# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    print("[1/7] load AWS-260 expressed matrix + metadata")
    raw = load_expression(TPM)
    mat = filter_expressed(raw, min_tpm=1.0, min_samples=10)
    meta = load_metadata(QC, CANON, list(mat.columns))
    gmt = load_gmt(GMT)
    X = mat.to_numpy(dtype=np.float64)
    n_genes = X.shape[0]
    print(f"  raw genes={raw.shape[0]}  expressed={n_genes}  samples={X.shape[1]}  "
          f"studies={meta['study'].nunique()}")

    # zero-variance fraction per study (only studies usable by M3)
    zfracs = []
    for s in pd.unique(meta["study"].to_numpy()):
        idx = np.where(meta["study"].to_numpy() == s)[0]
        if len(idx) < 4:
            continue
        zfracs.append(float((np.ptp(X[:, idx], axis=1) == 0).mean()))
    zero_var_stats = {
        "n_studies_ge4": len(zfracs),
        "per_study_zero_var_fraction_min": round(float(np.min(zfracs)), 4),
        "median": round(float(np.median(zfracs)), 4),
        "mean": round(float(np.mean(zfracs)), 4),
        "max": round(float(np.max(zfracs)), 4),
    }
    print("  zero-variance fraction per study:", zero_var_stats)

    # ------------------------------------------------------------------
    print("[2/7] T15/T17-compatible pair pools (seed %d)" % args.seed)
    rng = np.random.default_rng(args.seed)
    usable, pi, pj, lab, path = build_go_pairs(mat, gmt, rng)
    pi2 = rng.integers(0, n_genes, 500_000)
    pj2 = rng.integers(0, n_genes, 500_000)
    keep = pi2 != pj2
    pi2, pj2 = pi2[keep], pj2[keep]
    print(f"  GO pathways={len(usable)} pairs={len(pi):,} | random pairs={len(pi2):,}")

    print("[3/7] GO benchmark: M3 zero-variance fix (legacy vs nan_mask)")
    Z_rank = standardize_rows(rank_rows(X))
    rM2_go = pair_corr(Z_rank, pi, pj)
    rM3_leg_go, _ = corr_within_study(mat, meta, pi, pj, min_n=4,
                                      weighting="linear_df",
                                      zero_var_mode="legacy_zero_fill")
    rM3_fix_go, _ = corr_within_study(mat, meta, pi, pj, min_n=4,
                                      weighting="linear_df",
                                      zero_var_mode="nan_mask")
    go_methods = {"M2": rM2_go, "M3_legacy": rM3_leg_go, "M3_fix": rM3_fix_go}
    for wname, w in WEIGHTS.items():
        go_methods[f"{wname}_legacy"] = combine_fisher(rM2_go, rM3_leg_go, w)
        go_methods[f"{wname}_fix"] = combine_fisher(rM2_go, rM3_fix_go, w)

    go_pw = pd.DataFrame({"pathway_id": list(usable)})
    go_stats = {}
    for name, r in go_methods.items():
        vals = per_pathway_auroc(r, lab, path, usable)
        col = pd.Series(vals).reindex(list(usable)).to_numpy(float)
        go_pw[name] = col
        go_stats[name] = {
            "median_auroc": round(float(np.nanmedian(col)), 5),
            "mean_auroc": round(float(np.nanmean(col)), 5),
            "global_auroc": round(float(auroc(r[lab == 1], r[lab == 0])), 5),
        }
    print("  GO median:", {k: v["median_auroc"] for k, v in go_stats.items()})

    go_pairs_comp = [("M3_legacy", "M3_fix")]
    for wname in WEIGHTS:
        go_pairs_comp.append((f"{wname}_legacy", f"{wname}_fix"))
    go_wilcox = {}
    for a, b in go_pairs_comp:
        x, y = go_pw[a].to_numpy(float), go_pw[b].to_numpy(float)
        ok = np.isfinite(x) & np.isfinite(y)
        if ok.sum() >= 8:
            p = wilcoxon(x[ok], y[ok], alternative="two-sided").pvalue
            go_wilcox[f"{a}_vs_{b}"] = {
                "n_pathways": int(ok.sum()),
                "median_delta_fix_minus_legacy": round(
                    float(np.median(y[ok] - x[ok])), 5),
                "mean_delta_fix_minus_legacy": round(
                    float(np.mean(y[ok] - x[ok])), 5),
                "wilcoxon_p_two_sided": float(f"{p:.6g}"),
            }

    # ------------------------------------------------------------------
    print("[4/7] module recovery: ASAT2/3/4 + 12-gene carotenoid/ripening")
    module_genes = [v for v in list(ASAT.values()) + list(CAROTENOID.values())
                    if v in raw.index]
    extra = [g for g in module_genes if g not in mat.index]
    mat_mod = pd.concat([mat, raw.loc[extra]]) if extra else mat
    gpos_mod = {g: i for i, g in enumerate(mat_mod.index)}
    asat_ids = [v for v in ASAT.values() if v in gpos_mod]
    carot_ids = [v for v in CAROTENOID.values() if v in gpos_mod]
    bait_ids = asat_ids + carot_ids
    bait_idx = np.array([gpos_mod[b] for b in bait_ids])

    Z_mod = standardize_rows(rank_rows(mat_mod.to_numpy(dtype=np.float64)))
    rM2_bait = Z_mod[bait_idx] @ Z_mod.T
    rM3_leg_bait = bait_corr_within_study(mat_mod, meta, bait_idx,
                                          "legacy_zero_fill")
    rM3_fix_bait = bait_corr_within_study(mat_mod, meta, bait_idx, "nan_mask")
    n_asat = len(asat_ids)
    # split baits back to modules when scoring
    module_specs = [
        ("ASAT_module", asat_ids, asat_ids, rM2_bait[:n_asat],
         rM3_leg_bait[:n_asat], rM3_fix_bait[:n_asat]),
        ("carotenoid_12gene_module", carot_ids, carot_ids,
         rM2_bait[n_asat:], rM3_leg_bait[n_asat:], rM3_fix_bait[n_asat:]),
    ]
    module_rows = []
    for section, m_bait_ids, m_module_ids, r2, r3l, r3f in module_specs:
        variants = {"M2": r2, "M3_legacy": r3l, "M3_fix": r3f}
        for wname, w in WEIGHTS.items():
            variants[f"{wname}_legacy"] = combine_fisher(r2, r3l, w)
            variants[f"{wname}_fix"] = combine_fisher(r2, r3f, w)
        for mname, rmat in variants.items():
            rs = recovery_summary(rmat, m_bait_ids, m_module_ids,
                                  list(mat_mod.index))
            module_rows.append({
                "section": section, "method": mname, "n_units": rs["n_baits"],
                "mean_percentile": rs["mean_percentile"],
                "mean_mutual_rank": rs["mean_mutual_rank"],
                "mean_auroc_recovery": rs["mean_auroc_recovery"],
            })

    # ------------------------------------------------------------------
    print("[5/7] matched-K (23,878 / 10,000) Axis A + Axis B on AWS-260")
    rM3_fix_pool, _ = corr_within_study(mat, meta, pi2, pj2, min_n=4,
                                       weighting="linear_df",
                                       zero_var_mode="nan_mask")
    rM2_pool = pair_corr(Z_rank, pi2, pj2)
    pool_methods = {"M2": rM2_pool, "M3_fix": rM3_fix_pool}
    for wname, w in WEIGHTS.items():
        pool_methods[f"{wname}_fix"] = combine_fisher(rM2_pool, rM3_fix_pool, w)

    Z_A = standardize_rows(residualize_technical(mat, meta, include_study=False))
    Z_B = standardize_rows(residualize_technical(mat, meta, include_study=True))
    r_part_A = pair_corr(Z_A, pi2, pj2)
    r_part_B = pair_corr(Z_B, pi2, pj2)

    matched_rows = {}
    for mname in MATCHED_METHODS:
        r = pool_methods[mname]
        finite_pool = int(np.isfinite(r).sum())
        for k in (23_878, 10_000):
            m = matched_k_metrics(r, r_part_A, r_part_B, k)
            m.update({"method": mname, "K": k, "n_pool_finite": finite_pool,
                      "axisA_label": ("technical-only attenuation: protocol + "
                                      "chloroplast_read_frac + rrna_read_frac; "
                                      "NO study_id"),
                      "axisB_label": ("inter-study attenuation: study_id + "
                                      "protocol + chloroplast_read_frac + "
                                      "rrna_read_frac; tissue-study confounded; "
                                      "NOT a pure technical FP rate"),
                      "go_median_auroc_421": go_stats.get(mname, {}).get("median_auroc"),
                      "go_mean_auroc_421": go_stats.get(mname, {}).get("mean_auroc"),
                      "go_global_auroc": go_stats.get(mname, {}).get("global_auroc")})
            matched_rows[(mname, k)] = m

    # ------------------------------------------------------------------
    print("[6/7] load GSE151451 (507 samples, CPM, independent) for Axis C")
    gse_counts, gse_depth = load_gse151451_counts(GSE, 50_000)
    gse_cpm = counts_to_cpm(gse_counts)
    shared_all = sorted(set(raw.index) & set(gse_cpm.index))
    inters = set(raw.index) & set(gse_cpm.index)
    mat_shared = [g for g in mat.index if g in inters]
    print(f"  shared base genes={len(shared_all)} | expressed-AWS genes in shared={len(mat_shared)}")
    gse_shared = gse_cpm.loc[shared_all]
    Xg = gse_shared.to_numpy(dtype=np.float64)
    Z_gse = standardize_rows(rank_rows(Xg))
    valid_gse = np.ptp(Xg, axis=1) > 0
    gpos_gse = {g: i for i, g in enumerate(shared_all)}
    shared_index = pd.Index(shared_all)

    repl_rows = []
    # ---- Axis C on matched-K frozen edges ----
    for mname in MATCHED_METHODS:
        r = pool_methods[mname]
        for k in (23_878, 10_000):
            sel = top_k_indices(r, k)
            gi = np.asarray(mat.index, dtype=object)[pi2[sel]]
            gj = np.asarray(mat.index, dtype=object)[pj2[sel]]
            ii = shared_index.get_indexer(gi)
            jj = shared_index.get_indexer(gj)
            mask = (ii >= 0) & (jj >= 0)
            r_ext = np.full(len(sel), np.nan)
            if mask.any():
                iiv, jjv = ii[mask], jj[mask]
                rv = pair_corr(Z_gse, iiv, jjv)
                ok_valid = valid_gse[iiv] & valid_gse[jjv]
                r_ext[mask] = np.where(ok_valid, rv, np.nan)
            rep = replication_metrics(r[sel], r_ext)
            row = {
                "edge_set": "random_pool_topK", "method": mname, "K": k,
                "n_frozen_edges": int(len(sel)),
                "n_shared_edges": int(mask.sum()),
                "n_tested_edges": rep["n_tested"],
                "sign_concordance_rate": rep["sign_concordance_rate"],
                "replication_rate": rep["replication_rate"],
                "median_external_abs_r_replicated": rep["median_external_abs_r_replicated"],
                "median_external_abs_r_all": rep["median_external_abs_r_all"],
                "median_aws_abs_r": round(float(np.median(np.abs(r[sel]))), 4),
            }
            repl_rows.append(row)
            mm = matched_rows[(mname, k)]
            mm.update({
                "axisC_n_frozen": row["n_frozen_edges"],
                "axisC_n_shared": row["n_shared_edges"],
                "axisC_n_tested": row["n_tested_edges"],
                "axisC_sign_concordance_rate": row["sign_concordance_rate"],
                "axisC_replication_rate": row["replication_rate"],
                "axisC_median_external_abs_r": row["median_external_abs_r_replicated"],
            })

    # ------------------------------------------------------------------
    print("[7/7] module edge replication (top-50 + internal) and write outputs")
    # bait correlations for module baits under each required method
    n_asat = len(asat_ids)
    bait_rmat = {
        "M2": rM2_bait,
        "M3_fix": rM3_fix_bait,
        "M3_legacy": rM3_leg_bait,
    }
    for wname, w in WEIGHTS.items():
        bait_rmat[f"{wname}_fix"] = combine_fisher(rM2_bait, rM3_fix_bait, w)
        bait_rmat[f"{wname}_legacy"] = combine_fisher(rM2_bait, rM3_leg_bait, w)

    shared_set = set(shared_all)
    module_detail_rows = []
    for module_name, module_ids in (("ASAT", asat_ids),
                                    ("carotenoid", carot_ids)):
        mrow_idx = [bait_ids.index(g) for g in module_ids]
        module_set = set(module_ids)
        # candidate target genes: in mat_mod and in GSE shared genes, outside module
        cand_idx = np.array([i for i, g in enumerate(mat_mod.index)
                             if g in shared_set and g not in module_set])
        cand_ids = np.asarray(mat_mod.index, dtype=object)[cand_idx]
        for mname in MATCHED_METHODS + ["M3_legacy"]:
            if mname not in bait_rmat:
                continue
            rmat = bait_rmat[mname]
            # ----- top-50 candidate edges (bait -> non-module shared target) -----
            ii = np.repeat(np.arange(len(mrow_idx)), len(cand_idx))
            jj = np.tile(cand_idx, len(mrow_idx))
            rr = rmat[np.array(mrow_idx)[ii], jj]
            finite = np.isfinite(rr)
            ordidx = np.where(finite)[0][np.argsort(-np.abs(rr[finite]), kind="stable")][:50]
            top_bait_ids = [module_ids[ii[t]] for t in ordidx]
            top_target_ids = [mat_mod.index[jj[t]] for t in ordidx]
            top_r = rr[ordidx]
            # map to GSE indices
            bi_g = shared_index.get_indexer(top_bait_ids)
            ti_g = shared_index.get_indexer(top_target_ids)
            r_ext = np.full(len(ordidx), np.nan)
            okm = (bi_g >= 0) & (ti_g >= 0)
            if okm.any():
                rv = pair_corr(Z_gse, bi_g[okm], ti_g[okm])
                okv = valid_gse[bi_g[okm]] & valid_gse[ti_g[okm]]
                r_ext[okm] = np.where(okv, rv, np.nan)
            rep = replication_metrics(top_r, r_ext)
            repl_rows.append({
                "edge_set": f"{module_name}_module_top50_edges",
                "method": mname, "K": np.nan,
                "n_frozen_edges": int(len(ordidx)),
                "n_shared_edges": int(okm.sum()),
                "n_tested_edges": rep["n_tested"],
                "sign_concordance_rate": rep["sign_concordance_rate"],
                "replication_rate": rep["replication_rate"],
                "median_external_abs_r_replicated": rep["median_external_abs_r_replicated"],
                "median_external_abs_r_all": rep["median_external_abs_r_all"],
                "median_aws_abs_r": round(float(np.median(np.abs(top_r))), 4),
            })
            for rank_i, (t) in enumerate(ordidx, 1):
                module_detail_rows.append({
                    "module": module_name, "method": mname,
                    "edge_set": "top50", "rank": rank_i,
                    "bait": top_bait_ids[rank_i - 1],
                    "target": top_target_ids[rank_i - 1],
                    "r_aws": round(float(top_r[rank_i - 1]), 4),
                    "r_gse": (round(float(r_ext[rank_i - 1]), 4)
                              if np.isfinite(r_ext[rank_i - 1]) else None),
                    "sign_concordant": bool(np.isfinite(r_ext[rank_i - 1]) and
                                            top_r[rank_i - 1] * r_ext[rank_i - 1] > 0),
                    "replicated": bool(np.isfinite(r_ext[rank_i - 1]) and
                                       top_r[rank_i - 1] * r_ext[rank_i - 1] > 0 and
                                       abs(r_ext[rank_i - 1]) >= 0.3),
                })
            # ----- internal module edges -----
            pairs = [(module_ids[a], module_ids[b])
                     for a in range(len(module_ids)) for b in range(a + 1, len(module_ids))]
            if pairs:
                x = np.array([rmat[bait_ids.index(a), gpos_mod[b]] for a, b in pairs])
                yi = shared_index.get_indexer([a for a, _ in pairs])
                yj = shared_index.get_indexer([b for _, b in pairs])
                eext = np.full(len(pairs), np.nan)
                okm2 = (yi >= 0) & (yj >= 0)
                if okm2.any():
                    rv = pair_corr(Z_gse, yi[okm2], yj[okm2])
                    okv = valid_gse[yi[okm2]] & valid_gse[yj[okm2]]
                    eext[okm2] = np.where(okv, rv, np.nan)
                rep = replication_metrics(x, eext)
                repl_rows.append({
                    "edge_set": f"{module_name}_module_internal_edges",
                    "method": mname, "K": np.nan,
                    "n_frozen_edges": int(len(pairs)),
                    "n_shared_edges": int(okm2.sum()),
                    "n_tested_edges": rep["n_tested"],
                    "sign_concordance_rate": rep["sign_concordance_rate"],
                    "replication_rate": rep["replication_rate"],
                    "median_external_abs_r_replicated": rep["median_external_abs_r_replicated"],
                    "median_external_abs_r_all": rep["median_external_abs_r_all"],
                    "median_aws_abs_r": round(float(np.median(np.abs(x))), 4),
                })
                for (a, b), ra, rext in zip(pairs, x, eext):
                    module_detail_rows.append({
                        "module": module_name, "method": mname,
                        "edge_set": "internal", "rank": np.nan,
                        "bait": a, "target": b,
                        "r_aws": round(float(ra), 4),
                        "r_gse": (round(float(rext), 4)
                                  if np.isfinite(rext) else None),
                        "sign_concordant": bool(np.isfinite(rext) and ra * rext > 0),
                        "replicated": bool(np.isfinite(rext) and ra * rext > 0
                                           and abs(rext) >= 0.3),
                    })

    # ---------------- write deliverables ----------------
    # 1) m3 zero-var fix comparison
    comp_rows = []
    for mname in ["M2", "M3_legacy", "M3_fix", "M4b_w25_legacy",
                  "M4b_w25_fix", "M4b_w50_legacy", "M4b_w50_fix",
                  "M4b_w75_legacy", "M4b_w75_fix"]:
        if mname not in go_stats:
            continue
        gs = go_stats[mname]
        p = None
        if mname == "M3_fix":
            p = go_wilcox.get("M3_legacy_vs_M3_fix", {}).get("wilcoxon_p_two_sided")
        elif mname.endswith("_fix"):
            base = mname[:-4] + "_legacy"
            p = go_wilcox.get(f"{base}_vs_{mname}", {}).get("wilcoxon_p_two_sided")
        comp_rows.append({
            "section": "GO_421_pathways", "method": mname, "n_units": len(usable),
            "median_auroc": gs["median_auroc"], "mean_auroc": gs["mean_auroc"],
            "paired_wilcoxon_p_vs_legacy": p,
        })
    for row in module_rows:
        if row["method"] not in ("M2", "M3_legacy", "M3_fix", "M4b_w25_legacy",
                                 "M4b_w25_fix", "M4b_w50_legacy", "M4b_w50_fix",
                                 "M4b_w75_legacy", "M4b_w75_fix"):
            continue
        comp_rows.append({
            "section": row["section"], "method": row["method"],
            "n_units": row["n_units"],
            "median_auroc": None, "mean_auroc": None,
            "paired_wilcoxon_p_vs_legacy": None,
            "mean_percentile": row["mean_percentile"],
            "mean_mutual_rank": row["mean_mutual_rank"],
            "mean_auroc_recovery": row["mean_auroc_recovery"],
        })
    comp = pd.DataFrame(comp_rows)
    # add zero-var stat row
    comp = pd.concat([comp, pd.DataFrame([{
        "section": "zero_variance_stats", "method": "all_studies",
        "n_units": zero_var_stats["n_studies_ge4"],
        "median_auroc": None, "mean_auroc": None,
        "paired_wilcoxon_p_vs_legacy": None,
        "mean_percentile": None,
        "mean_mutual_rank": None, "mean_auroc_recovery": None,
        "notes": json.dumps(zero_var_stats),
    }])], ignore_index=True)
    comp.to_csv(OUT / "m3_zerovar_fix_comparison.csv", index=False,
                encoding="utf-8-sig")

    # 2) matched-K three-axis
    mrows = [matched_rows[(m, k)] for m in MATCHED_METHODS for k in (23_878, 10_000)]
    matched = pd.DataFrame(mrows)
    matched.to_csv(OUT / "matched_k_three_axis_eval.csv", index=False,
                   encoding="utf-8-sig")

    # 3) independent replication
    repl = pd.DataFrame(repl_rows)
    repl.to_csv(OUT / "gse151451_independent_replication.csv", index=False,
                encoding="utf-8-sig")
    pd.DataFrame(module_detail_rows).to_csv(
        OUT / "gse151451_module_edge_replication_detail.csv", index=False,
        encoding="utf-8-sig")

    rep_summary = {
        "task": "T18 v2 GSE151451 independent replication",
        "data": {
            "aws_matrix": "260 samples x 25,922 expressed genes (TPM>=1 in >=10)",
            "gse151451_matrix": {
                "samples_total": 523, "samples_ge50k": 507,
                "depth": gse_depth,
                "normalisation": "CPM computed from raw ind-count on all genes, then subset to shared base genes",
                "caveat": ("per GEO GSM4578408/GSM4578442, ind-count is the ~4% "
                           "dual-parent shared-read subset on breaker skin tissue, "
                           "NOT full unbiased expression"),
            },
            "shared_base_genes": int(len(shared_all)),
            "expressed_aws_genes_in_shared": int(len(mat_shared)),
        },
        "feature_definition": {
            "shared_genes": "base Solyc IDs present in both AWS ITAG4.0 matrix and GSE151451 ITAG3.x ind-count",
            "frozen_edges": ("top-K |r| edges selected in AWS-260 from the 500k random-pair pool, "
                             "then intersected to edges whose endpoints are both in shared base genes; "
                             "signs frozen from AWS-260"),
            "module_edges": ("top-50 bait->shared-target edges by |r_aws| for each module and method, "
                             "plus all internal module pairs"),
            "sign_concordance": "fraction of tested frozen edges with sign(r_aws)*sign(r_ext) > 0",
            "replication_rate": "fraction with sign concordant and |r_ext| >= 0.3",
            "gse_zero_variance": "edges whose GSE151451 gene has zero variance across 507 samples are excluded (r_ext = NaN)",
        },
        "modules": {
            "carotenoid_present": list(carot_ids),
            "carotenoid_absent": CAROTENOID_ABSENT,
            "asat_present": list(asat_ids),
            "notes": ("SGR1 Solyc08g080090 and Z-ISO Solyc12g098710 are absent from "
                      "GSE151451 ind-count and were not invented; ASAT1 Solyc12g006330 "
                      "is absent from ITAG4.0 CDS."),
        },
        "matched_methods": MATCHED_METHODS,
        "replication_rows": repl_rows,
        "runtime_seconds": round(time.time() - t0, 1),
    }
    (OUT / "gse151451_replication_summary.json").write_text(
        json.dumps(rep_summary, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8")

    # an extra audit summary (zero-var + matched + go)
    audit_summary = {
        "zero_variance_stats": zero_var_stats,
        "go_fix_comparison": go_stats,
        "go_wilcox_legacy_vs_fix": go_wilcox,
        "matched_k_methods": MATCHED_METHODS,
        "replication_methods": REQUIRED_REPL_METHODS,
        "n_shared_base_genes": int(len(shared_all)),
        "n_expressed_aws_genes_in_shared": int(len(mat_shared)),
        "runtime_seconds": round(time.time() - t0, 1),
    }
    (OUT / "t18_audit_summary.json").write_text(
        json.dumps(audit_summary, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8")
    print(f"\nwrote {OUT}  ({audit_summary['runtime_seconds']}s)")
    print("GO fix comparison:", json.dumps(go_wilcox, indent=1))
    print("replication sample rows:")
    print(repl.head(12).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
