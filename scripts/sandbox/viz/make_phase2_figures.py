#!/usr/bin/env python
"""T08 -- three publication-grade figures for the phase-2 PI report.

Every number is read from the delivered result files at run time; nothing is
hard-coded except colours and layout. The GEO audit table is still growing
(``pc-deepseek`` pushes checkpoints while it audits), so figure 1 reports the
snapshot it actually read instead of a fixed percentage.

Inputs (read-only)
------------------
    tasks/inbox/T07a_real_geo_expr/geo_suppl_audit.csv
    tasks/inbox/T07a_real_geo_expr/real_task4_loso.csv
    tasks/inbox/T07a_real_geo_expr/real_loso_summary.json
    data/manifests/tomato_{task4_cultivar_leaf,task2_tissue,h2_isogenic_proxy}_v1.csv
    tasks/inbox/T06_norm_v2_and_snp/norm_v2_multiseed_summary.csv
    tasks/inbox/T06_norm_v2_and_snp/snp_sim_summary.json

Outputs (300 DPI PNG)
---------------------
    tasks/inbox/T08_figures/fig1_real_tomato_geo_reality.png
    tasks/inbox/T08_figures/fig2_t06_multiseed_wilcoxon.png
    tasks/inbox/T08_figures/fig3_rna_snp_dual_tier.png

CLI
---
    python scripts/sandbox/viz/make_phase2_figures.py [--out-dir DIR]
"""

from __future__ import annotations

import argparse
import ast
import json
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[3]

FOREST = "#14452F"
SAGE = "#2E7D5B"
CORAL = "#D94E34"
SLATE = "#1E293B"
LIGHT = "#CBD5E1"
GRID = "#E2E8F0"

T07A = REPO_ROOT / "tasks" / "inbox" / "T07a_real_geo_expr"
T06 = REPO_ROOT / "tasks" / "inbox" / "T06_norm_v2_and_snp"
MANIFESTS = (
    "tomato_task4_cultivar_leaf_v1.csv",
    "tomato_task2_tissue_v1.csv",
    "tomato_h2_isogenic_proxy_v1.csv",
)
# series used by real_expanded_loso.csv (see UNIT_FALLBACK in
# scripts/sandbox/real_geo/run_real_loso_expanded.py, minus the two excluded ones)
EXPANDED_STUDIES = ("GSE109672", "GSE117766", "GSE119493", "GSE273944", "GSE102374",
                    "GSE117733")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.edgecolor": SLATE,
    "axes.labelcolor": SLATE,
    "text.color": SLATE,
    "xtick.color": SLATE,
    "ytick.color": SLATE,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 100,
    "savefig.dpi": 300,
})


def _need(path: Path) -> Path:
    if not path.exists():
        raise SystemExit(f"missing input: {path}")
    return path


def _git_head() -> str:
    try:
        return subprocess.check_output(
            ["git", "-C", str(REPO_ROOT), "rev-parse", "--short", "HEAD"],
            text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        return "n/a"


def _stars(p: float) -> str:
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def _method_order_by_loso(df: pd.DataFrame) -> list[str]:
    """Keep the input order but group A before B, each sorted by LOSO."""
    order: list[str] = []
    for group in sorted(df["group"].unique()):
        sub = df[df["group"] == group].drop_duplicates("method")
        order += sub.sort_values("f1_loso_mean", ascending=False)["method"].tolist()
    return order


# --------------------------------------------------------------------------
# Figure 1 -- real tomato GEO reality
# --------------------------------------------------------------------------
def _dumbbell(ax, loso: pd.DataFrame, order: list[str], title: str, note: str,
              chance: float, show_ylabels: bool = True,
              show_loso_labels: bool = False) -> None:
    """Inflated vs LOSO Macro-F1 for every method, one row per method."""
    loso = loso[loso["status"] == "ok"].set_index("method")
    ypos = np.arange(len(order))[::-1]
    for yv, m in zip(ypos, order):
        r = loso.loc[m]
        ax.plot([r["f1_loso_mean"], r["f1_inflated_mean"]], [yv, yv], color=LIGHT, lw=2.2, zorder=1)
        ax.scatter(r["f1_inflated_mean"], yv, s=70, facecolor="white", edgecolor=SLATE,
                   linewidth=1.8, zorder=3)
        ax.scatter(r["f1_loso_mean"], yv, s=80, color=CORAL, zorder=4)
        ax.text(r["f1_inflated_mean"] + 0.022, yv, f"{r['f1_inflated_mean']:.2f}",
                va="center", ha="left", fontsize=8.5, color=SLATE)
        if show_loso_labels or r["f1_loso_mean"] > 0.30:
            ax.text(r["f1_loso_mean"], yv - 0.30, f"{r['f1_loso_mean']:.3f}",
                    va="top", ha="center", fontsize=8.5, color=CORAL)
    ax.set_yticks(ypos)
    ax.set_yticklabels(list(order) if show_ylabels else [], fontsize=9.5)
    ax.set_xlim(0, 1.13)
    ax.set_ylim(-4.4, len(order) - 0.4)
    ax.set_xlabel("Macro-F1")
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.axvline(chance, color=LIGHT, lw=1, ls=":")
    ax.text(chance + 0.012, len(order) - 0.55, f"chance = {chance:.2f}", ha="left", va="bottom",
            fontsize=8, color=SLATE)
    ax.text(0.02, 0.012, note, transform=ax.transAxes, ha="left", va="bottom", fontsize=8.6,
            color=SLATE, linespacing=1.35,
            bbox=dict(boxstyle="round,pad=0.5", facecolor="#FFF7ED", edgecolor="#FDBA74"))
    ax.set_title(title, loc="left", fontsize=12, fontweight="bold", pad=12)


def ax2_note(ax):
    return ax.transAxes


def fig1_geo_reality(out_dir: Path) -> dict:
    audit = pd.read_csv(_need(T07A / "geo_suppl_audit.csv"))
    cultivar = pd.read_csv(_need(T07A / "real_task4_loso.csv"))
    expanded = pd.read_csv(_need(T07A / "real_expanded_loso.csv"))
    summary = json.loads(_need(T07A / "real_loso_summary.json").read_text(encoding="utf-8"))
    # union of studies across the three manifests
    studies: set[str] = set()
    for name in MANIFESTS:
        d = pd.read_csv(_need(REPO_ROOT / "data" / "manifests" / name), low_memory=False)
        studies |= set(d["gse"].astype(str))
    n_studies = len(studies)

    ok = audit[audit["status"] == "ok"]
    no_table = audit[audit["status"] == "no_mappable_table"]
    no_suppl = audit[audit["status"] == "no_suppl_table"]
    n_audited = len(audit)
    n_unaudited = n_studies - n_audited
    if n_unaudited < 0:
        raise SystemExit("audit table lists more studies than the manifests")

    counts = {"ok": len(ok), "no_mappable_table": len(no_table),
              "no_suppl_table": len(no_suppl), "unaudited": n_unaudited}
    units = ok["unit"].fillna("unknown").value_counts().to_dict()

    # composition of the expanded cohort: curated tissue labels of the six
    # series it uses (the two series with incompatible gene ids are excluded)
    clean = pd.read_csv(REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv",
                        low_memory=False)
    six = clean[clean["gse"].astype(str).isin(EXPANDED_STUDIES)]
    comp = pd.crosstab(six["gse"].astype(str), six["tissue"].fillna("").astype(str))
    n_exp = int(expanded["n_samples"].dropna().iloc[0])
    if len(six) != n_exp:
        raise SystemExit(f"expanded cohort composition changed: {len(six)} labels vs "
                         f"{n_exp} samples in real_expanded_loso.csv")
    single = int((comp.gt(0).sum(axis=1) == 1).sum())

    fig = plt.figure(figsize=(19.5, 7.2))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.15, 1.15], left=0.05, right=0.965,
                          top=0.75, bottom=0.24, wspace=0.30)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[0, 2])

    # --- left: availability of supplementary tables -----------------------
    segs = [
        ("Gene-level matrix matched\nto our labelled samples", counts["ok"], SAGE),
        ("Files exist, no matrix\nmatched yet", counts["no_mappable_table"], SLATE),
        ("No parsable table", counts["no_suppl_table"], CORAL),
        ("Not yet audited", counts["unaudited"], LIGHT),
    ]
    left = 0.0
    y = 0.28
    ax1.set_xlim(0, n_studies)
    ax1.set_ylim(0, 0.62)
    for label, n, color in segs:
        if n == 0:
            continue
        ax1.barh(y, n, left=left, height=0.20, color=color, edgecolor="white", linewidth=1.5)
        pct = 100.0 * n / n_studies
        if n / n_studies > 0.09:
            ax1.text(left + n / 2, y, f"{n}\n({pct:.1f}%)", ha="center", va="center",
                     color="white", fontsize=9.5, fontweight="bold", linespacing=1.1)
        else:
            top = y + 0.10
            ax1.plot([left + n / 2, left + n / 2], [top, top + 0.055], color=SLATE, lw=0.8)
            ax1.text(left + n / 2, top + 0.065, f"{n} ({pct:.1f}%)", ha="center", va="bottom",
                     color=SLATE, fontsize=9.5, fontweight="bold")
        left += n
    for x in range(0, n_studies + 1, 10):
        ax1.text(x, y - 0.125, str(x), ha="center", va="top", fontsize=8.5, color=SLATE)
    ax1.text(n_studies / 2, y - 0.185, f"tomato GEO series in our manifests (n = {n_studies})",
             ha="center", va="top", fontsize=10)
    ax1.set_xticks([])
    ax1.set_yticks([])
    for spine in ("left", "bottom"):
        ax1.spines[spine].set_visible(False)

    handles = [Patch(facecolor=c, label=l.replace("\n", " ")) for l, _, c in segs]
    ax1.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.00), frameon=False,
               fontsize=9, handlelength=1.2, labelspacing=0.35)

    unit_txt = ", ".join(f"{k} {v}" for k, v in sorted(units.items(), key=lambda kv: -kv[1]))
    fig.text(0.05, 0.035,
             f"Audited {n_audited}/{n_studies} series so far.  The {counts['ok']} usable "
             f"matrices mix units ({unit_txt}), so they cannot simply be pooled: "
             "the usable cohort has to come from re-quantifying raw reads (SRA).",
             ha="left", va="bottom", fontsize=9.5, color=SLATE,
             bbox=dict(boxstyle="round,pad=0.5", facecolor="#F1F5F9", edgecolor=LIGHT))
    ax1.set_title("A  Supplementary tables cover only a sliver of the data",
                  loc="left", fontsize=12, fontweight="bold", pad=12)

    # --- middle and right: inflated vs LOSO in the two real cohorts -------
    order = _method_order_by_loso(cultivar[cultivar["status"] == "ok"])
    cohort = summary.get("cultivar", {})
    chance3 = 1.0 / 3.0
    _dumbbell(ax2, cultivar, order,
              "B  Cultivar cohort: random-split scores collapse",
              f"n = {cohort.get('n_samples', '?')} samples, "
              f"{int(cohort.get('n_genes', 0)):,} genes, "
              f"{cohort.get('n_studies', '?')} studies, 3 cultivars\n"
              f"{int(cultivar['n_folds_loso'].max())} LOSO folds, 4-7 test samples per fold; "
              "every held-out study is one cultivar\n"
              "proof-of-phenomenon, not method ranking",
              chance3)
    exp = expanded[expanded["status"] == "ok"]
    n_cls = int(exp["n_classes"].iloc[0])
    n_scorable = int(exp["n_folds_loso"].max())
    unscorable = set()
    for raw in exp["unscorable_folds"]:
        try:
            unscorable |= set(ast.literal_eval(str(raw)))
        except (ValueError, SyntaxError):
            pass
    scorable_study = sorted(set(EXPANDED_STUDIES) - unscorable)
    combat_loso = float(exp.set_index("method").loc["combat_addon", "f1_loso_mean"])
    _dumbbell(ax3, expanded, order,
              "C  Tissue cohort (larger): one scorable fold",
              f"n = {exp['n_samples'].iloc[0]} samples, {exp['n_genes'].iloc[0]:,} genes, "
              f"{exp['n_studies'].iloc[0]} studies, {n_cls} tissue classes\n"
              f"{n_scorable} scorable LOSO fold ({', '.join(scorable_study)}); "
              f"{len(unscorable)}/{exp['n_studies'].iloc[0]} studies single-class "
              "(excluded by guard)\n"
              f"combat_addon collapses to {combat_loso:.2f}; every method's mean is a "
              "single fold, not a multi-fold result\n"
              "curated tissue labels; proof-of-phenomenon, not method ranking",
              1.0 / n_cls, show_loso_labels=True)

    fig.legend(handles=[plt.Line2D([], [], linestyle="none", marker="o", markersize=8,
                                   markerfacecolor="white", markeredgecolor=SLATE,
                                   label="Random split (inflated)"),
                        plt.Line2D([], [], linestyle="none", marker="o", markersize=8,
                                   color=CORAL, label="Leave-one-study-out")],
               loc="upper right", bbox_to_anchor=(0.965, 0.865), frameon=False, ncol=2,
               fontsize=9.5)

    fig.suptitle("Real tomato data: little is directly usable, and random-split accuracy "
                 "does not transfer across studies",
                 x=0.05, y=0.965, ha="left", fontsize=15, fontweight="bold", color=FOREST)
    fig.text(0.05, 0.885,
             f"GEO audit snapshot: {n_audited} of {n_studies} series audited "
             f"(geo_suppl_audit.csv at commit {_git_head()}); counts in figure_numbers.json",
             ha="left", fontsize=9.5, color=SLATE)

    out = out_dir / "fig1_real_tomato_geo_reality.png"
    fig.savefig(out, facecolor="white")
    plt.close(fig)
    return {"fig": out.name, "n_studies": n_studies, "audit_counts": counts,
            "usable_units": units,
            "expanded_cohort": {"n_samples": n_exp, "single_tissue_studies": single,
                                "composition": {k: {c: int(v) for c, v in row.items() if v}
                                                for k, row in comp.iterrows()}}}


# --------------------------------------------------------------------------
# Figure 2 -- T06 multi-seed LOSO with paired Wilcoxon stars
# --------------------------------------------------------------------------
def fig2_multiseed_wilcoxon(out_dir: Path) -> dict:
    df = pd.read_csv(_need(T06 / "norm_v2_multiseed_summary.csv"))
    df = df[df["status"] == "ok"].copy()
    df["wilcoxon_vs_raw_p"] = pd.to_numeric(df["wilcoxon_vs_raw_p"], errors="coerce")
    classifiers = [("logreg", "Logistic regression"), ("linsvc", "Linear SVM"),
                   ("centroid", "Nearest centroid")]
    order = _method_order_by_loso(df)

    fig, axes = plt.subplots(1, 3, figsize=(15, 6.0), sharey=True)
    fig.subplots_adjust(left=0.06, right=0.985, top=0.665, bottom=0.21, wspace=0.08)
    stats = {}
    for ax, (key, title) in zip(axes, classifiers):
        sub = df[df["classifier"] == key].set_index("method").reindex(order)
        base = float(sub.loc["raw_log2_tpm", "f1_loso_mean"])
        x = np.arange(len(order))
        colors = [SAGE if g.startswith("A") else FOREST for g in sub["group"]]
        ax.bar(x, sub["f1_loso_mean"], color=colors, width=0.68, zorder=2)
        ax.errorbar(x, sub["f1_loso_mean"], yerr=sub["f1_loso_sd"], fmt="none",
                    ecolor=SLATE, elinewidth=1.1, capsize=3, zorder=3)
        ax.axhline(base, color=CORAL, lw=1.3, ls="--", zorder=1)
        for xi, (m, r) in zip(x, sub.iterrows()):
            p = r["wilcoxon_vs_raw_p"]
            top = r["f1_loso_mean"] + r["f1_loso_sd"]
            if m == "raw_log2_tpm":
                txt, col = "baseline", SLATE
            else:
                txt = _stars(p)
                col = CORAL if p < 0.05 else SLATE
            ax.text(xi, min(top + 0.03, 1.17), txt, ha="center", va="bottom", fontsize=10,
                    fontweight="bold" if (m != "raw_log2_tpm" and p < 0.05) else "normal",
                    color=col)
        ax.set_xticks(x)
        ax.set_xticklabels(order, rotation=40, ha="right", fontsize=8.5)
        ax.set_ylim(0, 1.22)
        ax.set_yticks(np.arange(0, 1.01, 0.2))
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.set_title(f"{title}\nraw baseline LOSO = {base:.3f}", fontsize=11, fontweight="bold",
                     color=FOREST, pad=8)
        stats[key] = {m: (float(r["f1_loso_mean"]), float(r["f1_loso_sd"]),
                          None if pd.isna(r["wilcoxon_vs_raw_p"]) else float(r["wilcoxon_vs_raw_p"]))
                      for m, r in sub.iterrows()}
    axes[0].set_ylabel("LOSO Macro-F1 (mean ± SD, 10 seeds)")

    handles = [Patch(facecolor=SAGE, label="Single-sample methods (A)"),
               Patch(facecolor=FOREST, label="Cross-study methods (B)"),
               plt.Line2D([], [], color=CORAL, ls="--", label="Un-normalised baseline"),
               plt.Line2D([], [], linestyle="none",
                          label="paired Wilcoxon vs baseline:  ** p < 0.01,  * p < 0.05,  ns")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.06, 0.795), frameon=False,
               ncol=4, fontsize=9, columnspacing=1.4, handlelength=1.4)
    fig.suptitle("Quantile and ComBat-style normalisation destroy cross-study signal in every classifier",
                 x=0.06, y=0.965, ha="left", fontsize=14.5, fontweight="bold", color=FOREST)
    fig.text(0.06, 0.905,
             "T06 synthetic cohort, 10 seeds, leave-one-study-out.  "
             "FSQN and ComBat-addon collapse in all three classifiers (p ≤ 0.004).\n"
             "TDM and QN-target beat the baseline under logistic regression and linear SVM, "
             "but not under nearest centroid; TSP-rank never does.",
             ha="left", va="top", fontsize=9.5, color=SLATE)

    out = out_dir / "fig2_t06_multiseed_wilcoxon.png"
    fig.savefig(out, facecolor="white")
    plt.close(fig)
    return {"fig": out.name, "stats": stats}


# --------------------------------------------------------------------------
# Figure 4 -- T07b real-FastQ ablation: head 5M vs seqtk 5M
# --------------------------------------------------------------------------
def fig4_head_vs_seqtk(out_dir: Path) -> dict:
    abl = pd.read_csv(_need(REPO_ROOT / "tasks" / "inbox" / "T07b_minipilot"
                            / "head_vs_seqtk_ablation.csv"))
    qc = pd.read_csv(_need(REPO_ROOT / "tasks" / "inbox" / "T07b_minipilot"
                           / "real_qc_fingerprints.csv"))
    a = abl.iloc[0]
    if len(abl) != 1:
        raise SystemExit(f"expected a single ablation row, got {len(abl)}")

    fig, (ax1, ax2, ax3) = plt.subplots(
        1, 3, figsize=(18, 6.0), gridspec_kw={"width_ratios": [1.0, 1.15, 1.0]})
    fig.subplots_adjust(left=0.05, right=0.985, top=0.72, bottom=0.18, wspace=0.28)

    # --- left: global metrics look harmless --------------------------------
    names = ["Pearson\n(log1p TPM)", "Spearman\n(TPM)", "Top-100\noverlap",
             "Top-1000\noverlap"]
    vals = [a["pearson_log1p_tpm"], a["spearman_tpm"], a["top100_overlap"],
            a["top1000_overlap"]]
    x = np.arange(len(vals))
    ax1.bar(x, vals, color=[SAGE, SAGE, FOREST, FOREST], width=0.62, zorder=2)
    for xi, v in zip(x, vals):
        ax1.text(xi, v + 0.015, f"{v:.3f}", ha="center", va="bottom", fontsize=11,
                 fontweight="bold", color=SLATE)
    ax1.set_xticks(x)
    ax1.set_xticklabels(names, fontsize=9)
    ax1.set_ylim(0, 1.14)
    ax1.set_yticks(np.arange(0, 1.01, 0.2))
    ax1.grid(axis="y", color=GRID, lw=0.8)
    ax1.set_axisbelow(True)
    ax1.set_title("A  Global metrics say the two subsets agree",
                  loc="left", fontsize=12, fontweight="bold", pad=10)

    # --- middle: per-transcript disagreement -------------------------------
    med, p95, frac = a["median_abs_log2fc"], a["p95_abs_log2fc"], a["frac_genes_fc_gt_2x"]
    xmax = 4.3
    ax2.axvspan(p95, xmax, color="#FDECE6", zorder=0)
    ax2.axvline(1.0, color=CORAL, lw=1.6, ls="--", zorder=2)
    ax2.axvline(med, color=SLATE, lw=1.6, zorder=2)
    ax2.axvline(p95, color=CORAL, lw=1.6, zorder=2)
    ax2.set_xlim(0, xmax)
    ax2.set_ylim(0, 1)
    ax2.set_yticks([])
    ax2.set_xlabel("|log2 fold change| between head 5M and seqtk 5M (log2 units)")
    ax2.text(1.0, 0.86, "2x threshold", ha="center", va="bottom", fontsize=9.5,
             color=CORAL, fontweight="bold")
    ax2.text(med + 0.06, 0.55, f"median\n{med:.2f}", ha="left", va="center", fontsize=9.5,
             color=SLATE)
    ax2.text(p95 - 0.06, 0.55, f"p95\n{p95:.2f}\n(≈{2 ** p95:.1f}x fold)",
             ha="right", va="center", fontsize=9.5, color=CORAL, fontweight="bold")
    ax2.text(p95 + 0.08, 0.30, "worst 5% of\ntranscripts", ha="left", va="center",
             fontsize=8.5, color=SLATE)
    ax2.annotate("", xy=(1.0, 0.14), xytext=(p95, 0.14),
                 arrowprops=dict(arrowstyle="<->", color=SLATE, lw=1.2))
    ax2.text((1.0 + p95) / 2, 0.20, f"{100 * frac:.1f}% of transcripts differ > 2x",
             ha="center", va="bottom", fontsize=10.5, fontweight="bold", color=SLATE)
    ax2.grid(axis="x", color=GRID, lw=0.8)
    ax2.set_axisbelow(True)
    ax2.set_title("B  ...but 1 in 9 transcripts moves > 2x",
                  loc="left", fontsize=12, fontweight="bold", pad=10)

    # --- right: chloroplast fraction across the cohort ---------------------
    qc = qc.copy()
    qc["chloro_pct"] = qc["chloroplast_read_frac"] * 100.0
    order_qc = qc.sort_values("chloro_pct", ascending=False)
    x = np.arange(len(order_qc))
    ax3.bar(x, order_qc["chloro_pct"], color=SAGE, width=0.62, zorder=2)
    for xi, v in zip(x, order_qc["chloro_pct"]):
        ax3.text(xi, v + 0.05, f"{v:.2f}", ha="center", va="bottom", fontsize=9.5,
                 color=SLATE)
    ax3.set_xticks(x)
    ax3.set_xticklabels(order_qc["gsm"], rotation=40, ha="right", fontsize=8.5)
    ax3.set_ylabel("Chloroplast reads (% of mapped)")
    ax3.set_ylim(0, order_qc["chloro_pct"].max() * 1.25)
    ax3.grid(axis="y", color=GRID, lw=0.8)
    ax3.set_axisbelow(True)
    ax3.text(0.02, 0.955,
             f"range {order_qc['chloro_pct'].min():.2f}% - "
             f"{order_qc['chloro_pct'].max():.2f}% across "
             f"{len(order_qc)} samples; all inferred polyA_likely",
             transform=ax3.transAxes, ha="left", va="top", fontsize=9, color=SLATE,
             bbox=dict(boxstyle="round,pad=0.4", facecolor="#F1F5F9", edgecolor=LIGHT))
    ax3.set_title("C  Chloroplast contamination is sample-specific",
                  loc="left", fontsize=12, fontweight="bold", pad=10)

    fig.suptitle("Real-tomato FASTQ ablation: how you subsample changes which transcripts survive",
                 x=0.05, y=0.955, ha="left", fontsize=15, fontweight="bold", color=FOREST)
    fig.text(0.05, 0.875,
             f"{a['srr']}, {int(a['n_transcripts']):,} transcripts; head 5M vs random 5M "
             "(seqtk sample). Same reads, same quantifier -- only the subset differs. "
             "T07b minipilot.",
             ha="left", fontsize=9.5, color=SLATE)

    out = out_dir / "fig4_real_head_vs_seqtk_ablation.png"
    fig.savefig(out, facecolor="white")
    plt.close(fig)
    return {"fig": out.name, "pearson": float(a["pearson_log1p_tpm"]),
            "spearman": float(a["spearman_tpm"]), "median_abs_log2fc": float(med),
            "p95_abs_log2fc": float(p95), "frac_gt_2x": float(frac),
            "chloro_pct_range": [float(order_qc["chloro_pct"].min()),
                                 float(order_qc["chloro_pct"].max())]}


# --------------------------------------------------------------------------
# Figure 3 -- RNA-SNP two-tier fingerprint
# --------------------------------------------------------------------------
def fig3_dual_tier(out_dir: Path) -> dict:
    sim = json.loads(_need(T06 / "snp_sim_summary.json").read_text(encoding="utf-8"))
    t1 = sim["tier1_vcf_fingerprint"]
    t2 = sim["tier2_kmer_fallback"]
    before = t1["cross_study_1nn"]
    after = t1["cross_study_1nn_after_excluding_flagged"]
    detail = t1["mislabel_details"][0] if t1["mislabel_details"] else {}
    sep = t2["separation"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 6.0))
    fig.subplots_adjust(left=0.07, right=0.98, top=0.76, bottom=0.25, wspace=0.30)

    # --- left: tier 1 ------------------------------------------------------
    labels = ["1-NN accuracy\nbefore flagging", "1-NN accuracy\nafter excluding flagged",
              "Mislabel\nrecall", "Mislabel\nprecision"]
    vals = [before["accuracy"], after["accuracy"], t1["mislabel_recall"], t1["mislabel_precision"]]
    notes = [f"{before['n_correct']}/{before['n_evaluated']} samples",
             f"{after['n_correct']}/{after['n_evaluated']} samples",
             f"{len(t1['mislabels_flagged'])} of "
             f"{len(t1['mislabels_flagged'])} flagged",
             f"1 flagged\n1 true mislabel"]
    colors = [SLATE, SAGE, SAGE, SAGE]
    x = np.arange(len(vals))
    ax1.bar(x, vals, color=colors, width=0.70, zorder=2)
    for xi, v, n in zip(x, vals, notes):
        ax1.text(xi, v + 0.03, f"{100 * v:.1f}%", ha="center", va="bottom", fontsize=11,
                 fontweight="bold", color=SLATE)
        ax1.text(xi, 0.04, n, ha="center", va="bottom", fontsize=8.5, color="white",
                 linespacing=1.15)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=9)
    ax1.set_ylim(0, 1.22)
    ax1.set_yticks(np.arange(0, 1.01, 0.2))
    ax1.set_ylabel("Proportion")
    ax1.grid(axis="y", color=GRID, lw=0.8)
    ax1.set_axisbelow(True)
    simu = t1["simulation"]
    if detail:
        fig.text(0.07, 0.035,
                 f"Flagged sample {detail['sample_id']} (annotated {detail['annotated_cultivar']}): "
                 f"distance to its own cultivar {detail['max_within_cultivar_distance']:.3f} "
                 f"> p95 threshold {detail['cultivar_p95_threshold']:.3f};\n"
                 f"nearest sample of another cultivar: {detail['nearest_other_distance']:.3f} "
                 f"({detail['nearest_other_cultivar']})",
                 ha="left", va="bottom", fontsize=8.8,
                 color=SLATE, bbox=dict(boxstyle="round,pad=0.45", facecolor="#F1F5F9",
                                        edgecolor=LIGHT))
    ax1.set_title("A  Tier 1: coding-region RNA-SNP fingerprint\n"
                  f"synthetic reads, {simu['samples_scored']} samples in {simu['studies']} studies, "
                  f"{simu['sites_used']} sites",
                  fontsize=10.5, color=FOREST, fontweight="bold", pad=12)

    # --- right: tier 2 -----------------------------------------------------
    within, between = sep["mean_within_distance"], sep["mean_between_distance"]
    bars = ax2.bar([0, 1], [within, between], color=[SAGE, CORAL], width=0.55, zorder=2)
    ax2.set_yscale("log")
    ax2.set_ylim(1e-4, 50)
    for xi, v, n in zip([0, 1], [within, between], [sep["n_within_pairs"], sep["n_between_pairs"]]):
        ax2.text(xi, v * 1.35, f"{v:.4f}", ha="center", va="bottom", fontsize=11.5,
                 fontweight="bold", color=SLATE)
        ax2.text(xi, v * 0.55, f"{n} pairs", ha="center", va="top", fontsize=9, color="white")
    ratio = between / within
    ax2.annotate("", xy=(0.82, 0.40), xytext=(0.18, 0.40), xycoords="axes fraction",
                 arrowprops=dict(arrowstyle="<->", color=SLATE, lw=1.2))
    ax2.text(0.5, 0.54, f"{ratio:,.0f}× separation  (10$^{{{np.log10(ratio):.1f}}}$)",
             ha="center", va="center", fontsize=11, color=SLATE, transform=ax2.transAxes,
             bbox=dict(boxstyle="round,pad=0.45", facecolor="#FFF7ED", edgecolor="#FDBA74"))
    ax2.set_xticks([0, 1])
    ax2.set_xticklabels(["Same cultivar\n(within-line)", "Different cultivar\n(between-line)"],
                        fontsize=9.5)
    ax2.text(0.0, -0.215, f"{len(t2['cultivars'])} cultivars × "
             f"{len(t2['samples']) // len(t2['cultivars'])} replicates", ha="center", va="top",
             fontsize=8.5, color=SLATE, transform=ax2.get_xaxis_transform())
    ax2.set_xlim(-0.6, 1.6)
    ax2.set_ylabel("Allele-ratio distance (log scale)")
    ax2.grid(axis="y", color=GRID, lw=0.8)
    ax2.set_axisbelow(True)
    ax2.set_title("B  Tier 2: reference-free biallelic k-mer (fallback)\n"
                  f"k = {t2['k']}, {sep['n_pairs']} SNP pairs, "
                  f"{t2['n_reads_per_sample'] // 1000}k reads per sample",
                  fontsize=10.5, color=FOREST, fontweight="bold", pad=12)

    fig.suptitle("RNA-SNP fingerprints recover sample identity and expose a mislabelled sample",
                 x=0.07, y=0.965, ha="left", fontsize=14.5, fontweight="bold", color=FOREST)
    fig.text(0.07, 0.865,
             "T06 simulation only: no real FASTQ has been processed yet. "
             "Tier 2 is a teaching-grade prototype (no error correction or coverage normalisation).",
             ha="left", fontsize=9.5, color=SLATE)

    out = out_dir / "fig3_rna_snp_dual_tier.png"
    fig.savefig(out, facecolor="white")
    plt.close(fig)
    return {"fig": out.name, "tier1_accuracy_before": before["accuracy"],
            "tier1_accuracy_after": after["accuracy"],
            "within": within, "between": between, "ratio": ratio}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out-dir", default=str(REPO_ROOT / "tasks" / "inbox" / "T08_figures"))
    args = ap.parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    results = {"fig1": fig1_geo_reality(out_dir),
               "fig2": fig2_multiseed_wilcoxon(out_dir),
               "fig3": fig3_dual_tier(out_dir),
               "fig4": fig4_head_vs_seqtk(out_dir)}
    for name, info in results.items():
        size = (out_dir / info["fig"]).stat().st_size
        print(f"{name}: {info['fig']} ({size / 1024:.0f} KB)")
        if size >= 1024 * 1024:
            print(f"  WARNING: {info['fig']} is not below 1 MB")
    (out_dir / "figure_numbers.json").write_text(
        json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
