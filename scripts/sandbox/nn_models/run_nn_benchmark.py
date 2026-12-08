#!/usr/bin/env python
"""T10 honest benchmark: neural domain-generalisation prototypes vs linear baselines.

Protocol (identical for every method):
  * synthetic cohort from ``simulate_cohort(target_v=0.82)`` -- the same
    high-collinearity regime that broke FSQN/ComBat in T06/T07a;
  * 5 seeds, LOSO by study, single-class folds excluded by ``evaluate.py``'s
    guard (never scored as 1.0);
  * two NN read-outs: the domain-invariant embedding through the *same* linear
    probe every other method gets, and the end-to-end bio head;
  * paired Wilcoxon vs ``tsp_rank`` -- the no-hype gate from the architecture
    doc. A neural model is only "better" at p < 0.05.

CLI
---
    python scripts/sandbox/nn_models/run_nn_benchmark.py            # synthetic
    python scripts/sandbox/nn_models/run_nn_benchmark.py --real     # + 76-sample smoke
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
from sklearn.metrics import f1_score

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.norm_bench import (  # noqa: E402
    GROUP_A,
    GROUP_B,
    evaluate_method,
    simulate_cohort,
)
from scripts.sandbox.nn_models import (  # noqa: E402
    PathwaySparseConfig,
    RankDANNConfig,
)
from scripts.sandbox.nn_models.pathway_sparse import (  # noqa: E402
    PathwaySparseDANN,
    PathwaySparseNet,
)
from scripts.sandbox.nn_models.rank_dann import RankDANN  # noqa: E402

INBOX = REPO_ROOT / "tasks" / "inbox" / "T10_nn_domain_gen"
GMT_PATH: Path = REPO_ROOT / "data" / "reference" / "tomato_itag4_go.gmt"
BASELINES_A = ["raw_log2_tpm", "tsp_rank"]
BASELINES_B = ["qn_target", "fsqn"]

# Comparable with the T03/T06 regime (target_v=0.82) but small enough that the
# neural fits finish on CPU in minutes.
N_GENES = 1000
N_STUDIES = 6
PER_STUDY = (40, 60)
EPOCHS = 25
DEFAULT_SEEDS = 8          # >=8 so two-sided Wilcoxon can actually reach p<0.05

# Filled from --gmt when real annotations are supplied, so the pathway models
# see genuine Solyc ids instead of positional G00000 placeholders.
GMT_GENES: list[str] = []


def _inject(model):
    if GMT_GENES:
        # gene_names must be a constructor arg (hyperparams) so evaluate.py can
        # rebuild the model between folds without losing it
        model = type(model)(config=model.cfg, gene_names=list(GMT_GENES))
    return model


def nn_models(seed: int) -> dict[str, callable]:
    base_rank = dict(hidden_dim=128, latent_dim=32, epochs=EPOCHS, batch_size=32,
                     dtype="float32", seed=seed, dropout=0.30, gene_dropout=0.20,
                     lr=1e-3, weight_decay=1e-2)
    base_path = dict(latent_dim=32, epochs=EPOCHS, batch_size=32, dtype="float32",
                     seed=seed, dropout=0.25, gene_dropout=0.15, lr=1e-3,
                     weight_decay=1e-2, n_sink_nodes=16,
                     gmt_path=str(GMT_PATH) if GMT_GENES else None)
    return {
        "RankDANN": lambda: RankDANN(RankDANNConfig(**base_rank)),
        "RankDANN+GroupDRO": lambda: RankDANN(
            RankDANNConfig(**{**base_rank, "use_group_dro": True})),
        "PathwaySparseNet": lambda: _inject(PathwaySparseNet(
            PathwaySparseConfig(**{**base_path, "lambda_adv_max": 0.0}))),
        "PathwaySparseDANN": lambda: _inject(PathwaySparseDANN(
            PathwaySparseConfig(**{**base_path, "lambda_adv_max": 0.20}))),
    }


def load_gmt_genes(path: Path, target: int | None = None) -> list[str]:
    """Gene universe of a GMT, optionally trimmed to WHOLE pathways.

    Trimming must keep pathways intact: an arbitrary gene subset pushes the
    per-pathway count below ``min_pathway_genes`` and every pathway is discarded
    (``load_pathway_gmt`` then raises "No pathways matched").
    """
    pathways: list[list[str]] = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                pathways.append(sorted(set(parts[2:])))
    if target is None:
        genes: set[str] = set()
        for p in pathways:
            genes.update(p)
        return sorted(genes)

    keep: set[str] = set()
    for p in sorted(pathways, key=len):
        if len(keep) + len(p) > target and len(keep) >= int(target * 0.9):
            continue
        keep.update(p)
        if len(keep) >= target:
            break
    return sorted(keep)


def e2e_loso(factory, cohort) -> dict:
    """LOSO using the model's own bio head (no external probe)."""
    meta = cohort.meta
    studies = meta["study"].to_numpy()
    y = meta["label"].to_numpy()
    scores = []
    for s in pd.unique(studies):
        te = np.where(studies == s)[0]
        tr = np.where(studies != s)[0]
        if len(np.unique(y[te])) < 2 or len(np.unique(y[tr])) < 2:
            continue
        model = factory().fit(cohort.X[tr], meta.iloc[tr].reset_index(drop=True))
        pred = model.predict(cohort.X[te])
        scores.append(f1_score(y[te], pred, average="macro"))
    if not scores:
        return {"f1_loso_e2e_mean": None, "n_folds_e2e": 0}
    return {"f1_loso_e2e_mean": round(float(np.mean(scores)), 4),
            "f1_loso_e2e_sd": round(float(np.std(scores, ddof=1)), 4)
            if len(scores) > 1 else None,
            "n_folds_e2e": len(scores)}


def run_synthetic(seeds: list[int]) -> pd.DataFrame:
    rows = []
    for seed in seeds:
        t0 = time.time()
        coh = simulate_cohort(n_genes=N_GENES, n_studies=N_STUDIES,
                              n_per_study=PER_STUDY, target_v=0.82, seed=seed)
        print(f"\n=== seed {seed}: {len(coh.meta)} samples x {coh.n_genes} genes "
              f"({time.time()-t0:.1f}s) ===", flush=True)

        for name, group in [(n, "A_single_sample") for n in BASELINES_A] + \
                            [(n, "B_cross_study") for n in BASELINES_B]:
            methods = GROUP_A if group == "A_single_sample" else GROUP_B
            res = evaluate_method(methods[name], coh, group, n_splits=3, seed=seed)
            d = res.summary()
            rows.append({"seed": seed, "model": name, "family": "baseline",
                         "mode": "probe", **{k: v for k, v in d.items()
                                             if k in ("f1_inflated_mean",
                                                      "f1_loso_mean", "f1_loso_sd",
                                                      "n_folds_loso")}})
            print(f"  {name:20s} probe  loso={d.get('f1_loso_mean')}", flush=True)

        for name, fac in nn_models(seed).items():
            res = evaluate_method(fac, coh, "A_single_sample", n_splits=3, seed=seed)
            d = res.summary()
            rows.append({"seed": seed, "model": name, "family": "neural",
                         "mode": "probe", **{k: v for k, v in d.items()
                                             if k in ("f1_inflated_mean",
                                                      "f1_loso_mean", "f1_loso_sd",
                                                      "n_folds_loso")}})
            e2e = e2e_loso(fac, coh)
            rows.append({"seed": seed, "model": name, "family": "neural",
                         "mode": "e2e", "f1_inflated_mean": None,
                         "f1_loso_mean": e2e.get("f1_loso_e2e_mean"),
                         "f1_loso_sd": e2e.get("f1_loso_e2e_sd"),
                         "n_folds_loso": e2e.get("n_folds_e2e")})
            print(f"  {name:20s} probe  loso={d.get('f1_loso_mean')} | "
                  f"e2e={e2e.get('f1_loso_e2e_mean')}", flush=True)
    return pd.DataFrame(rows)


def summarise(df: pd.DataFrame) -> pd.DataFrame:
    agg = (df.groupby(["model", "family", "mode"])["f1_loso_mean"]
             .agg(["mean", "std", "count"]).reset_index()
             .rename(columns={"mean": "loso_mean", "std": "loso_sd",
                              "count": "n_seeds"}))
    # paired Wilcoxon against tsp_rank (probe mode) across seeds
    ref = (df[(df.model == "tsp_rank") & (df["mode"] == "probe")]
           .set_index("seed")["f1_loso_mean"])
    pvals = []
    for _, row in agg.iterrows():
        sub = df[(df.model == row["model"]) & (df["mode"] == row["mode"])]
        sub = sub.set_index("seed")["f1_loso_mean"]
        common = ref.index.intersection(sub.index)
        if row["model"] == "tsp_rank":
            pvals.append(None)
            continue
        if len(common) < 5 or sub.loc[common].isna().any() or ref.loc[common].isna().any():
            pvals.append(None)
            continue
        try:
            pvals.append(round(float(wilcoxon(sub.loc[common], ref.loc[common]).pvalue), 4))
        except ValueError:
            pvals.append(None)
    agg["wilcoxon_vs_tsp_rank_p"] = pvals
    agg["significant"] = [
        (p is not None and p < 0.05) for p in agg["wilcoxon_vs_tsp_rank_p"]
    ]
    return agg.sort_values("loso_mean", ascending=False)


def run_real_smoke(seed: int = 2026) -> dict:
    """One LOSO pass on the T07a 76-sample real tissue cohort, single-class guard on."""
    try:
        from scripts.sandbox.real_geo.run_real_loso_expanded import build
    except Exception as exc:  # noqa: BLE001
        return {"available": False, "reason": f"import failed: {exc}"}
    root = REPO_ROOT / "tmp" / "geo_suppl"
    if not root.exists():
        return {"available": False, "reason": f"missing {root}"}
    try:
        coh = build(root)
    except SystemExit as exc:
        return {"available": False, "reason": str(exc)}
    out = {"available": True, "n_samples": int(len(coh.meta)),
           "n_genes": int(coh.n_genes), "models": {}}
    for name, fac in nn_models(seed).items():
        res = evaluate_method(fac, coh, "A_single_sample", n_splits=3, seed=seed)
        d = res.summary()
        out["models"][name] = {"probe_loso": d.get("f1_loso_mean"),
                               "n_folds": d.get("n_folds_loso"),
                               "unscorable": d.get("n_folds_loso_unscorable")}
        print(f"  [real] {name:20s} loso={d.get('f1_loso_mean')} "
              f"(folds={d.get('n_folds_loso')})", flush=True)
    for name in ("tsp_rank", "raw_log2_tpm"):
        res = evaluate_method(GROUP_A[name], coh, "A_single_sample",
                              n_splits=3, seed=seed)
        out["models"][name] = {"probe_loso": res.summary().get("f1_loso_mean")}
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seeds", type=int, default=DEFAULT_SEEDS)
    ap.add_argument("--real", action="store_true", help="also run the 76-sample smoke")
    ap.add_argument("--gmt", default=None,
                    help="real pathway GMT so Plan 2 sees genuine biology "
                         "(defaults to data/reference/tomato_itag4_go.gmt if present)")
    ap.add_argument("--out", default=str(INBOX))
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    seeds = list(range(2026, 2026 + args.seeds))

    global N_GENES
    gmt = Path(args.gmt) if args.gmt else GMT_PATH
    if gmt.exists():
        # Keep the cohort in the ~2k-gene regime (the full 9.8k universe makes
        # the simulated task trivially separable -- every baseline scored LOSO
        # 1.000), but take WHOLE pathways so the mask stays biologically real.
        genes = load_gmt_genes(gmt, target=2000)
        N_GENES = len(genes)
        GMT_GENES.extend(genes)
        print(f"real pathway GMT: {gmt.name} -> {len(genes)} genes (whole pathways)")
    else:
        print("no GMT found: Plan 2 will use the synthetic random mask")

    df = run_synthetic(seeds)
    df.to_csv(out / "nn_sim_multiseed_raw.csv", index=False)
    agg = summarise(df)
    agg.to_csv(out / "nn_sim_multiseed_summary.csv", index=False)
    print(f"\n=== summary (LOSO, {args.seeds} seeds) ===")
    print(agg.to_string(index=False))

    meta = {
        "task": "T10_nn_domain_gen_prototype",
        "n_genes": N_GENES, "n_studies": N_STUDIES, "per_study": list(PER_STUDY),
        "epochs": EPOCHS, "seeds": seeds,
        "protocol": "LOSO by study, single-class folds excluded",
        "gate": "neural model promotes only if paired Wilcoxon vs tsp_rank p<0.05",
    }
    if args.real:
        print("\n=== real 76-sample smoke ===")
        meta["real_smoke"] = run_real_smoke()
    (out / "nn_benchmark_meta.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
