#!/usr/bin/env python
"""T19 verification: canonical study ids, M3 scores and LOSO folds are invariant.

This complements ``study_dedup.row_shuffle_invariance`` (which compares the
canonical GSM->study map and the study partition) by actually computing an M3
signature and the tissue_v2 fold partition under 10 independent metadata-row
shuffles.  The M3 signature uses a deterministic 400-gene / ~200-pair subset so
the check is fast while still exercising the real expression matrix.
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.coexpr.coexpr_engine import (  # noqa: E402
    corr_within_study,
    filter_expressed,
    load_expression,
    load_metadata,
)
from scripts.sandbox.coexpr.study_dedup import (  # noqa: E402
    canonical_study_assignment,
    collect_gsm_gse_sets,
    load_membership_frames,
)

TPM = REPO_ROOT / "data" / "pilot_260" / "tomato_full_tpm_matrix.tsv.gz"
QC = REPO_ROOT / "data" / "pilot_260" / "tomato_full_qc_fingerprints.csv"
CANON = REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
MANIFEST = REPO_ROOT / "data" / "manifests" / "tomato_pilot_284_srr_resolved.csv"
OUT = REPO_ROOT / "tasks" / "inbox" / "T19_evidence_cards"


def main() -> int:
    qc = pd.read_csv(QC, usecols=["gsm"])
    samples = qc["gsm"].astype(str).tolist()
    raw = load_expression(TPM)
    mat = filter_expressed(raw, 1.0, 10)
    meta0 = load_metadata(QC, CANON, list(mat.columns))
    tissue = meta0["tissue_v2"].astype(str).to_numpy()

    canon, manifest = load_membership_frames(CANON, MANIFEST)
    base_map = canonical_study_assignment(
        collect_gsm_gse_sets(canon, manifest, samples))

    rng = np.random.default_rng(19)
    Xall = mat.to_numpy(dtype=np.float64)
    nonzero = np.where(np.ptp(Xall, axis=1) > 0)[0]
    sel = np.sort(rng.choice(nonzero, size=min(400, len(nonzero)), replace=False))
    sub = mat.iloc[sel]
    pi = rng.integers(0, len(sub), 200)
    pj = rng.integers(0, len(sub), 200)
    keep = pi != pj
    pi, pj = pi[keep], pj[keep]

    def labels_for(mapping):
        meta = meta0.copy()
        meta["study"] = [mapping[str(g)] for g in mat.columns]
        return meta

    def m3_signature(meta):
        r, used = corr_within_study(sub, meta, pi, pj, min_n=4,
                                    weighting="linear_df",
                                    zero_var_mode="nan_mask")
        return np.asarray(r, dtype=np.float64), used

    def fold_partition(meta):
        studies = meta["study"].astype(str).to_numpy()
        folds = []
        for s in sorted(pd.unique(studies)):
            te = np.where(studies == s)[0]
            classes = sorted(set(tissue[te]))
            folds.append((s, len(classes) >= 2,
                          tuple(sorted(meta.index[te].astype(str)))))
        return folds

    base_meta = labels_for(base_map)
    base_r, base_used = m3_signature(base_meta)
    base_folds = fold_partition(base_meta)
    rows = []
    rng_shuffle = np.random.default_rng(20261216)
    for i in range(10):
        c2 = canon.iloc[rng_shuffle.permutation(len(canon))].reset_index(drop=True)
        m2 = manifest.iloc[rng_shuffle.permutation(len(manifest))].reset_index(drop=True)
        map2 = canonical_study_assignment(collect_gsm_gse_sets(c2, m2, samples))
        meta2 = labels_for(map2)
        r2, used2 = m3_signature(meta2)
        f2 = fold_partition(meta2)
        rows.append({
            "shuffle": i,
            "mapping_equal": map2 == base_map,
            "m3_equal": bool(np.array_equal(r2, base_r, equal_nan=True)),
            "m3_used_equal": used2 == base_used,
            "m3_hash": hashlib.sha256(np.round(r2, 12).tobytes()).hexdigest(),
            "fold_partition_equal": repr(f2) == repr(base_folds),
            "fold_hash": hashlib.sha256(repr(f2).encode()).hexdigest(),
        })

    out = {
        "task": "T19 study-dedup M3/LOSO score invariance under metadata row shuffles",
        "n_shuffles": 10,
        "n_genes_m3_subset": int(len(sub)),
        "n_pairs_m3": int(len(pi)),
        "n_samples": int(len(samples)),
        "base_m3_signature_sha256": hashlib.sha256(
            np.round(base_r, 12).tobytes()).hexdigest(),
        "base_fold_partition_sha256": hashlib.sha256(
            repr(base_folds).encode()).hexdigest(),
        "all_mapping_equal": all(x["mapping_equal"] for x in rows),
        "all_m3_equal": all(x["m3_equal"] for x in rows),
        "all_m3_used_equal": all(x["m3_used_equal"] for x in rows),
        "all_fold_partition_equal": all(x["fold_partition_equal"] for x in rows),
        "fold_partition_detail": [
            {"study": s, "scorable": sc, "n_test": len(gs)}
            for s, sc, gs in base_folds
        ],
        "per_shuffle": rows,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "study_dedup_score_invariance.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: out[k] for k in (
        "n_shuffles", "n_genes_m3_subset", "n_pairs_m3",
        "all_mapping_equal", "all_m3_equal", "all_m3_used_equal",
        "all_fold_partition_equal")}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
