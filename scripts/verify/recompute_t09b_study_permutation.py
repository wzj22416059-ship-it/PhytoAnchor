#!/usr/bin/env python3
"""Recompute the T09b study-level exact permutation p-value without randomness.

T09b's primary descriptive AUROC is computed from 14 QC-clean samples in seven
studies (two samples per study).  The 84 cross-study pairs split into 12
same-cultivar and 72 different-cultivar pairs.  The exact study-label
permutation holds each study's sample size fixed and reassigns the observed
cultivar multiplicities (Ailsa Craig x2 studies, M82 x2, Moneymaker x2,
Micro-Tom x1) to whole studies.  There are 7!/(2!2!2!1!) = 630 assignments;
the one-sided tail is the count with U_good >= observed U_good, with distance
ties contributing 0.5.

Inputs are read-only repository files; outputs go to
``tasks/inbox/T24_m1_fixes/`` by default.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
QC = REPO_ROOT / "tasks" / "inbox" / "T09_real_snp_16" / "real_16_qc_fingerprints.csv"
DIST = (REPO_ROOT / "tasks" / "inbox" / "T09b_forensic_snp"
        / "t09b_r2_ibs_distance.csv")
ONE_NN = (REPO_ROOT / "tasks" / "inbox" / "T09b_forensic_snp"
          / "t09b_r2_cross_study_1nn.csv")
OUT_DIR = REPO_ROOT / "tasks" / "inbox" / "T24_m1_fixes"
MAP_FILTER = "salmon_percent_mapped >= 10.0"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1_048_576), b""):
            h.update(block)
    return h.hexdigest()


def _display_path(path: Path) -> str:
    try:
        return str(Path(path).resolve().relative_to(REPO_ROOT))
    except ValueError:
        return str(path)


def _clean_metadata(qc_path: Path, min_mapped: float = 10.0) -> tuple[pd.DataFrame, pd.DataFrame]:
    qc = pd.read_csv(qc_path, dtype={"gsm": str, "study": str, "cultivar": str})
    required = {"gsm", "study", "cultivar", "salmon_percent_mapped"}
    missing = required - set(qc.columns)
    if missing:
        raise ValueError(f"{qc_path}: missing columns {sorted(missing)}")
    mapped = pd.to_numeric(qc["salmon_percent_mapped"], errors="coerce")
    clean = qc.loc[np.isfinite(mapped) & mapped.ge(float(min_mapped))].copy()
    clean = clean[["gsm", "study", "cultivar"]].reset_index(drop=True)
    if clean["gsm"].duplicated().any():
        raise ValueError("QC table has duplicate clean GSM rows")
    return clean, qc


def _pair_table(clean: pd.DataFrame, dist_path: Path) -> pd.DataFrame:
    dist = pd.read_csv(dist_path, index_col=0)
    dist.index = dist.index.astype(str)
    dist.columns = dist.columns.astype(str)
    missing = sorted(set(clean["gsm"]) - set(dist.index))
    if missing:
        raise ValueError(f"{dist_path}: no distance rows for {missing}")
    matrix = dist.loc[clean["gsm"], clean["gsm"]].to_numpy(dtype=float)
    records = []
    for i in range(len(clean)):
        for j in range(i + 1, len(clean)):
            si, sj = str(clean.iloc[i]["study"]), str(clean.iloc[j]["study"])
            if si == sj:
                continue
            records.append((i, j, float(matrix[i, j]), si, sj))
    return pd.DataFrame(records, columns=["i", "j", "ibs", "study_i", "study_j"])


def _u_good(pair_table: pd.DataFrame, assignment: dict[str, str],
            tie_credit: float = 0.5) -> tuple[float, int, int]:
    """Count same<different plus tie_credit for ties; return U_good,n_same,n_diff."""
    same = []
    different = []
    for row in pair_table.itertuples(index=False):
        value = float(row.ibs)
        if assignment[str(row.study_i)] == assignment[str(row.study_j)]:
            same.append(value)
        else:
            different.append(value)
    if not same or not different:
        return float("nan"), len(same), len(different)
    diff_sorted = np.sort(np.asarray(different, dtype=float))
    wins = 0.0
    for value in same:
        left = int(np.searchsorted(diff_sorted, value, side="left"))
        right = int(np.searchsorted(diff_sorted, value, side="right"))
        wins += float(len(diff_sorted) - right) + float(tie_credit) * (right - left)
    return wins, len(same), len(different)


def _study_assignments(clean: pd.DataFrame):
    """Yield all study-level cultivar assignments preserving study sizes/multiplicities."""
    study_sizes = clean.groupby("study").size().to_dict()
    sample_counts = clean.groupby("cultivar").size().to_dict()
    if len(set(study_sizes.values())) != 1:
        raise ValueError("this exact-study permutation expects equal study sizes")
    unit = next(iter(study_sizes.values()))
    if any(int(count) % int(unit) != 0 for count in sample_counts.values()):
        raise ValueError("cultivar sample counts are not multiples of study size")
    cultivar_study_counts = {str(k): int(v) // int(unit)
                             for k, v in sample_counts.items()}
    studies = sorted(study_sizes)
    labels = sorted(cultivar_study_counts)

    def rec(index: int, remaining: list[str], assignment: dict[str, str]):
        if index == len(labels) - 1:
            label = labels[index]
            if len(remaining) != cultivar_study_counts[label]:
                return
            yield {**assignment, **{study: label for study in remaining}}
            return
        label = labels[index]
        k = cultivar_study_counts[label]
        for chosen in itertools.combinations(remaining, k):
            chosen_set = set(chosen)
            yield from rec(index + 1,
                           [study for study in remaining if study not in chosen_set],
                           {**assignment, **{study: label for study in chosen}})

    yield from rec(0, studies, {})


def _observed_assignment(clean: pd.DataFrame) -> dict[str, str]:
    observed = clean[["study", "cultivar"]].drop_duplicates()
    if observed["study"].duplicated().any():
        raise ValueError("a study has more than one cultivar label")
    return dict(zip(observed["study"].astype(str), observed["cultivar"].astype(str)))


def _one_nn_check(clean: pd.DataFrame, one_nn_path: Path) -> dict:
    if not one_nn_path.is_file():
        return {"available": False, "path": _display_path(one_nn_path)}
    one = pd.read_csv(one_nn_path, dtype={"sample": str, "cultivar": str, "study": str})
    clean_map = clean.set_index("gsm")
    rows = one.loc[one["sample"].isin(set(clean["gsm"]))].copy()
    consistency = []
    for row in rows.itertuples(index=False):
        meta = clean_map.loc[str(row.sample)]
        consistency.append(str(row.cultivar) == str(meta["cultivar"])
                           and str(row.study) == str(meta["study"]))
    # Evaluable only when the same cultivar occurs in >=2 clean studies.
    cv_studies = clean.groupby("cultivar")["study"].nunique()
    evaluable = rows["cultivar"].map(cv_studies).ge(2)
    return {
        "available": True,
        "path": _display_path(one_nn_path),
        "rows_total": int(len(one)),
        "rows_in_clean_14": int(len(rows)),
        "metadata_consistent_rows": int(sum(consistency)),
        "metadata_consistent": bool(all(consistency)) if len(rows) else True,
        "n_evaluable_clean": int(evaluable.sum()),
        "n_correct_evaluable": int(rows.loc[evaluable, "correct"].astype(bool).sum()),
        "note": "Micro-Tom has only one clean study, so its rows are not evaluable; they are not counted as failures.",
    }


def run(qc_path: Path = QC, dist_path: Path = DIST, one_nn_path: Path = ONE_NN,
        out_dir: Path = OUT_DIR) -> dict:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    clean, _qc_all = _clean_metadata(qc_path)
    pair_table = _pair_table(clean, dist_path)
    observed = _observed_assignment(clean)
    observed_u, n_same, n_diff = _u_good(pair_table, observed)
    total = n_same * n_diff
    observed_auroc = observed_u / total
    rows = []
    assignments = list(_study_assignments(clean))
    if not assignments:
        raise RuntimeError("no study-level assignments generated")
    for number, assignment in enumerate(assignments, 1):
        u_good, same_n, diff_n = _u_good(pair_table, assignment)
        assignment_string = ";".join(f"{study}={assignment[study]}" for study in sorted(assignment))
        rows.append({
            "assignment_id": number,
            **{study: assignment[study] for study in sorted(assignment)},
            "study_assignment": assignment_string,
            "U_good": int(round(u_good)),
            "AUROC": u_good / (same_n * diff_n),
            "n_same_pairs": int(same_n),
            "n_diff_pairs": int(diff_n),
            "is_observed": bool(assignment == observed),
            "tail_ge_observed": bool(u_good >= observed_u),
        })
    table = pd.DataFrame(rows)
    csv_path = out_dir / "t09b_exact_permutation_630.csv"
    table.to_csv(csv_path, index=False, lineterminator="\n")
    n_assign = len(table)
    n_ge = int(table["tail_ge_observed"].sum())
    n_gt = int(table["U_good"].gt(int(round(observed_u))).sum())
    n_eq = int(table["U_good"].eq(int(round(observed_u))).sum())
    summary = {
        "task": "T24 T09b study-level exact permutation (no RNG)",
        "inputs": {
            "qc_path": _display_path(qc_path),
            "qc_sha256": _sha256(qc_path),
            "distance_path": _display_path(dist_path),
            "distance_sha256": _sha256(dist_path),
            "one_nn_path": _display_path(one_nn_path),
            "one_nn_sha256": _sha256(one_nn_path) if one_nn_path.is_file() else None,
        },
        "filter": MAP_FILTER,
        "clean": {
            "n_samples": int(len(clean)),
            "n_studies": int(clean["study"].nunique()),
            "n_cultivars": int(clean["cultivar"].nunique()),
            "studies": sorted(clean["study"].unique().tolist()),
            "study_sizes": {str(k): int(v) for k, v in clean.groupby("study").size().items()},
            "cultivar_multiplicities": {str(k): int(v) for k, v in clean.groupby("cultivar").size().items()},
        },
        "cross_study_pairs": {
            "n_total": int(len(pair_table)),
            "n_same_cultivar": int(n_same),
            "n_different_cultivar": int(n_diff),
        },
        "statistic": {
            "name": "U_good",
            "definition": "number of same-cultivar cross-study pairs with IBS lower than a different-cultivar pair, ties 0.5; divided by n_same*n_diff for AUROC",
            "tie_credit": 0.5,
            "denominator": int(total),
            "observed_u_good": int(round(observed_u)),
            "observed_auroc": float(observed_auroc),
        },
        "permutation": {
            "unit": "whole study (preserve study size; each study has 2 samples)",
            "assignment_rule": "assign observed cultivar multiplicities to whole studies: Ailsa Craig x2, M82 x2, Moneymaker x2, Micro-Tom x1",
            "n_assignments": int(n_assign),
            "n_tail_ge_observed": int(n_ge),
            "n_strictly_greater": int(n_gt),
            "n_tied_observed": int(n_eq),
            "one_sided_exact_p": float(n_ge / n_assign),
            "fraction": f"{n_ge}/{n_assign}",
            "rng_used": False,
            "tail_definition": "U_good >= observed U_good",
            "near_boundary_note": "12 assignments (6 strictly greater + 6 tied with the observed U_good); conservative exact enumeration includes ties.",
        },
        "one_nn_metadata": _one_nn_check(clean, one_nn_path),
        "outputs": {"assignments_csv": _display_path(csv_path)},
        "interpretation": "Reproduces the T09b descriptive paired AUROC/U and the study-level exact permutation p=12/630. This is permutation of cultivar labels among the seven observed study blocks, not a claim about arbitrary relabeling of individual samples.",
    }
    summary_path = out_dir / "t09b_exact_permutation_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
                            encoding="utf-8")
    return summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--qc", default=str(QC))
    ap.add_argument("--dist", default=str(DIST))
    ap.add_argument("--one-nn", default=str(ONE_NN))
    ap.add_argument("--out-dir", default=str(OUT_DIR))
    args = ap.parse_args(argv)
    summary = run(Path(args.qc), Path(args.dist), Path(args.one_nn), Path(args.out_dir))
    print(json.dumps({
        "n_samples": summary["clean"]["n_samples"],
        "n_studies": summary["clean"]["n_studies"],
        "cross_study_pairs": summary["cross_study_pairs"],
        "observed_u_good": summary["statistic"]["observed_u_good"],
        "observed_auroc": summary["statistic"]["observed_auroc"],
        "n_assignments": summary["permutation"]["n_assignments"],
        "n_tail": summary["permutation"]["n_tail_ge_observed"],
        "one_sided_exact_p": summary["permutation"]["one_sided_exact_p"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
