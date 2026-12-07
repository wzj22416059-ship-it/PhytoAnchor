#!/usr/bin/env python
"""T06.5 -- run the normalisation benchmark directly on a real TPM matrix.

The AWS pipeline will drop ``tomato_*_tpm_matrix.tsv.gz`` (genes x samples) next
to a manifest from ``data/manifests/``. This CLI glues the two together and runs
the same ``inflated`` vs ``LOSO`` evaluation the sandbox uses on synthetic data.

Orientation is detected automatically: whoever's axis matches the manifest's
sample ids is treated as the sample axis, so both genes x samples and
samples x genes work.

Examples
--------
Smoke test (no real data needed -- synthesises a matrix and manifest)::

    python scripts/sandbox/norm_bench/run_real_matrix.py --smoke

Real run once AWS lands the matrices::

    python scripts/sandbox/norm_bench/run_real_matrix.py \
        --matrix /scratch/out/tomato_task4_tpm_matrix.tsv.gz \
        --manifest data/manifests/tomato_task4_cultivar_leaf_v1.csv \
        --task task4

Notes
-----
* ``--task task2`` labels by ``tissue_v2`` (tissue identification).
* ``--task task4`` labels by ``canonical_cultivar`` (cultivar identification).
* Samples whose label is empty are dropped; so are studies with fewer than
  ``--min-per-study`` samples, because a 1-sample LOSO fold cannot be scored.
"""

from __future__ import annotations

import argparse
import gzip
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.norm_bench import GROUP_A, GROUP_B  # noqa: E402
from scripts.sandbox.norm_bench.evaluate import evaluate_method  # noqa: E402

TASK_LABEL_COL = {"task2": "tissue_v2", "task4": "canonical_cultivar"}


@dataclass
class RealCohort:
    X: np.ndarray
    meta: pd.DataFrame
    n_genes: int
    source: str
    dropped: dict


# --------------------------------------------------------------------- loading
def load_matrix(path: Path) -> pd.DataFrame:
    """Read a TSV(.gz) expression matrix, index = first column."""
    return pd.read_csv(path, sep="\t", index_col=0)


def detect_orientation(matrix: pd.DataFrame, sample_ids: set[str]) -> str:
    """Return ``'genes_x_samples'`` or ``'samples_x_genes'``."""
    col_hits = len(sample_ids & set(map(str, matrix.columns)))
    idx_hits = len(sample_ids & set(map(str, matrix.index)))
    if col_hits == 0 and idx_hits == 0:
        raise ValueError(
            "neither axis of the matrix matches the manifest sample ids -- "
            f"columns sample: {list(matrix.columns[:3])}, "
            f"index sample: {list(matrix.index[:3])}, "
            f"manifest sample: {sorted(sample_ids)[:3]}"
        )
    return "genes_x_samples" if col_hits >= idx_hits else "samples_x_genes"


def load_real_cohort(
    matrix_path: Path,
    manifest_path: Path,
    task: str = "task4",
    label_col: str | None = None,
    study_col: str = "gse",
    sample_col: str = "gsm",
    min_per_study: int = 3,
    min_label_count: int = 2,
    exclude_mutants: bool = False,
) -> RealCohort:
    """Align a TPM matrix with a manifest and build a benchmark-ready cohort."""
    manifest = pd.read_csv(manifest_path, low_memory=False)
    for col in (sample_col, study_col):
        if col not in manifest.columns:
            raise ValueError(f"manifest has no '{col}' column; got {list(manifest.columns)}")

    label_col = label_col or TASK_LABEL_COL.get(task)
    if label_col is None or label_col not in manifest.columns:
        raise ValueError(
            f"manifest has no label column '{label_col}'; got {list(manifest.columns)}"
        )

    dropped: dict = {}

    if exclude_mutants and "is_engineered_or_mutant" in manifest.columns:
        mask = manifest["is_engineered_or_mutant"].astype(str).str.lower().isin(["true", "1"])
        dropped["engineered_or_mutant"] = int(mask.sum())
        manifest = manifest[~mask]

    manifest = manifest.copy()
    manifest["sample_id"] = manifest[sample_col].astype(str)
    manifest["study"] = manifest[study_col].astype(str)
    manifest["label"] = manifest[label_col].astype(str).str.strip()
    manifest = manifest.drop_duplicates("sample_id")

    n0 = len(manifest)
    manifest = manifest[manifest["label"].ne("") & manifest["label"].ne("nan")
                        & manifest["label"].ne("None")]
    dropped["empty_label"] = n0 - len(manifest)

    matrix = load_matrix(matrix_path)
    orient = detect_orientation(matrix, set(manifest["sample_id"]))
    if orient == "genes_x_samples":
        matrix = matrix.T
    matrix.index = matrix.index.astype(str)

    common = [s for s in manifest["sample_id"] if s in set(matrix.index)]
    dropped["not_in_matrix"] = len(manifest) - len(common)
    if not common:
        raise ValueError("no manifest sample is present in the matrix")

    manifest = manifest.set_index("sample_id").loc[common].reset_index()
    X = matrix.loc[common].to_numpy(dtype=np.float64)

    # drop uninformative genes and impossible values
    good_gene = np.isfinite(X).all(axis=0) & (X.std(axis=0) > 0) & (X >= 0).all(axis=0)
    dropped["bad_or_constant_genes"] = int((~good_gene).sum())
    X = X[:, good_gene]

    # drop under-powered studies / labels
    per_study = manifest.groupby("study").size()
    keep_studies = set(per_study[per_study >= min_per_study].index)
    dropped["small_studies"] = int(len(per_study) - len(keep_studies))
    keep = manifest["study"].isin(keep_studies)
    manifest, X = manifest[keep].reset_index(drop=True), X[keep.to_numpy()]

    per_label = manifest.groupby("label").size()
    keep_labels = set(per_label[per_label >= min_label_count].index)
    dropped["rare_labels"] = int(len(per_label) - len(keep_labels))
    keep = manifest["label"].isin(keep_labels)
    manifest, X = manifest[keep].reset_index(drop=True), X[keep.to_numpy()]

    meta = manifest[["sample_id", "study", "label"]].copy()
    return RealCohort(X=X, meta=meta, n_genes=int(X.shape[1]),
                      source=f"{matrix_path.name} [{orient}] + {manifest_path.name}",
                      dropped=dropped)


# ------------------------------------------------------------------- benchmark
def benchmark_cohort(cohort: RealCohort, classifier: str = "logreg",
                     n_splits: int = 5, seed: int = 2026) -> pd.DataFrame:
    rows = []
    for group, methods in (("A_single_sample", GROUP_A), ("B_cross_study", GROUP_B)):
        for name, factory in methods.items():
            res = evaluate_method(factory, cohort, group=group, n_splits=n_splits,
                                  seed=seed, classifier=classifier)
            d = res.summary()
            d["classifier"] = classifier
            d["n_samples"] = len(cohort.meta)
            d["n_studies"] = int(cohort.meta["study"].nunique())
            d["n_genes"] = cohort.n_genes
            d["n_labels"] = int(cohort.meta["label"].nunique())
            rows.append(d)
            print(f"  {name:16s} inflated={d.get('f1_inflated_mean')} "
                  f"loso={d.get('f1_loso_mean')} {d.get('status')}")
    df = pd.DataFrame(rows)
    order = ["method", "group", "status", "classifier", "n_samples", "n_studies",
             "n_genes", "n_labels", "single_sample_invariant", "f1_inflated_mean",
             "f1_inflated_sd", "f1_loso_mean", "f1_loso_sd", "f1_drop", "note"]
    return df[[c for c in order if c in df.columns]]


# ---------------------------------------------------------------------- smoke
def make_smoke_fixture(tmp: Path) -> tuple[Path, Path]:
    """Synthesise a genes x samples TSV.GZ + manifest so the loader path is tested."""
    rng = np.random.default_rng(0)
    studies = [f"GSE{91000 + i}" for i in range(6)]
    cultivars = ["M82", "Moneymaker", "Micro-Tom", "Ailsa Craig"]
    n_genes = 800
    base = rng.normal(5, 1, n_genes)
    effect = rng.normal(0, 0.6, (n_genes, len(cultivars)))
    marker = rng.random(n_genes) < 0.12
    study_gene = rng.normal(0, 0.40, (n_genes, len(studies)))   # batch effect
    proto_mask = rng.random(n_genes) < 0.10
    global_shift = rng.integers(-1, 2, len(studies)) * 0.1375    # 10% protocol offset

    cols, rows = [], []
    for si, study in enumerate(studies):
        prim = cultivars[si % len(cultivars)]
        sec = cultivars[(si + 2) % len(cultivars)]
        for j in range(28):
            label = prim if j < 24 else sec
            sample = f"{study}_{j:03d}"
            logx = base + np.where(marker, effect[:, cultivars.index(label)], 0.0)
            logx = logx + study_gene[:, si]
            logx = logx + rng.normal(0, 0.45, n_genes)
            x = np.power(2.0, logx)
            x = x / x.sum() * 1e6
            x = x * (2.0 ** global_shift[si])
            x[proto_mask] *= 2.0 ** rng.choice([-0.75, 0.75], proto_mask.sum())
            cols.append(sample)
            rows.append((study, label, sample, x))
    X = np.vstack([r[3] for r in rows])   # already TPM-normalised + protocol-shifted
    mat = pd.DataFrame(X.T, index=[f"GENE{i:04d}" for i in range(n_genes)], columns=cols)

    mat_path = tmp / "tomato_task4_tpm_matrix.tsv.gz"
    with gzip.open(mat_path, "wt", encoding="utf-8") as fh:
        mat.to_csv(fh, sep="\t")

    manifest = pd.DataFrame(
        [{"task": "Task4_Cultivar", "gse": r[0], "gsm": r[2],
          "tissue_v2": "leaf", "canonical_cultivar": r[1],
          "is_engineered_or_mutant": False} for r in rows]
    )
    man_path = tmp / "tomato_task4_cultivar_leaf_v1.csv"
    manifest.to_csv(man_path, index=False)
    return mat_path, man_path


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--matrix", type=Path, help="genes x samples TSV(.gz)")
    ap.add_argument("--manifest", type=Path, help="cohort manifest CSV")
    ap.add_argument("--task", default="task4", choices=sorted(TASK_LABEL_COL))
    ap.add_argument("--label-col", default=None)
    ap.add_argument("--study-col", default="gse")
    ap.add_argument("--sample-col", default="gsm")
    ap.add_argument("--min-per-study", type=int, default=3)
    ap.add_argument("--exclude-mutants", action="store_true",
                    help="drop is_engineered_or_mutant == True rows (task4 only)")
    ap.add_argument("--classifier", default="logreg",
                    choices=["logreg", "linsvc", "centroid"])
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--smoke", action="store_true",
                    help="synthesise a TSV.GZ + manifest, then run the real loader")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    if args.smoke:
        tmp = Path(tempfile.mkdtemp(prefix="t06_smoke_"))
        mat_path, man_path = make_smoke_fixture(tmp)
        print(f"smoke fixture -> {tmp}")
        args.matrix, args.manifest = mat_path, man_path
        if args.out is None:
            args.out = tmp / "real_matrix_smoke_summary.csv"
    if args.matrix is None or args.manifest is None:
        ap.error("--matrix and --manifest are required unless --smoke is given")

    print(f"matrix   : {args.matrix}")
    print(f"manifest : {args.manifest}")
    cohort = load_real_cohort(
        args.matrix, args.manifest, task=args.task, label_col=args.label_col,
        study_col=args.study_col, sample_col=args.sample_col,
        min_per_study=args.min_per_study, exclude_mutants=args.exclude_mutants,
    )
    print(f"cohort   : {len(cohort.meta)} samples x {cohort.n_genes} genes, "
          f"{cohort.meta['study'].nunique()} studies, "
          f"{cohort.meta['label'].nunique()} labels")
    print(f"dropped  : {cohort.dropped}\n")

    df = benchmark_cohort(cohort, classifier=args.classifier,
                          n_splits=args.folds, seed=args.seed)

    out = args.out or (REPO_ROOT / "tasks" / "inbox" / "T06_norm_v2_and_snp"
                       / f"real_matrix_{args.task}_summary.csv")
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
