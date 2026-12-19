#!/usr/bin/env python3
"""Extract Swish ``InfRV`` and bootstrap uncertainty from Salmon ``--numBootstraps`` output.

For every quant directory (``quant.sf``, ``aux_info/meta_info.json``,
``aux_info/bootstrap/bootstraps.gz``) this tool reads the bootstrap count matrix and writes
one row per ``(sample_id, gene_id)``:

    sample_id, gene_id, NumReads, TPM, InfRV_mean, InfRV_var, InfRV, boot_cv

- ``InfRV = max(0, (var - mean) / (mean + 5)) + 0.01``, the canonical Swish definition, with
  ``mean`` and ``var`` taken over the bootstrap abundances (unbiased sample variance, ``ddof=1``,
  as in ``fishpond::computeInfRV``); at least two bootstraps are required;
- ``boot_cv = sd / (mean + 1)`` (secondary);
- ``NumReads`` and ``TPM`` come from ``quant.sf``.

``bootstraps.gz`` is gzip-compressed binary floats laid out one bootstrap after another,
each a vector over the targets in ``quant.sf`` order (``num_bootstraps x num_targets``).  The
width (float32 or float64) is fixed by the file size; a size that fits neither is an error,
as is ``num_bootstraps = 0`` or a missing file.  Salmon's inferential replicates are not
rescaled here (Swish uses them as counts).

``--tx-map`` (two columns ``tx_id``, ``gene_id``) sums transcripts per gene in every
bootstrap before anything is computed.  The output is the arm table that
``evaluate_comparability_benchmark.py`` and ``score_comparability.py`` read.

    python extract_salmon_infrv.py --quant s1=salmon_out/S1 --quant s2=salmon_out/S2 \
        --tx-map tx2gene.tsv --out infrv.tsv

Standard library plus numpy and pandas.
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

COLUMNS = ("sample_id", "gene_id", "NumReads", "TPM", "InfRV_mean", "InfRV_var", "InfRV", "boot_cv")


class InfrvError(Exception):
    """A quant directory or input the extractor refuses."""


def inf_rv(mean: np.ndarray | float, var: np.ndarray | float) -> np.ndarray:
    """Swish InfRV = max(0, (var - mean) / (mean + 5)) + 0.01."""
    mean, var = np.asarray(mean, dtype=float), np.asarray(var, dtype=float)
    return np.maximum(0.0, (var - mean) / (mean + 5.0)) + 0.01


def read_bootstraps(path: Path, n_bootstraps: int, n_targets: int) -> np.ndarray:
    """The (n_bootstraps x n_targets) float matrix; the width is fixed by the file size."""
    try:
        raw = gzip.open(path, "rb").read()
    except OSError as exc:
        raise InfrvError(f"{path}: cannot read bootstraps ({exc})") from None
    for dtype in (np.float32, np.float64):
        if len(raw) == n_bootstraps * n_targets * np.dtype(dtype).itemsize:
            matrix = np.frombuffer(raw, dtype=dtype).reshape(n_bootstraps, n_targets).astype(np.float64)
            if np.isfinite(matrix).all():
                return matrix
    raise InfrvError(f"{path}: {len(raw)} bytes fit neither float32 nor float64 for "
                     f"{n_bootstraps} bootstraps x {n_targets} targets")


def write_bootstraps(path: Path, matrix: np.ndarray, dtype=np.float32) -> None:
    """Write a bootstrap matrix in Salmon's layout (the round-trip partner of read_bootstraps)."""
    with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as handle:
        handle.write(np.asarray(matrix, dtype=dtype).tobytes())


def read_tx_map(path: Path) -> pd.Series:
    """tx_id -> gene_id; a repeated identical row is one row, a conflicting one is an error."""
    table = pd.read_csv(path, sep="	", dtype=str).fillna("")
    if len(table.columns) < 2:
        raise InfrvError(f"{path}: --tx-map needs two columns tx_id and gene_id")
    table = table.iloc[:, :2].drop_duplicates()
    if (table.iloc[:, 0] == "").any() or (table.iloc[:, 1] == "").any():
        raise InfrvError(f"{path}: empty tx_id or gene_id")
    mapping = pd.Series(table.iloc[:, 1].values, index=table.iloc[:, 0].values)
    if mapping.index.duplicated().any():
        bad = mapping.index[mapping.index.duplicated()][0]
        raise InfrvError(f"{path}: transcript {bad} is mapped to more than one gene")
    return mapping


def quant_table(quant_dir: Path, sample_id: str, tx_map: pd.Series | None = None) -> pd.DataFrame:
    """The long-table rows of one Salmon quant directory."""
    quant_sf, meta_json = quant_dir / "quant.sf", quant_dir / "aux_info" / "meta_info.json"
    boot_gz = quant_dir / "aux_info" / "bootstrap" / "bootstraps.gz"
    if not quant_sf.exists():
        raise InfrvError(f"{quant_dir}: no quant.sf")
    quant = pd.read_csv(quant_sf, sep="\t")
    if list(quant.columns) != ["Name", "Length", "EffectiveLength", "TPM", "NumReads"]:
        raise InfrvError(f"{quant_sf}: not a Salmon quant.sf (columns {list(quant.columns)})")
    if quant["Name"].duplicated().any():
        raise InfrvError(f"{quant_sf}: duplicated transcript names")
    try:
        meta = json.loads(meta_json.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise InfrvError(f"{meta_json}: cannot read meta_info.json ({exc})") from None
    n_bootstraps = meta.get("num_bootstraps")
    if not isinstance(n_bootstraps, int) or n_bootstraps < 2:
        raise InfrvError(f"{quant_dir}: num_bootstraps is {n_bootstraps!r}; the sample variance needs at least 2, "
                         "rerun Salmon with --numBootstraps")
    if not boot_gz.exists():
        raise InfrvError(f"{quant_dir}: {boot_gz} is missing although num_bootstraps = {n_bootstraps}")
    boots = read_bootstraps(boot_gz, n_bootstraps, len(quant))
    if (boots < 0).any():
        raise InfrvError(f"{boot_gz}: negative bootstrap abundance")

    if tx_map is None:
        gene = pd.Series(quant["Name"].astype(str).values, index=np.arange(len(quant)))
    else:
        gene = quant["Name"].astype(str).map(tx_map)
        if gene.isna().any():
            missing = quant["Name"][gene.isna()].iloc[0]
            raise InfrvError(f"{quant_dir}: transcript {missing} is not in --tx-map")
    frame = pd.DataFrame({"gene_id": gene.values, "NumReads": quant["NumReads"].values,
                          "TPM": quant["TPM"].values, "row": np.arange(len(quant))})
    grouped = frame.groupby("gene_id", sort=False)[["NumReads", "TPM"]].sum().reset_index()
    out = pd.DataFrame({"gene_id": grouped["gene_id"].astype(str), "NumReads": grouped["NumReads"].values,
                        "TPM": grouped["TPM"].values})
    if tx_map is None:
        counts = boots
    else:
        index = {gene_id: i for i, gene_id in enumerate(out["gene_id"])}
        member = np.array([index[g] for g in gene.values])
        counts = np.zeros((n_bootstraps, len(out)))
        np.add.at(counts.T, member, boots.T)
    mean = counts.mean(axis=0)
    var = counts.var(axis=0, ddof=1)                           # unbiased sample variance, as fishpond::computeInfRV
    sd = np.sqrt(var)
    out.insert(0, "sample_id", sample_id)
    out["InfRV_mean"] = mean
    out["InfRV_var"] = var
    out["InfRV"] = inf_rv(mean, var)
    out["boot_cv"] = sd / (mean + 1.0)
    return out[list(COLUMNS)]


def extract(quant_dirs: dict[str, Path], tx_map: pd.Series | None = None) -> pd.DataFrame:
    """Rows of every quant directory, in the order given."""
    mapping = read_tx_map(tx_map) if tx_map is not None else None
    tables = [quant_table(Path(path), sample_id, mapping) for sample_id, path in quant_dirs.items()]
    table = pd.concat(tables, ignore_index=True)
    if table.duplicated(["sample_id", "gene_id"]).any():
        raise InfrvError("duplicated (sample_id, gene_id) rows; check --tx-map")
    return table


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quant", action="append", required=True, metavar="SAMPLE_ID=DIR",
                    help="Salmon quant directory of a sample; repeat for every sample")
    ap.add_argument("--tx-map", type=Path, default=None, help="TSV with tx_id and gene_id to aggregate transcripts")
    ap.add_argument("--out", type=Path, required=True, help="output long table (TSV)")
    args = ap.parse_args(argv)
    try:
        quant_dirs = {}
        for item in args.quant:
            sample_id, _, path = item.partition("=")
            if not sample_id or not path or sample_id in quant_dirs:
                raise InfrvError(f"--quant expects SAMPLE_ID=DIR with distinct ids, got {item!r}")
            quant_dirs[sample_id] = Path(path)
        table = extract(quant_dirs, args.tx_map)
    except InfrvError as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        return 1
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out, sep="\t", index=False, float_format="%.6g", lineterminator="\n")
    print(json.dumps({"rows": len(table), "samples": len(quant_dirs), "out": str(args.out)}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
