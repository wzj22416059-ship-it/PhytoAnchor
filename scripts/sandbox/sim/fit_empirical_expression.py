#!/usr/bin/env python3
"""Fit the abundance model of the simulator to the public tomato matrices in the repo.

``BENCHMARK_PROTOCOL.md`` asks for true abundances ``E_{h,s}`` "sampled from empirical
tomato fruit/leaf log-normal/NB count distributions".  This script reads the two public
matrices under ``data/pilot_260/`` and writes the three numbers the simulator configs use:

- ``base_tpm_log_mean`` / ``base_tpm_log_sd``: mean and SD of ``ln(TPM)`` over the
  transcripts with ``TPM >= 1`` in a library (median over the libraries of the pilot cohort);
- ``nb_dispersion``: the negative-binomial dispersion ``phi`` with ``Var = mu + phi * mu^2``,
  taken per gene across the ``n = 507`` fruit-pericarp BIL/IL libraries of ``GSE151451``
  (genes with mean count ``>= 20``) and reported as the median.

Nothing here touches a held-out dataset.  The output records the SHA-256 of both inputs so
the configs can cite it.

    python fit_empirical_expression.py --out configs/empirical_fit.json
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
TPM_MATRIX = REPO / "data" / "pilot_260" / "tomato_full_tpm_matrix.tsv.gz"
COUNT_MATRIX = REPO / "data" / "pilot_260" / "GSE151451_processed_ind-count.tsv.gz"
EXPRESSED_TPM = 1.0
MIN_MEAN_COUNT = 20.0


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def median(values: list[float]) -> float:
    ordered = sorted(values)
    n = len(ordered)
    if not n:
        raise ValueError("median of an empty list")
    return 0.5 * (ordered[(n - 1) // 2] + ordered[n // 2])


def fit(tpm_matrix: Path = TPM_MATRIX, count_matrix: Path = COUNT_MATRIX) -> dict:
    import gzip

    import numpy as np

    # --- log-normal shape of expressed transcripts, library by library
    with gzip.open(tpm_matrix, "rt", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        n_samples = len(header) - 1
        log_means, log_sds, low_fraction, n_expressed = [], [], [], []
        n_genes = 0
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            values = np.array([float(v) for v in fields[1:]], dtype=float)
            n_genes += 1
            expressed = values[values >= EXPRESSED_TPM]
            low_fraction.append(1.0 - expressed.size / values.size)
            if expressed.size:
                logs = np.log(expressed)
                log_means.append(float(logs.mean()))
                log_sds.append(float(logs.std()))
                n_expressed.append(int(expressed.size))
    if n_samples < 10 or not log_means:
        raise SystemExit(f"{tpm_matrix.name}: not a transcript x sample TPM matrix")

    # --- negative-binomial dispersion of a single tissue cohort
    with gzip.open(count_matrix, "rt", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        n_libraries = len(header) - 1
        means, variances, log_gene_means = [], [], []
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            values = np.array([float(v) for v in fields[1:]], dtype=float)
            mu = float(values.mean())
            if mu >= MIN_MEAN_COUNT:
                means.append(mu)
                variances.append(float(values.var()))
            if mu >= 1.0:
                log_gene_means.append(math.log(mu))
    if n_libraries < 30 or not means:
        raise SystemExit(f"{count_matrix.name}: not a gene x library count matrix")
    means_a, var_a = np.array(means), np.array(variances)
    phi = (var_a - means_a) / (means_a ** 2)

    def quartiles(values: list[float]) -> dict:
        ordered = sorted(values)
        n = len(ordered)
        return {"p25": ordered[n // 4], "median": median(values), "p75": ordered[(3 * n) // 4]}

    return {
        "tpm_matrix": {"file": "data/pilot_260/" + tpm_matrix.name, "sha256": sha256(tpm_matrix),
                       "genes": n_genes, "samples": n_samples},
        "count_matrix": {"file": "data/pilot_260/" + count_matrix.name, "sha256": sha256(count_matrix),
                         "genes_with_mean_count_ge_20": len(means), "libraries": n_libraries},
        "rule": {
            "base_tpm_log_mean": f"median over libraries of mean ln(TPM) among transcripts with TPM >= {EXPRESSED_TPM}",
            "base_tpm_log_sd": "median over libraries of the SD of the same values",
            "nb_dispersion": f"median over genes with mean count >= {MIN_MEAN_COUNT:g} of (Var - mean) / mean^2 across libraries",
        },
        "base_tpm_log_mean": round(median(log_means), 6),
        "base_tpm_log_sd": round(median(log_sds), 6),
        "expressed_fraction_per_library": round(1.0 - median(low_fraction), 6),
        "tpm_median_across_libraries_quartiles": quartiles([math.exp(v) for v in log_means]),
        "nb_dispersion": round(float(np.median(phi)), 6),
        "nb_dispersion_quartiles": {k: round(float(v), 6) for k, v in
                                    {"p25": np.percentile(phi, 25), "median": np.median(phi),
                                     "p75": np.percentile(phi, 75)}.items()},
        "count_log_mean": round(sum(log_gene_means) / len(log_gene_means), 6),
        "count_log_sd": round(math.sqrt(sum(v * v for v in log_gene_means) / len(log_gene_means)
                                        - (sum(log_gene_means) / len(log_gene_means)) ** 2), 6),
        "n_genes_count_log_fit": len(log_gene_means),
        "note": ("nb_dispersion here is the between-library variation of a genetically diverse "
                 "BIL/IL cohort (it includes genotype effects) and is recorded for context only; "
                 "the simulator uses it neither as replicate nor as technical noise"),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tpm-matrix", type=Path, default=TPM_MATRIX)
    ap.add_argument("--count-matrix", type=Path, default=COUNT_MATRIX)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    result = fit(args.tpm_matrix, args.count_matrix)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps({k: result[k] for k in ("base_tpm_log_mean", "base_tpm_log_sd", "nb_dispersion")}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
