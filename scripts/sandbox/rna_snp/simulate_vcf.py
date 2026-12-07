#!/usr/bin/env python
"""Synthetic per-sample coding-SNP VCFs for testing the Tier-1 fingerprint engine.

Produces the same shape of file the AWS worker emits (``bcftools call`` against
ITAG4.0 CDS with ``FORMAT/AD``, ``FORMAT/DP``, ``FORMAT/SP``), so the parser,
the filters, the IBS distance, the cross-study 1-NN and the mislabel detector can
all be exercised without any real sequencing data.

The generator is deliberately *not* trivially separable:

* each cultivar has its own genotype vector, shared by all its samples;
* reads are drawn binomially around the true VAF, so two samples of the same
  cultivar do **not** have identical VAFs;
* sequencing depth varies by study, and a configurable fraction of samples gets
  low depth so the ``--min-dp`` filter has something to do;
* one sample can be deliberately mislabelled (genotype of cultivar B, annotated
  as cultivar A) to test the warning engine.
"""

from __future__ import annotations

import argparse
import gzip
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

BASES = "ACGT"
CHROMS = [f"SL4.0ch{c:02d}" for c in range(1, 6)]


@dataclass
class SimConfig:
    n_sites: int = 500
    n_studies: int = 4
    n_samples_per_study: int = 6
    cultivars: tuple[str, ...] = ("M82", "Moneymaker", "Micro-Tom", "Ailsa Craig")
    mean_dp_by_study: tuple[int, ...] = (70, 50, 40, 30)
    low_depth_frac: float = 0.05
    allele_freq_sd: float = 0.12
    mislabel_index: int | None = 0        # which sample gets relabelled
    mislabel_from: str | None = None      # genotype of this cultivar...
    mislabel_to: str | None = None        # ...but annotated as this one
    seed: int = 7


def _make_sites(rng: np.random.Generator, n: int) -> list[dict]:
    sites, seen = [], set()
    while len(sites) < n:
        chrom = CHROMS[rng.integers(0, len(CHROMS))]
        pos = int(rng.integers(1, 90_000_000))
        if (chrom, pos) in seen:
            continue
        seen.add((chrom, pos))
        ref = BASES[rng.integers(0, 4)]
        alt = BASES[(BASES.index(ref) + 1 + int(rng.integers(0, 3))) % 4]
        sites.append({"chrom": chrom, "pos": pos, "ref": ref, "alt": alt})
    return sites


def _genotype_matrix(rng: np.random.Generator, n_cultivars: int, n_sites: int) -> np.ndarray:
    """Cultivar x site genotypes in {0,1,2}, dominated by shared (0/0) sites."""
    g = rng.choice([0, 1, 2], size=(n_cultivars, n_sites), p=[0.70, 0.22, 0.08])
    return g.astype(int)


def simulate(config: SimConfig | None = None, out_dir: Path | str = ".") -> dict:
    """Write one VCF per sample plus a manifest; return the ground truth."""
    cfg = config or SimConfig()
    rng = np.random.default_rng(cfg.seed)
    out_dir = Path(out_dir)
    vcf_dir = out_dir
    vcf_dir.mkdir(parents=True, exist_ok=True)

    sites = _make_sites(rng, cfg.n_sites)
    geno = _genotype_matrix(rng, len(cfg.cultivars), cfg.n_sites)

    manifest_rows = []
    truth_rows = []
    sample_i = 0

    for si in range(cfg.n_studies):
        study = f"GSE{91000 + si}"
        base_dp = cfg.mean_dp_by_study[si % len(cfg.mean_dp_by_study)]
        for j in range(cfg.n_samples_per_study):
            cultivar = cfg.cultivars[(si + j) % len(cfg.cultivars)]
            annotated = cultivar
            gi = cfg.cultivars.index(cultivar)

            is_mislabel = (cfg.mislabel_index is not None
                           and sample_i == cfg.mislabel_index
                           and bool(cfg.mislabel_from) and bool(cfg.mislabel_to))
            if is_mislabel:
                gi = cfg.cultivars.index(cfg.mislabel_from)
                annotated = cfg.mislabel_to

            sid = f"{study}_{j:03d}"
            sample_i += 1

            dp_mean = base_dp
            if rng.random() < cfg.low_depth_frac:
                dp_mean = max(3, int(base_dp * 0.15))

            lines = _vcf_lines(rng, sites, geno[gi], dp_mean, cfg.allele_freq_sd, sid)
            with gzip.open(vcf_dir / f"{sid}_coding_snps.vcf.gz", "wt", encoding="utf-8") as fh:
                fh.write("\n".join(lines) + "\n")

            manifest_rows.append({
                "sample_id": sid, "gsm": sid, "study": study,
                "canonical_cultivar": annotated,
                "true_cultivar": cultivar,
                "is_mislabel": bool(is_mislabel),
            })
            truth_rows.append({"sample_id": sid, "study": study,
                               "annotated": annotated, "truth": cultivar,
                               "is_mislabel": bool(is_mislabel)})

    import pandas as pd

    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(out_dir / "manifest.csv", index=False)
    truth = {
        "config": {k: (list(v) if isinstance(v, tuple) else v)
                   for k, v in cfg.__dict__.items()},
        "n_samples": len(manifest_rows),
        "n_sites": cfg.n_sites,
        "mislabeled_samples": [r["sample_id"] for r in truth_rows if r["is_mislabel"]],
        "samples": truth_rows,
    }
    (out_dir / "ground_truth.json").write_text(
        json.dumps(truth, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return truth


def _vcf_lines(rng, sites, genotypes, dp_mean: int, af_sd: float, sid: str) -> list[str]:
    header = [
        "##fileformat=VCFv4.2",
        "##source=phytoanchor_simulate_vcf",
        f"##SAMPLE={sid}",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        '##FORMAT=<ID=SP,Number=1,Type=Integer,Description="Strand bias PHRED">',
        "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                   "FORMAT", sid]),
    ]
    out = list(header)
    for site, gt in zip(sites, genotypes, strict=True):
        dp = max(2, int(rng.poisson(dp_mean)))
        true_af = {0: 0.01, 1: 0.5, 2: 0.99}[int(gt)]
        af = float(np.clip(rng.normal(true_af, af_sd if gt == 1 else af_sd * 0.35), 0.0, 1.0))
        alt = int(rng.binomial(dp, af))
        ref = dp - alt
        sp = int(abs(rng.normal(0, 8)))
        out.append("\t".join([
            site["chrom"], str(site["pos"]), ".", site["ref"], site["alt"],
            "120", "PASS", ".", "GT:AD:DP:SP",
            f"{_gt_str(int(gt))}:{ref},{alt}:{ref + alt}:{sp}",
        ]))
    return out


def _gt_str(g: int) -> str:
    return {0: "0/0", 1: "0/1", 2: "1/1"}[g]


def main() -> int:
    ap = argparse.ArgumentParser(description="generate synthetic coding-SNP VCFs")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--sites", type=int, default=300)
    ap.add_argument("--studies", type=int, default=4)
    ap.add_argument("--per-study", type=int, default=6)
    ap.add_argument("--mislabel", action="store_true",
                    help="relabel one sample between two cultivars")
    args = ap.parse_args()
    cfg = SimConfig(n_sites=args.sites, n_studies=args.studies,
                    n_samples_per_study=args.per_study)
    if args.mislabel:
        cfg.mislabel_from = "Moneymaker"
        cfg.mislabel_to = "M82"
    truth = simulate(cfg, args.out)
    print(f"wrote {truth['n_samples']} VCFs to {args.out}")
    print(f"mislabeled: {truth['mislabeled_samples']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
