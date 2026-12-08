"""Isogenic-proxy guard: refuse to call a WT/mutant pair "same DNA" without proof.

The H2 hypothesis ("same DNA, different expression state") only works if the two
groups really share a genetic background. T12.1/T14.1 showed how easy it is to
get this wrong:

* ``GSE65242`` looked catastrophically non-isogenic (IBS 0.41) until we noticed
  the panel had been built from *those same six samples' variants*, i.e. a panel
  enriched in exactly the sites where they differ. On a neutral cohort panel the
  same pair is **0.0205 -- a 20x inflation**.
* So the guard must (a) take a panel built from a *broader* cohort, and
  (b) shout when it is handed a panel that looks self-derived.

Verdicts
--------
``PASS_ISOGENIC``      IBS <= 0.02   usable as an H2 proxy
``WARN_BORDERLINE``    0.02 < IBS <= 0.05   usable only with a caveat
``FAIL_NON_ISOGENIC``  IBS > 0.05    do not treat as isogenic

CLI
---
    python scripts/sandbox/h2_eval/isogenic_guard.py --panel-dir <dir> \
        --wt GSMa,GSMb,GSMc --mut GSMd,GSMe,GSMf
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

PASS_MAX = 0.02
WARN_MAX = 0.05
# If the cohort panel is this much smaller than the union of the test samples'
# own variants, it is probably derived from them and will inflate the distance.
SELF_DERIVED_RATIO = 0.5


def classify(ibs: float) -> str:
    """Map an IBS distance to the guard verdict."""
    if not np.isfinite(ibs):
        return "UNKNOWN"
    if ibs <= PASS_MAX:
        return "PASS_ISOGENIC"
    if ibs <= WARN_MAX:
        return "WARN_BORDERLINE"
    return "FAIL_NON_ISOGENIC"


def check_isogenic(
    wt_samples: list[str],
    mut_samples: list[str],
    panel_dir: Path | str,
    out_root: Path | str,
    min_sites: int = 200,
) -> dict:
    """Compute WT-vs-mutant coding IBS on a cohort panel and classify it.

    ``panel_dir`` must contain ``<gsm>_coding_snps.vcf.gz`` already subset to a
    panel built from a cohort *larger than* the samples under test. ``out_root``
    holds each sample's variant-only VCF, used to size the self-derived check.
    """
    from scripts.sandbox.rna_snp.vcf_fingerprint import (
        build_matrices,
        ibs_distance,
        load_site_panel,
    )

    panel_dir, out_root = Path(panel_dir), Path(out_root)
    samples = list(wt_samples) + list(mut_samples)
    files = [panel_dir / f"{g}_coding_snps.vcf.gz" for g in samples]
    files = [f for f in files if f.exists()]
    missing = [g for g in samples
               if not (panel_dir / f"{g}_coding_snps.vcf.gz").exists()]
    if len(files) < 4:
        return {"verdict": "UNKNOWN", "reason": f"only {len(files)} panel VCFs",
                "missing": missing}

    own_variants = [out_root / g / f"{g}_coding_snps.vcf.gz" for g in samples]
    own_variants = [v for v in own_variants if v.exists()]
    panel = load_site_panel(own_variants) if own_variants else None
    if panel is None:
        return {"verdict": "UNKNOWN", "reason": "no variant VCFs for the test samples"}

    fm = build_matrices(files, panel=panel, max_het_frac=0.20, homozygous_only=True)
    gt = fm.genotype
    n_sites = int(gt.shape[1])
    if n_sites < min_sites:
        return {"verdict": "UNKNOWN",
                "reason": f"only {n_sites} usable sites (< {min_sites})",
                "n_sites": n_sites}

    dist = ibs_distance(gt)
    wt = [g for g in wt_samples if g in dist.index]
    mut = [g for g in mut_samples if g in dist.index]
    cross = [dist.loc[a, b] for a in wt for b in mut if not np.isnan(dist.loc[a, b])]
    wt_in = [dist.loc[a, b] for i, a in enumerate(wt) for b in wt[i + 1:]]
    mut_in = [dist.loc[a, b] for i, a in enumerate(mut) for b in mut[i + 1:]]
    ibs = float(np.mean(cross)) if cross else float("nan")

    warnings: list[str] = []
    # a cohort panel must be much larger than what the test samples alone imply
    union_size = len(panel)
    if union_size and n_sites < SELF_DERIVED_RATIO * union_size:
        warnings.append(
            f"panel looks self-derived: only {n_sites} usable sites from a "
            f"{union_size}-site union of the test samples' own variants; this "
            "inflates WT-vs-mutant IBS (observed 20x in GSE65242)")

    return {
        "verdict": classify(ibs),
        "ibs_wt_vs_mut": round(ibs, 5) if np.isfinite(ibs) else None,
        "ibs_wt_within": round(float(np.mean(wt_in)), 5) if wt_in else None,
        "ibs_mut_within": round(float(np.mean(mut_in)), 5) if mut_in else None,
        "n_sites": n_sites,
        "n_wt": len(wt), "n_mut": len(mut),
        "thresholds": {"pass_max": PASS_MAX, "warn_max": WARN_MAX},
        "warnings": warnings,
        "missing_samples": missing,
        "note": ("Verdict is computed on the panel you supplied. Always pass a "
                 "panel built from a cohort larger than the pair under test."),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel-dir", required=True)
    ap.add_argument("--out-root", default=r"\\wsl.localhost\Ubuntu\scratch\out")
    ap.add_argument("--wt", required=True, help="comma-separated GSM list")
    ap.add_argument("--mut", required=True, help="comma-separated GSM list")
    args = ap.parse_args()

    res = check_isogenic(args.wt.split(","), args.mut.split(","),
                         Path(args.panel_dir), Path(args.out_root))
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0 if res["verdict"] != "FAIL_NON_ISOGENIC" else 2


if __name__ == "__main__":
    raise SystemExit(main())
