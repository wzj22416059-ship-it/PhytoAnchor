#!/usr/bin/env python
"""Tier 1 -- single-reference coding-region RNA-SNP fingerprinting.

Consumes the per-sample ``<GSM>_coding_snps.vcf.gz`` files produced by
``scripts/cloud/01_run_sample_worker.sh`` (bcftools call against ITAG4.0 CDS,
with ``FORMAT/AD`` and ``FORMAT/DP``) and answers three questions:

1. **Identity** -- do two samples from *different* studies look like the same
   cultivar? Two complementary similarities are computed on the sites that are
   covered in both samples:

   * **VAF Pearson** -- per-site variant allele fraction, the NGSCheckMate (2017)
     style representation, robust to allele-specific expression;
   * **coding IBS distance** -- genotype calls collapsed to 0/0, 0/1, 1/1 and
     compared allele-wise, following the Schmid (2025) coding-region IBS idea.

2. **Cross-study 1-NN accuracy** -- for every sample, hide it, take the nearest
   neighbour among samples from *other* studies, and check whether the annotated
   cultivar matches. This is the metric that actually matters: a within-study
   nearest neighbour is contaminated by study/batch effects.

3. **Mislabel / mixed-line warnings** -- a sample is flagged when it is annotated
   as cultivar X but (a) it is farther than the 95th percentile of X's own
   within-cultivar distances *and* (b) its nearest neighbour is from a different
   cultivar.

Only biallelic SNPs are kept. Depth, allele support and (when present) the
bcftools ``SP`` strand-bias phred score are filtered, because a single
high-depth false-positive site can dominate a correlation matrix.

CLI
---
    python scripts/sandbox/rna_snp/vcf_fingerprint.py \
        --vcfs 'vcf/*.vcf.gz' --meta manifests/task4_samples.csv --out tasks/inbox/...

The module is importable and used by ``tests/test_rna_snp.py``.
"""

from __future__ import annotations

import argparse
import bisect
import glob
import gzip
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

# ---------------------------------------------------------------------------
# VCF parsing
# ---------------------------------------------------------------------------
BASES = set("ACGT")

# VAF bounds for "confidently homozygous". Outside (HOM_REF_VAF, HOM_ALT_VAF) a
# call is treated as a pure homozygote and is never dropped for having 1-2
# sequencing-error reads in the minor allele (T09b bug 2).
HOM_REF_VAF = 0.05
HOM_ALT_VAF = 0.95


@dataclass
class SiteCall:
    """One sample's observation at one coding SNP."""

    ref: str
    alt: str
    ref_depth: int
    alt_depth: int
    dp: int
    strand_bias: float | None = None

    @property
    def vaf(self) -> float:
        tot = self.ref_depth + self.alt_depth
        return float(self.alt_depth) / tot if tot > 0 else np.nan

    @property
    def genotype(self) -> int | None:
        """Collapse VAF into 0/0=0, 0/1=1, 1/1=2 (or None when ambiguous)."""
        v = self.vaf
        if not np.isfinite(v):
            return None
        if v <= 0.10:
            return 0
        if v >= 0.90:
            return 2
        return 1


@dataclass
class VCFStats:
    total_records: int = 0
    kept: int = 0
    rejected_not_snp: int = 0
    rejected_multiallelic: int = 0
    rejected_filter: int = 0
    rejected_low_dp: int = 0
    rejected_low_alt: int = 0
    rejected_strand_bias: int = 0
    rejected_missing_ad: int = 0
    rejected_not_in_panel: int = 0

    def as_dict(self) -> dict:
        return {k: int(v) for k, v in self.__dict__.items()}


def _parse_info(info: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for part in info.split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k] = v
        elif part:
            out[part] = "True"
    return out


def _build_panel_index(
    panel: dict[tuple[str, int], tuple[str, str]],
) -> dict[str, list[int]]:
    """Sorted panel positions per chromosome, for bisect lookups in block expansion."""
    index: dict[str, list[int]] = {}
    for chrom, pos in panel:
        index.setdefault(chrom, []).append(pos)
    for positions in index.values():
        positions.sort()
    return index


def read_vcf(
    path: Path,
    min_dp: int = 10,
    min_alt_depth: int = 3,
    max_strand_bias: float = 60.0,
    require_pass: bool = True,
    panel: dict[tuple[str, int], tuple[str, str]] | None = None,
    max_block_len: int | None = None,
    panel_index: dict[str, list[int]] | None = None,
    legacy_alt_filter: bool = False,
) -> tuple[dict[str, SiteCall], VCFStats]:
    """Parse one single-sample VCF(.gz) into ``{"chrom:pos:ref>alt": SiteCall}``.

    ``panel`` is required to read gVCF files: a ``<NON_REF>`` block knows its REF
    but not the cohort's ALT, so it can only be converted into a comparable
    hom-ref call by looking the position up in the cohort site list.

    ``max_block_len`` is ``None`` by default -- gVCF blocks over conserved CDS
    routinely reach 500-3000 bp and capping them discards real hom-ref evidence.
    ``panel_index`` is the prebuilt ``_build_panel_index(panel)``; build it once
    per cohort rather than once per sample.
    """
    stats = VCFStats()
    calls: dict[str, SiteCall] = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    if panel is not None and panel_index is None:
        panel_index = _build_panel_index(panel)

    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")
                if len(header) < 10:
                    raise ValueError(f"{path}: not a single-sample VCF (no sample column)")
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            stats.total_records += 1
            chrom, pos, _id, ref, alt, _qual, filt, _info, fmt, sample = parts[:10]
            info = _parse_info(_info)
            ref, alt = ref.upper(), alt.upper()

            # ---------------------------------------------------------------
            # gVCF reciprocal record (ALT = <NON_REF>/<*>).
            #
            # These carry the homozygous-reference evidence that `-mv` throws
            # away, but a block only knows REF: it has no idea which ALT the
            # cohort uses at that position. So it can only be turned into a
            # comparable call when we have a *site panel* -- the cohort-wide
            # (chrom, pos, ref, alt) list built from everyone's variant VCFs.
            # ---------------------------------------------------------------
            if alt in ("<NON_REF>", "<*>", "."):
                if panel is None:
                    stats.rejected_not_snp += 1
                    continue
                try:
                    end = int(info.get("END", pos))
                except (TypeError, ValueError):
                    end = int(pos)
                if max_block_len is not None and end - int(pos) > max_block_len:
                    stats.rejected_not_snp += 1
                    continue
                rec = dict(zip(fmt.split(":"), sample.split(":"), strict=False))
                gt = rec.get("GT", "").replace("|", "/")
                if gt not in ("0/0", "./.", "."):
                    stats.rejected_not_snp += 1
                    continue
                # gVCF blocks expose MIN_DP for the whole block; fall back to DP.
                depth_raw = rec.get("MIN_DP")
                if depth_raw in (None, ".", ""):
                    depth_raw = rec.get("DP")
                try:
                    dp = int(depth_raw or 0)
                except (TypeError, ValueError):
                    dp = 0
                if dp < min_dp:
                    stats.rejected_low_dp += 1
                    continue
                n_here = 0
                # Bug fix (T09b): blocks on deep CDS run 500-3000 bp, so the old
                # 200 bp cap discarded them entirely and a linear scan of
                # [pos, end] would be too slow. Bisect the per-chromosome sorted
                # panel positions: O(log M) to the window, then visit only hits.
                positions = None if panel_index is None else panel_index.get(chrom)
                if positions:
                    lo = bisect.bisect_left(positions, int(pos))
                    hi = bisect.bisect_right(positions, end)
                    window = positions[lo:hi]
                else:
                    window = range(int(pos), end + 1)
                for p in window:
                    hit = panel.get((chrom, p))
                    if hit is None:
                        continue
                    pr, pa = hit
                    calls[f"{chrom}:{p}:{pr}>{pa}"] = SiteCall(
                        ref=pr, alt=pa, ref_depth=dp, alt_depth=0, dp=dp)
                    n_here += 1
                stats.kept += n_here
                if not n_here:
                    stats.rejected_not_in_panel = getattr(stats, "rejected_not_in_panel", 0) + 1
                continue

            if require_pass and filt not in ("PASS", "."):
                stats.rejected_filter += 1
                continue
            if "," in alt or "," in ref:
                stats.rejected_multiallelic += 1
                continue
            if len(ref) != 1 or len(alt) != 1 or ref not in BASES or alt not in BASES:
                stats.rejected_not_snp += 1
                continue

            keys = fmt.split(":")
            vals = sample.split(":")
            rec = dict(zip(keys, vals, strict=False))

            ad_raw = rec.get("AD")
            dp_raw = rec.get("DP")
            if ad_raw in (None, ".", ""):
                stats.rejected_missing_ad += 1
                continue
            try:
                ad = [int(x) for x in ad_raw.split(",")]
            except ValueError:
                stats.rejected_missing_ad += 1
                continue
            if len(ad) < 2:
                stats.rejected_missing_ad += 1
                continue
            ref_d, alt_d = ad[0], ad[1]
            try:
                dp = int(dp_raw) if dp_raw not in (None, ".", "") else ref_d + alt_d
            except ValueError:
                dp = ref_d + alt_d

            if dp < min_dp:
                stats.rejected_low_dp += 1
                continue
            # Bug fix (T09b): the previous test was
            #   if (0 < alt_d < min_alt_depth) or (0 < ref_d < min_alt_depth)
            # which requires BOTH allele supports >= 3. At depth ~100 a genuine
            # homozygote carries a couple of sequencing-error reads, so a real
            # 1/1 (AD=1,99) failed on ref_d=1 and a real 0/0 (AD=99,1) failed on
            # alt_d=1. Both were silently discarded, leaving only the 0/1
            # paralog/RNA-editing noise -- which is exactly the 54% heterozygosity
            # that made the T09 panel look like it was not measuring genotype.
            # Decide by VAF instead: a confident homozygote passes regardless of
            # how many error reads sit in the minor allele.
            vaf_here = (alt_d / dp) if dp else 0.0
            if legacy_alt_filter:
                # exact pre-T09b behaviour, kept only so the R0 baseline in
                # t09b_forensic_ablation.py can reproduce the published numbers
                if (0 < alt_d < min_alt_depth) or (0 < ref_d < min_alt_depth):
                    stats.rejected_low_alt += 1
                    continue
            elif HOM_REF_VAF < vaf_here < HOM_ALT_VAF:
                if alt_d < min_alt_depth or ref_d < min_alt_depth:
                    stats.rejected_low_alt += 1
                    continue

            sp = None
            if "SP" in rec and rec["SP"] not in (".", ""):
                try:
                    sp = float(rec["SP"])
                except ValueError:
                    sp = None
            if sp is not None and sp > max_strand_bias:
                stats.rejected_strand_bias += 1
                continue

            calls[f"{chrom}:{pos}:{ref}>{alt}"] = SiteCall(
                ref=ref, alt=alt, ref_depth=ref_d, alt_depth=alt_d, dp=dp, strand_bias=sp
            )
            stats.kept += 1

    if not calls:
        raise ValueError(f"{path}: no usable biallelic SNPs survived the filters")
    return calls, stats


def sample_id_from_path(path: Path) -> str:
    name = path.name
    for suf in (".vcf.gz", ".vcf"):
        if name.endswith(suf):
            name = name[: -len(suf)]
            break
    return name.split("_coding_snps")[0]


# ---------------------------------------------------------------------------
# Matrices
# ---------------------------------------------------------------------------
@dataclass
class FingerprintMatrix:
    vaf: pd.DataFrame            # samples x sites
    genotype: pd.DataFrame       # samples x sites, 0/1/2 or NaN
    depth: pd.DataFrame
    stats: dict[str, dict]
    excluded_sites: dict = field(default_factory=dict)


def load_site_panel(paths: list[Path]) -> dict[tuple[str, int], tuple[str, str]]:
    """Build the cohort-wide ``(chrom, pos) -> (ref, alt)`` panel.

    The panel is the union of every sample's *variant* VCF. It is what makes
    gVCF reference blocks usable: a ``<NON_REF>`` block tells us "this sample is
    0/0 here" but not "the cohort's ALT here is G", and only the panel knows
    that second half.
    """
    panel: dict[tuple[str, int], tuple[str, str]] = {}
    opener = gzip.open
    for p in paths:
        with opener(p, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 5:
                    continue
                chrom, pos, _id, ref, alt = parts[:5]
                ref, alt = ref.upper(), alt.upper()
                if "," in alt or len(ref) != 1 or len(alt) != 1:
                    continue
                if ref not in BASES or alt not in BASES:
                    continue
                try:
                    key = (chrom, int(pos))
                except ValueError:
                    continue
                panel.setdefault(key, (ref, alt))
    return panel


def build_matrices(
    paths: list[Path],
    min_dp: int = 10,
    min_alt_depth: int = 3,
    max_strand_bias: float = 60.0,
    require_pass: bool = True,
    min_site_coverage: float = 0.6,
    require_hom_ref: bool = True,
    panel: dict[tuple[str, int], tuple[str, str]] | None = None,
    max_block_len: int | None = None,
    max_het_frac: float = 1.0,
    min_minor_hom: int = 0,
    homozygous_only: bool = False,
    legacy_alt_filter: bool = False,
) -> FingerprintMatrix:
    """Load every VCF and align them on the common covered site set.

    Parameters added in T09b for inbred-crop panels:
      ``max_het_frac``   drop sites where more than this fraction of covered
                         samples is heterozygous -- in a highly inbred cultivar
                         such sites are paralogous multi-mapping or RNA editing,
                         not genotype.
      ``min_minor_hom``  require at least N samples that are 0/0 AND N that are
                         1/1, so single-study/single-platform artefacts cannot
                         masquerade as diagnostic sites.
      ``homozygous_only`` set heterozygous calls to missing instead of scoring
                         them as a genotype.
    """
    vaf_rows, gt_rows, dp_rows, stats = {}, {}, {}, {}
    skipped: list[dict] = []
    panel_index = _build_panel_index(panel) if panel is not None else None
    for p in paths:
        sid = sample_id_from_path(p)
        try:
            calls, st = read_vcf(p, min_dp=min_dp, min_alt_depth=min_alt_depth,
                                 max_strand_bias=max_strand_bias, require_pass=require_pass,
                                 panel=panel, max_block_len=max_block_len,
                                 panel_index=panel_index,
                                 legacy_alt_filter=legacy_alt_filter)
        except ValueError as exc:
            # A very low-depth sample can legitimately yield nothing; drop it
            # from the matrix instead of aborting the whole run, but say so.
            stats[sid] = {"dropped": True, "reason": str(exc)}
            skipped.append({"sample_id": sid, "reason": str(exc)})
            continue
        stats[sid] = st.as_dict()
        vaf_rows[sid] = {k: c.vaf for k, c in calls.items()}
        gt_rows[sid] = {k: c.genotype for k, c in calls.items()}
        dp_rows[sid] = {k: c.dp for k, c in calls.items()}

    if len(vaf_rows) < 2:
        raise ValueError(f"only {len(vaf_rows)} sample(s) yielded usable sites; need >= 2")

    vaf = pd.DataFrame(vaf_rows).T
    gt = pd.DataFrame(gt_rows).T
    depth = pd.DataFrame(dp_rows).T

    n_samples = vaf.shape[0]
    cover = vaf.notna().sum(axis=0) / n_samples
    keep = cover >= min_site_coverage

    # ------------------------------------------------------------------
    # Guard against `bcftools call -mv` output.
    #
    # `-mv` emits variant sites only, so a sample that is homozygous-reference
    # at a diagnostic position simply has no record there. The fingerprint then
    # treats those positions as missing and a coverage filter drops exactly the
    # sites that discriminate cultivars. The signature is unmistakable: almost
    # no 0/0 calls anywhere. Real cohort data is dominated by hom-ref.
    #
    # See tasks/verified/T06_norm_v2_and_snp_verified.md section 2 and
    # scripts/sandbox/rna_snp/two_pass_genotype.sh for the fix.
    # ------------------------------------------------------------------
    gt_all = gt.to_numpy(dtype=np.float64)
    n_called = int(np.isfinite(gt_all).sum())
    n_hom_ref = int((gt_all == 0).sum())
    hom_ref_frac = (n_hom_ref / n_called) if n_called else float("nan")
    excluded_extra = {
        "n_genotype_calls": n_called,
        "hom_ref_calls": n_hom_ref,
        "hom_ref_fraction": round(float(hom_ref_frac), 4) if n_called else None,
    }
    if require_hom_ref and n_called and hom_ref_frac < 0.05:
        raise ValueError(
            f"only {n_hom_ref}/{n_called} genotype calls are 0/0 "
            f"({hom_ref_frac:.1%}). This is the `bcftools call -mv` signature: "
            "-v drops homozygous-reference sites, so every cultivar-diagnostic "
            "position is missing. Re-genotype with the two-pass cohort scheme in "
            "scripts/sandbox/rna_snp/two_pass_genotype.sh (mpileup -R sites.tsv "
            "| bcftools call -m, no -v). Pass --allow-no-homref to override if "
            "you genuinely expect no hom-ref calls."
        )

    # ------------------------------------------------------------------
    # T09b: inbred-crop panel hygiene.
    #
    # M82 / Moneymaker / Ailsa Craig / Micro-Tom are highly inbred lines, so a
    # site that is heterozygous in many samples is almost certainly a paralogue
    # multi-mapping site or an RNA-editing site (A-to-I shows up het in RNA while
    # the DNA is homozygous), not a genotype difference between cultivars.
    # ------------------------------------------------------------------
    het_stats: dict = {}
    if max_het_frac < 1.0 or min_minor_hom > 0 or homozygous_only:
        gt_arr = gt.to_numpy(dtype=np.float64)
        het_fracs, n_ref, n_alt = {}, {}, {}
        for j, site in enumerate(gt.columns):
            col = gt_arr[:, j]
            called = col[np.isfinite(col)]
            if called.size == 0:
                continue
            het_fracs[site] = float((called == 1).sum()) / called.size
            n_ref[site] = int((called == 0).sum())
            n_alt[site] = int((called == 2).sum())

        dropped_het = [s for s, h in het_fracs.items() if h > max_het_frac]
        dropped_minor = [
            s for s in het_fracs
            if min_minor_hom and (n_ref.get(s, 0) < min_minor_hom
                                  or n_alt.get(s, 0) < min_minor_hom)
        ]
        keep.loc[dropped_het] = False
        keep.loc[dropped_minor] = False
        het_stats = {
            "max_het_frac": float(max_het_frac),
            "min_minor_hom": int(min_minor_hom),
            "homozygous_only": bool(homozygous_only),
            "sites_dropped_high_het": len(dropped_het),
            "sites_dropped_min_allele_hom": len(dropped_minor),
        }
        if homozygous_only:
            gt = gt.mask(gt == 1.0)

    excluded = {
        "sites_total": int(vaf.shape[1]),
        "sites_kept": int(keep.sum()),
        "min_site_coverage": float(min_site_coverage),
        "max_block_len": max_block_len,
        "samples_kept": int(n_samples),
        "samples_dropped": len(skipped),
        "dropped": skipped,
        **excluded_extra,
        **het_stats,
    }
    return FingerprintMatrix(vaf=vaf.loc[:, keep], genotype=gt.loc[:, keep],
                             depth=depth.loc[:, keep], stats=stats,
                             excluded_sites=excluded)


# ---------------------------------------------------------------------------
# Similarity / distance
# ---------------------------------------------------------------------------
def vaf_correlation(vaf: pd.DataFrame) -> pd.DataFrame:
    """Pairwise Pearson correlation of VAF vectors (NGSCheckMate-style)."""
    v = vaf.to_numpy(dtype=np.float64)
    n = v.shape[0]
    out = np.full((n, n), np.nan)
    for i in range(n):
        for j in range(i, n):
            m = np.isfinite(v[i]) & np.isfinite(v[j])
            if m.sum() < 3:
                r = np.nan
            else:
                a, b = v[i, m], v[j, m]
                if a.std() == 0 or b.std() == 0:
                    r = np.nan
                else:
                    r = float(np.corrcoef(a, b)[0, 1])
            out[i, j] = out[j, i] = r
    return pd.DataFrame(out, index=vaf.index, columns=vaf.index)


def ibs_distance(genotype: pd.DataFrame) -> pd.DataFrame:
    """IBS distance: ``1 - shared alleles / (2 * n_sites)`` (0 = identical)."""
    g = genotype.to_numpy(dtype=np.float64)
    n = g.shape[0]
    out = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            m = np.isfinite(g[i]) & np.isfinite(g[j])
            n_sites = int(m.sum())
            if n_sites == 0:
                out[i, j] = out[j, i] = np.nan
                continue
            shared = 2.0 - np.abs(g[i, m] - g[j, m])
            d = 1.0 - shared.sum() / (2.0 * n_sites)
            out[i, j] = out[j, i] = d
    return pd.DataFrame(out, index=genotype.index, columns=genotype.index)


# ---------------------------------------------------------------------------
# Cross-study identity and mislabel detection
# ---------------------------------------------------------------------------
def cross_study_1nn(distance: pd.DataFrame, meta: pd.DataFrame,
                    cultivar_col: str = "canonical_cultivar",
                    study_col: str = "study",
                    exclude: set[str] | None = None) -> dict:
    """Leave-one-out 1-NN restricted to neighbours from *other* studies."""
    exclude = exclude or set()
    samples = [s for s in distance.index if s not in exclude]
    meta = meta.set_index("sample_id")
    labels = meta.loc[samples, cultivar_col].astype(str).to_numpy()
    studies = meta.loc[samples, study_col].astype(str).to_numpy()
    d = distance.to_numpy(dtype=np.float64)
    idx_of = {s: i for i, s in enumerate(distance.index)}
    rows = [idx_of[s] for s in samples]

    hits, total, skipped = 0, 0, 0
    per_sample = []
    pos_of = {orig: p for p, orig in enumerate(rows)}
    for pos, sid in enumerate(samples):
        i = rows[pos]
        cand = [rows[q] for q in range(len(samples))
                if q != pos and studies[q] != studies[pos] and np.isfinite(d[i, rows[q]])]
        if not cand:
            skipped += 1
            continue
        j = min(cand, key=lambda x: d[i, x])
        q = pos_of[j]
        total += 1
        correct = labels[pos] == labels[q]
        hits += int(correct)
        per_sample.append({"sample_id": sid, "annotated": labels[pos],
                           "nearest": distance.index[j], "nearest_cultivar": labels[q],
                           "distance": round(float(d[i, j]), 5), "correct": bool(correct)})

    return {
        "n_evaluated": total,
        "n_skipped_no_cross_study_neighbour": skipped,
        "n_correct": hits,
        "accuracy": round(hits / total, 4) if total else None,
        "per_sample": per_sample,
    }


def detect_mislabels(distance: pd.DataFrame, meta: pd.DataFrame,
                     cultivar_col: str = "canonical_cultivar",
                     percentile: float = 95.0,
                     exclude: set[str] | None = None,
                     min_ratio: float = 3.0) -> list[dict]:
    """Flag samples whose same-cultivar peers are all farther than `percentile`.

    A sample is flagged only when **all four** hold, which keeps the test
    specific:

    1. its farthest same-cultivar peer is beyond that cultivar's p95 distance;
    2. a sample of a *different* cultivar is closer than that farthest peer;
    3. that other-cultivar neighbour is itself inside the same-cultivar band
       (``< p95``) -- i.e. it looks like a genuine same-lineage match;
    4. ``farthest_same / nearest_other >= min_ratio``.

    Condition 4 is what separates a real impostor from its collateral victims:
    a mislabelled sample sits *inside* another cultivar's cluster, so the ratio
    is large (~10x), whereas a genuine sample that merely has one stray
    cross-cultivar neighbour shows a small ratio (~2x).
    """
    exclude = exclude or set()
    samples = [s for s in distance.index if s not in exclude]
    meta = meta.set_index("sample_id")
    labels_all = meta[cultivar_col].astype(str)
    d_all = distance.to_numpy(dtype=np.float64)
    idx_of = {s: i for i, s in enumerate(distance.index)}

    thresholds: dict[str, float] = {}
    for c in sorted(set(labels_all.loc[samples])):
        idx = [idx_of[s] for s in samples if labels_all[s] == c]
        vals = [d_all[i, j] for i in idx for j in idx if i < j and np.isfinite(d_all[i, j])]
        thresholds[c] = float(np.percentile(vals, percentile)) if vals else np.nan

    flags = []
    for sid in samples:
        c = labels_all[sid]
        thr = thresholds.get(c, np.nan)
        if not np.isfinite(thr):
            continue
        i = idx_of[sid]
        same = [(j, d_all[i, j]) for j in range(d_all.shape[0])
                if distance.index[j] != sid and labels_all.iloc[j] == c
                and np.isfinite(d_all[i, j])]
        others = [(j, d_all[i, j]) for j in range(d_all.shape[0])
                  if labels_all.iloc[j] != c and np.isfinite(d_all[i, j])]
        if not same or not others:
            continue
        worst_same = max(v for _, v in same)
        jn, nearest_other = min(others, key=lambda t: t[1])
        ratio = worst_same / nearest_other if nearest_other > 0 else np.inf
        if (worst_same > thr and nearest_other < worst_same
                and nearest_other < thr and ratio >= min_ratio):
            flags.append({
                "sample_id": sid,
                "annotated_cultivar": c,
                "max_within_cultivar_distance": round(float(worst_same), 5),
                "cultivar_p95_threshold": round(float(thr), 5),
                "nearest_other_cultivar": labels_all.iloc[jn],
                "nearest_other_distance": round(float(nearest_other), 5),
                "nearest_other_sample": distance.index[jn],
                "ratio": round(float(ratio), 2),
            })
    return flags


def detect_mislabels_iterative(distance: pd.DataFrame, meta: pd.DataFrame,
                               cultivar_col: str = "canonical_cultivar",
                               percentile: float = 95.0,
                               max_rounds: int = 4,
                               min_ratio: float = 3.0) -> list[dict]:
    """Re-run detection while removing confirmed impostors.

    A mislabelled sample sits *inside* another cultivar's cluster, so it drags
    its true peers' nearest-neighbour distances up and can make them look
    suspicious too. Removing the impostor and re-testing separates the genuine
    mislabel from its collateral victims.
    """
    exclude: set[str] = set()
    flagged: list[dict] = []
    for _ in range(max_rounds):
        new = detect_mislabels(distance, meta, cultivar_col, percentile,
                               exclude, min_ratio)
        if not new:
            break
        flagged.extend(new)
        exclude.update(f["sample_id"] for f in new)
    return flagged


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcfs", required=True,
                    help="glob for per-sample VCFs, e.g. 'vcf/*.vcf.gz'")
    ap.add_argument("--meta", type=Path, required=True,
                    help="CSV with sample_id, study, canonical_cultivar")
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--min-dp", type=int, default=10)
    ap.add_argument("--min-alt-depth", type=int, default=3)
    ap.add_argument("--max-strand-bias", type=float, default=60.0)
    ap.add_argument("--allow-no-homref", action="store_true",
                    help="skip the guard that rejects `bcftools call -mv` output "
                         "(only if you truly expect no homozygous-reference calls)")
    ap.add_argument("--site-panel", default=None,
                    help="glob of variant-only VCFs whose union defines the cohort "
                         "site panel; REQUIRED when reading gVCF (ALT=<NON_REF>) "
                         "because a reference block carries no ALT")
    ap.add_argument("--cultivar-col", default="canonical_cultivar")
    ap.add_argument("--study-col", default="study")
    args = ap.parse_args()

    import glob as _glob

    paths = [Path(p) for p in sorted(_glob.glob(args.vcfs))]
    if not paths:
        ap.error(f"no VCF matched {args.vcfs}")

    panel = None
    if args.site_panel:
        panel_paths = [Path(p) for p in sorted(_glob.glob(args.site_panel))]
        if not panel_paths:
            ap.error(f"no panel VCF matched {args.site_panel}")
        panel = load_site_panel(panel_paths)
        print(f"site panel: {len(panel)} positions from {len(panel_paths)} VCF(s)")

    # If the inputs are gVCF but no panel was supplied we would silently fall
    # back to variant-only behaviour, i.e. exactly the -mv bug. Refuse instead.
    if panel is None:
        for p in paths[:3]:
            with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if not line.startswith("#"):
                        alt = line.split("\t")[4] if len(line.split("\t")) > 4 else ""
                        if "<NON_REF>" in alt or "<*>" in alt:
                            ap.error(
                                f"{p.name} is a gVCF (ALT=<NON_REF>) but no --site-panel "
                                "was given. A reference block does not carry the cohort "
                                "ALT, so its 0/0 calls cannot be aligned without a panel."
                            )
                        break

    print(f"loading {len(paths)} VCF(s), min_dp={args.min_dp}")

    fm = build_matrices(paths, min_dp=args.min_dp, min_alt_depth=args.min_alt_depth,
                        max_strand_bias=args.max_strand_bias,
                        require_hom_ref=not args.allow_no_homref,
                        panel=panel)
    print(f"sites: {fm.excluded_sites['sites_total']} -> "
          f"{fm.excluded_sites['sites_kept']} after coverage filter")

    meta = pd.read_csv(args.meta)
    if "sample_id" not in meta.columns:
        if "gsm" not in meta.columns:
            raise SystemExit("manifest needs a 'sample_id' or 'gsm' column")
        meta = meta.rename(columns={"gsm": "sample_id"})
    missing = set(fm.vaf.index) - set(meta["sample_id"].astype(str))
    if missing:
        raise SystemExit(f"samples missing from manifest: {sorted(missing)[:5]}")
    if args.study_col != "study":
        meta = meta.rename(columns={args.study_col: "study"})
    if args.cultivar_col != "canonical_cultivar":
        meta = meta.rename(columns={args.cultivar_col: "canonical_cultivar"})

    corr = vaf_correlation(fm.vaf)
    dist = ibs_distance(fm.genotype)
    one_nn = cross_study_1nn(dist, meta, study_col="study")
    flags = detect_mislabels_iterative(dist, meta)
    flagged_ids = {f["sample_id"] for f in flags}
    clean = cross_study_1nn(dist, meta, study_col="study", exclude=flagged_ids)

    out = args.out or (REPO_ROOT / "tasks" / "inbox" / "T06_norm_v2_and_snp" / "snp_tier1")
    out.mkdir(parents=True, exist_ok=True)
    corr.to_csv(out / "vaf_correlation.csv")
    dist.to_csv(out / "ibs_distance.csv")
    pd.DataFrame(one_nn["per_sample"]).to_csv(out / "cross_study_1nn.csv", index=False)

    summary = {
        "sites": fm.excluded_sites,
        "n_samples": int(fm.vaf.shape[0]),
        "per_sample_vcf_stats": fm.stats,
        "cross_study_1nn": {k: v for k, v in one_nn.items() if k != "per_sample"},
        "cross_study_1nn_after_excluding_flagged": {
            k: v for k, v in clean.items() if k != "per_sample"},
        "mislabels_flagged": len(flags),
        "mislabel_details": flags,
        "parameters": {"min_dp": args.min_dp, "min_alt_depth": args.min_alt_depth,
                       "max_strand_bias": args.max_strand_bias},
    }
    (out / "snp_tier1_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"cross-study 1-NN accuracy: {one_nn['accuracy']} "
          f"({one_nn['n_correct']}/{one_nn['n_evaluated']})")
    print(f"  after excluding flagged: {clean['accuracy']} "
          f"({clean['n_correct']}/{clean['n_evaluated']})")
    print(f"mislabels flagged: {len(flags)}")
    for f in flags:
        print(f"  ! {f['sample_id']} annotated {f['annotated_cultivar']} "
              f"but nearest is {f['nearest_other_cultivar']} ({f['nearest_other_distance']})")
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
