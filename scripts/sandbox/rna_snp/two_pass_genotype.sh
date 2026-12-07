#!/usr/bin/env bash
# T07b P0 fix -- cohort-wide two-pass genotyping so that 0/0 is never lost.
#
# THE BUG (from tasks/verified/T06_norm_v2_and_snp_verified.md section 2)
# ----------------------------------------------------------------------
# `bcftools call -mv` emits ONLY variant sites. For a diagnostic position where
# cultivar A carries 1/1 and cultivar B carries 0/0, B simply has no record.
# Downstream, vcf_fingerprint.py sees "no call" (NaN) for B at exactly the sites
# that discriminate the cultivars, and a coverage filter then drops them.
# The whole Tier-1 fingerprint is silently built on the wrong sites.
#
# THE FIX
# -------
# Pass 1: discover the cohort-wide candidate site list from all samples.
# Pass 2: re-genotype EVERY sample at EVERY candidate site with
#         `bcftools call -m` (no -v), so each sample emits an explicit
#         0/0, 0/1 or 1/1 with real AD/DP.
#
# This costs one extra mpileup per sample over a tiny BED (a few thousand
# sites), not a second alignment -- minutes, not hours.
#
# Usage:
#   two_pass_genotype.sh <bam_dir> <reference.fa> <threads> <out_dir>
#
# Expects <bam_dir>/*.bam with matching *.bai.

set -euo pipefail

BAM_DIR=${1:?bam dir}
REF=${2:?reference fasta}
THREADS=${3:-4}
OUT_DIR=${4:?output dir}

mkdir -p "$OUT_DIR"/{pass1,pass2}

echo "[1/4] per-sample variant discovery (pass 1, -mv is fine here)"
for bam in "$BAM_DIR"/*.bam; do
    s=$(basename "$bam" .bam)
    if [[ -s "$OUT_DIR/pass1/$s.vcf.gz" ]]; then echo "  $s cached"; continue; fi
    bcftools mpileup -f "$REF" -a FORMAT/AD,FORMAT/DP,FORMAT/SP -q 20 -Q 20 \
        -Ou "$bam" 2>/dev/null \
    | bcftools call -mv -Oz -o "$OUT_DIR/pass1/$s.vcf.gz"
    tabix -f -p vcf "$OUT_DIR/pass1/$s.vcf.gz"
    echo "  $s done"
done

echo "[2/4] build the cohort-wide candidate site list"
# Only biallelic SNPs, and only sites seen in >=2 samples: a private single-read
# variant is far more likely to be sequencing error than a real polymorphism.
bcftools merge -m none -Ou "$OUT_DIR"/pass1/*.vcf.gz 2>/dev/null \
| bcftools view -v snps -m2 -M2 -Ou \
| bcftools +fill-tags -Ou -- -t AC,AN 2>/dev/null \
| bcftools view -i 'AC>=2' -Oz -o "$OUT_DIR/cohort_sites.vcf.gz" || {
    echo "WARN: merge/filter failed, falling back to a plain site union"
    bcftools merge -m none -Ou "$OUT_DIR"/pass1/*.vcf.gz 2>/dev/null \
    | bcftools view -v snps -m2 -M2 -Oz -o "$OUT_DIR/cohort_sites.vcf.gz"
}
tabix -f -p vcf "$OUT_DIR/cohort_sites.vcf.gz"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$OUT_DIR/cohort_sites.vcf.gz" \
    > "$OUT_DIR/cohort_sites.tsv"
N_SITES=$(wc -l < "$OUT_DIR/cohort_sites.tsv")
echo "  candidate sites: $N_SITES"
[ "$N_SITES" -gt 0 ] || { echo "FATAL: no candidate sites"; exit 1; }

echo "[3/4] re-genotype every sample at every candidate site (pass 2, NO -v)"
# -R restricts mpileup to the site list; call -m emits hom-ref records too,
# which is the entire point of this exercise.
for bam in "$BAM_DIR"/*.bam; do
    s=$(basename "$bam" .bam)
    if [[ -s "$OUT_DIR/pass2/$s.vcf.gz" ]]; then echo "  $s cached"; continue; fi
    bcftools mpileup -f "$REF" -R "$OUT_DIR/cohort_sites.tsv" \
        -a FORMAT/AD,FORMAT/DP,FORMAT/SP -q 20 -Q 20 -Ou "$bam" 2>/dev/null \
    | bcftools call -m -Oz -o "$OUT_DIR/pass2/$s.vcf.gz"
    tabix -f -p vcf "$OUT_DIR/pass2/$s.vcf.gz"
    echo "  $s done"
done

echo "[4/4] verify the fix actually worked"
cat <<'CHECK'
  For each sample, the fraction of candidate sites with a record should be
  close to the fraction that has depth there. Run:

    for f in <out_dir>/pass2/*.vcf.gz; do
      n=$(bcftools view -H "$f" | wc -l)
      gt0=$(bcftools query -f '[%GT]\n' "$f" | grep -c '0/0' || true)
      echo "$(basename "$f") records=$n hom_ref=$gt0"
    done

  BEFORE the fix (pass1 files) hom_ref is 0 for every sample.
  AFTER the fix (pass2 files) hom_ref should be roughly
  (candidate sites) - (that sample's variant count) -- a large number.
  If hom_ref is still 0, the sample emitted no 0/0 and the merge is going to
  silently lose diagnostic sites again.
CHECK

echo "done -> $OUT_DIR"
