#!/usr/bin/env bash
# T11.2 -- real tomato coding-region RNA-SNP depth saturation ladder.
#
# Muller (2025) / NGSCheckMate (2017) claim 500k-1M reads saturate SNP calling.
# This tests it on real tomato CDS: dump FASTQ once, then re-run the full
# quant+genotype pipeline at 250k / 500k / 1M / 2M / 5M fragments and count the
# usable coding SNP sites at each depth.
#
# Usage: t11_depth_ladder.sh <SRR> <OUT_DIR> [REF_DIR]
#
# Env overrides: DEPTHS, WORK_ROOT, SRA_DIRS, THREADS, KEEP_FASTQ
#   KEEP_FASTQ=1 keeps the dumped FASTQ (tens of GB per sample); default 0
#   deletes it, because a leftover dump is what filled this host' disk once.
set -uo pipefail

SRR=${1:?usage: t11_depth_ladder.sh <SRR> <OUT_DIR> [REF_DIR]}
OUT=${2:?output dir}
REF=${3:-${REF_DIR:-}}
[ -n "$REF" ] || { echo "pass REF_DIR as the 3rd argument or set REF_DIR" >&2; exit 1; }
DEPTHS=${DEPTHS:-"250000 500000 1000000 2000000 5000000"}
WORK_ROOT=${WORK_ROOT:-"$OUT/work"}
SRA_DIRS=${SRA_DIRS:-}
[ -n "$SRA_DIRS" ] || { echo "set SRA_DIRS to one or more directories containing <SRR>.sra" >&2; exit 1; }
if [ -n "${EXTRA_PATH:-}" ]; then export PATH="$EXTRA_PATH:$PATH"; fi

mkdir -p "$OUT" "$WORK_ROOT"
FQ="$OUT/${SRR}_1.fastq"
if [ ! -s "$FQ" ]; then
  echo "[1] fasterq-dump $SRR"
  SRA=""
  for d in $SRA_DIRS; do [ -f "$d/${SRR}.sra" ] && SRA="$d/${SRR}.sra" && break; done
  [ -n "$SRA" ] || { echo "no .sra for $SRR in: $SRA_DIRS" >&2; exit 1; }
  fasterq-dump --split-3 --threads "${THREADS:-8}" --temp "$WORK_ROOT" \
    --outdir "$OUT" "$SRA" > /dev/null 2>&1
fi
F1="$OUT/${SRR}_1.fastq"; F2="$OUT/${SRR}_2.fastq"
if [ ! -s "$F1" ]; then F1=$(ls "$OUT/${SRR}"*.fastq 2>/dev/null | head -1); F2=""; fi
[ -s "$F1" ] || { echo "no fastq"; exit 1; }
PAIRED=0; [ -s "$F2" ] && PAIRED=1
echo "      layout: paired=$PAIRED  R1_reads=$(( $(wc -l < "$F1") / 4 ))"

for D in $DEPTHS; do
  W="$WORK_ROOT/d${D}"; rm -rf "$W"; mkdir -p "$W"
  echo "=== depth ${D} $(date +%H:%M:%S) ==="
  if [ "$PAIRED" = "1" ]; then
    seqtk sample -s42 "$F1" "$D" > "$W/sub_1.fastq"
    seqtk sample -s42 "$F2" "$D" > "$W/sub_2.fastq"
    fastp -i "$W/sub_1.fastq" -I "$W/sub_2.fastq" -o "$W/clean_1.fastq.gz" \
          -O "$W/clean_2.fastq.gz" -j "$OUT/fastp_${D}.json" -h /dev/null -w 8 > /dev/null 2>&1
    rm -f "$W/sub_1.fastq" "$W/sub_2.fastq"
    C1="$W/clean_1.fastq.gz"; C2="$W/clean_2.fastq.gz"
  else
    seqtk sample -s42 "$F1" "$D" > "$W/sub.fastq"
    fastp -i "$W/sub.fastq" -o "$W/clean.fastq.gz" -j "$OUT/fastp_${D}.json" \
          -h /dev/null -w 8 > /dev/null 2>&1
    rm -f "$W/sub.fastq"
    C1="$W/clean.fastq.gz"; C2=""
  fi
  salmon quant -i "$REF/salmon_index_tomato_nuclear" -l A -p 8 --validateMappings --seqBias \
    -o "$W/salmon" $( [ "$PAIRED" = "1" ] && echo "-1 $C1 -2 $C2" || echo "-r $C1" ) > /dev/null 2>&1
  minimap2 -ax sr -t 8 "$REF/ITAG4.0_cds.mmi" "$C1" $C2 2>/dev/null \
    | samtools sort -@ 4 -o "$W/cds.bam" -
  samtools index "$W/cds.bam"
  bcftools mpileup -Ou -q 20 -Q 20 -d 250 \
    -a FORMAT/AD,FORMAT/DP,FORMAT/SP -f "$REF/ITAG4.0_cds.fasta" "$W/cds.bam" 2>/dev/null \
    | bcftools call -mv -Oz -o "$OUT/${SRR}_d${D}.vcf.gz" 2>/dev/null
  N=$(bcftools view -H "$OUT/${SRR}_d${D}.vcf.gz" 2>/dev/null | wc -l)
  # sites that would survive the R2 panel filters: DP>=10, confident homozygote
  NS=$(bcftools query -f '[%AD]\t[%DP]\n' "$OUT/${SRR}_d${D}.vcf.gz" 2>/dev/null \
       | awk -F'\t' '{
           split($1,a,","); d=$2+0;
           if (d<10 || a[1]==".") next;
           vaf=a[2]/d;
           if (vaf<=0.05 || vaf>=0.95) ok++;
           else if (a[1]>=3 && a[2]>=3) ok++;
         } END{print ok+0}')
  echo "      called_sites=${N}  r2_usable_sites=${NS}"
  echo "${D},${N},${NS}" >> "$OUT/saturation_raw.csv"
  rm -rf "$W"
done
if [ "${KEEP_FASTQ:-0}" != "1" ]; then
  rm -f "$OUT/${SRR}_1.fastq" "$OUT/${SRR}_2.fastq" "$OUT/${SRR}.fastq"
  echo "[cleanup] removed dumped FASTQ (KEEP_FASTQ=0)"
fi
echo "=== ladder done $(date +%H:%M:%S) ==="
cat "$OUT/saturation_raw.csv"
