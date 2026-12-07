#!/usr/bin/env bash
# T05 Step 1: Single-Sample Cloud Worker (AWS us-east-1)
# Pipeline:
#   S3 ODP pull (free intra-region) -> fasterq-dump -> seqtk uniform 5M subsample
#   -> fastp QC fingerprint -> Salmon composite quant (ITAG4.0 + Chloroplast + rRNA)
#   -> minimap2 + bcftools lightweight coding RNA-SNP VCF -> cleanup raw scratch
#
# Optional: ABLATION_HEAD=1 also quantifies head-truncated 5M reads (Literature Gap #3).
#
# Usage:
#   bash scripts/cloud/01_run_sample_worker.sh <GSM> <COMMA_SEP_SRRS> <LAYOUT:PAIRED|SINGLE> <OUT_ROOT> <REF_DIR>

set -euo pipefail

GSM="$1"
SRR_LIST="$2"
LAYOUT="$3"
OUT_ROOT="${4:-/scratch/out}"
REF_DIR="${5:-/scratch/phytoanchor_ref}"
SUBSAMPLE_READS="${SUBSAMPLE_READS:-5000000}"
SEED="${SEED:-42}"
THREADS="${WORKER_THREADS:-4}"
ABLATION_HEAD="${ABLATION_HEAD:-0}"

SAMPLE_OUT="${OUT_ROOT}/${GSM}"
WORK_DIR="/scratch/work/${GSM}_$$"
DONE_FLAG="${SAMPLE_OUT}/.DONE"

if [ -f "$DONE_FLAG" ]; then
  echo "[SKIP] ${GSM} already completed."
  exit 0
fi

mkdir -p "$SAMPLE_OUT" "$WORK_DIR"

cleanup() {
  rm -rf "$WORK_DIR"
}
trap cleanup EXIT

echo "[START] ${GSM} | SRRs=${SRR_LIST} | Layout=${LAYOUT} | TargetReads=${SUBSAMPLE_READS}"
t0=$(date +%s)

# 1. Pull SRR(s) from free AWS us-east-1 Open Data Program S3 bucket & dump FASTQ
IFS=',' read -ra SRRS <<< "$SRR_LIST"
: > "${WORK_DIR}/all_1.fastq"
: > "${WORK_DIR}/all_2.fastq"
: > "${WORK_DIR}/all_se.fastq"

for SRR in "${SRRS[@]}"; do
  SRA_FILE="${WORK_DIR}/${SRR}.sra"
  echo "  [${GSM}] Pulling s3://sra-pub-run-odp/sra/${SRR}/${SRR} ..."
  if ! aws s3 cp --no-sign-request --only-show-errors "s3://sra-pub-run-odp/sra/${SRR}/${SRR}" "$SRA_FILE"; then
    echo "  [${GSM}] S3 direct copy failed for ${SRR}; falling back to prefetch..."
    prefetch --max-size 60G -O "$WORK_DIR" "$SRR"
    SRA_FILE="${WORK_DIR}/${SRR}/${SRR}.sra"
  fi

  fasterq-dump --split-3 --threads "$THREADS" --temp "$WORK_DIR" --outdir "$WORK_DIR" "$SRA_FILE"
  rm -f "$SRA_FILE"

  if [ -f "${WORK_DIR}/${SRR}_1.fastq" ] && [ -f "${WORK_DIR}/${SRR}_2.fastq" ]; then
    cat "${WORK_DIR}/${SRR}_1.fastq" >> "${WORK_DIR}/all_1.fastq"
    cat "${WORK_DIR}/${SRR}_2.fastq" >> "${WORK_DIR}/all_2.fastq"
    rm -f "${WORK_DIR}/${SRR}_1.fastq" "${WORK_DIR}/${SRR}_2.fastq" "${WORK_DIR}/${SRR}.fastq"
  elif [ -f "${WORK_DIR}/${SRR}.fastq" ]; then
    cat "${WORK_DIR}/${SRR}.fastq" >> "${WORK_DIR}/all_se.fastq"
    rm -f "${WORK_DIR}/${SRR}.fastq"
  fi
done

# Detect actual dumped layout
ACTUAL_LAYOUT="SINGLE"
if [ -s "${WORK_DIR}/all_1.fastq" ] && [ -s "${WORK_DIR}/all_2.fastq" ]; then
  ACTUAL_LAYOUT="PAIRED"
fi

# 2. Uniform random subsampling via seqtk (NO head truncation bias!)
if [ "$ACTUAL_LAYOUT" = "PAIRED" ]; then
  seqtk sample -s"${SEED}" "${WORK_DIR}/all_1.fastq" "$SUBSAMPLE_READS" > "${WORK_DIR}/sub_1.fastq"
  seqtk sample -s"${SEED}" "${WORK_DIR}/all_2.fastq" "$SUBSAMPLE_READS" > "${WORK_DIR}/sub_2.fastq"

  # Optional head-vs-seqtk ablation for Smoke Test (Literature Evidence Gap #3)
  if [ "$ABLATION_HEAD" = "1" ]; then
    HEAD_LINES=$((SUBSAMPLE_READS * 4))
    head -n "$HEAD_LINES" "${WORK_DIR}/all_1.fastq" > "${WORK_DIR}/head_1.fastq"
    head -n "$HEAD_LINES" "${WORK_DIR}/all_2.fastq" > "${WORK_DIR}/head_2.fastq"
    salmon quant -i "${REF_DIR}/salmon_index_tomato_composite" -l A \
      -1 "${WORK_DIR}/head_1.fastq" -2 "${WORK_DIR}/head_2.fastq" \
      -p "$THREADS" --validateMappings --gcBias --seqBias \
      -o "${SAMPLE_OUT}/salmon_head_ablation" >/dev/null 2>&1
    rm -f "${WORK_DIR}/head_1.fastq" "${WORK_DIR}/head_2.fastq"
  fi

  rm -f "${WORK_DIR}/all_1.fastq" "${WORK_DIR}/all_2.fastq"

  # 3. fastp QC + technical fingerprint
  fastp -i "${WORK_DIR}/sub_1.fastq" -I "${WORK_DIR}/sub_2.fastq" \
    -o "${WORK_DIR}/clean_1.fastq.gz" -O "${WORK_DIR}/clean_2.fastq.gz" \
    -j "${SAMPLE_OUT}/${GSM}_fastp.json" -h /dev/null -w "$THREADS" >/dev/null 2>&1
  rm -f "${WORK_DIR}/sub_1.fastq" "${WORK_DIR}/sub_2.fastq"

  # 4. Salmon composite quantification (nuclear ITAG4.0 + Chloroplast + rRNA)
  salmon quant -i "${REF_DIR}/salmon_index_tomato_composite" -l A \
    -1 "${WORK_DIR}/clean_1.fastq.gz" -2 "${WORK_DIR}/clean_2.fastq.gz" \
    -p "$THREADS" --validateMappings --gcBias --seqBias \
    -o "${SAMPLE_OUT}/salmon_quant" >/dev/null 2>&1

  # 5. Lightweight coding RNA-SNP extraction (minimap2 sr -> bcftools mpileup/call)
  minimap2 -ax sr -t "$THREADS" "${REF_DIR}/ITAG4.0_cds.mmi" \
    "${WORK_DIR}/clean_1.fastq.gz" "${WORK_DIR}/clean_2.fastq.gz" 2>/dev/null \
    | samtools sort -@ "$THREADS" -o "${WORK_DIR}/cds.bam" -
else
  seqtk sample -s"${SEED}" "${WORK_DIR}/all_se.fastq" "$SUBSAMPLE_READS" > "${WORK_DIR}/sub_se.fastq"

  if [ "$ABLATION_HEAD" = "1" ]; then
    HEAD_LINES=$((SUBSAMPLE_READS * 4))
    head -n "$HEAD_LINES" "${WORK_DIR}/all_se.fastq" > "${WORK_DIR}/head_se.fastq"
    salmon quant -i "${REF_DIR}/salmon_index_tomato_composite" -l A \
      -r "${WORK_DIR}/head_se.fastq" \
      -p "$THREADS" --validateMappings --seqBias \
      -o "${SAMPLE_OUT}/salmon_head_ablation" >/dev/null 2>&1
    rm -f "${WORK_DIR}/head_se.fastq"
  fi

  rm -f "${WORK_DIR}/all_se.fastq"

  fastp -i "${WORK_DIR}/sub_se.fastq" \
    -o "${WORK_DIR}/clean_se.fastq.gz" \
    -j "${SAMPLE_OUT}/${GSM}_fastp.json" -h /dev/null -w "$THREADS" >/dev/null 2>&1
  rm -f "${WORK_DIR}/sub_se.fastq"

  salmon quant -i "${REF_DIR}/salmon_index_tomato_composite" -l A \
    -r "${WORK_DIR}/clean_se.fastq.gz" \
    -p "$THREADS" --validateMappings --seqBias \
    -o "${SAMPLE_OUT}/salmon_quant" >/dev/null 2>&1

  minimap2 -ax sr -t "$THREADS" "${REF_DIR}/ITAG4.0_cds.mmi" \
    "${WORK_DIR}/clean_se.fastq.gz" 2>/dev/null \
    | samtools sort -@ "$THREADS" -o "${WORK_DIR}/cds.bam" -
fi

samtools index "${WORK_DIR}/cds.bam"
bcftools mpileup -Ou -q 20 -Q 20 -d 250 -a FORMAT/AD,FORMAT/DP -f "${REF_DIR}/ITAG4.0_cds.fasta" "${WORK_DIR}/cds.bam" 2>/dev/null \
  | bcftools call -mv -Oz -o "${SAMPLE_OUT}/${GSM}_coding_snps.vcf.gz" 2>/dev/null
bcftools index -t "${SAMPLE_OUT}/${GSM}_coding_snps.vcf.gz"

# 6. Extract compact per-sample QC + Task 1 Chloroplast/rRNA protocol signature JSON
python3 - <<PY
import json, pathlib

out_dir = pathlib.Path("${SAMPLE_OUT}")
fp = json.loads((out_dir / "${GSM}_fastp.json").read_text())
sm = json.loads((out_dir / "salmon_quant" / "aux_info" / "meta_info.json").read_text())

nuc_reads = chloro_reads = rrna_reads = 0.0
with open(out_dir / "salmon_quant" / "quant.sf") as f:
    next(f)
    for line in f:
        name, length, efflen, tpm, numreads = line.rstrip("\n").split("\t")
        nr = float(numreads)
        if name.startswith("CHLORO_"):
            chloro_reads += nr
        elif name.startswith("RRNA_"):
            rrna_reads += nr
        else:
            nuc_reads += nr

tot_mapped = nuc_reads + chloro_reads + rrna_reads + 1e-9
chloro_frac = chloro_reads / tot_mapped
rrna_frac = rrna_reads / tot_mapped

# Heuristic protocol call based on Choi et al. (2026) Solanaceae plastid separation
inferred_protocol = "rRNA_depleted_likely" if (chloro_frac >= 0.05 or rrna_frac >= 0.05) else "polyA_likely"

summary = {
    "gsm": "${GSM}",
    "srr_list": "${SRR_LIST}",
    "actual_layout": "${ACTUAL_LAYOUT}",
    "fastp_after_reads": fp["summary"]["after_filtering"]["total_reads"],
    "fastp_q30_rate": fp["summary"]["after_filtering"]["q30_rate"],
    "fastp_gc_content": fp["summary"]["after_filtering"]["gc_content"],
    "fastp_dup_rate": fp.get("duplication", {}).get("rate", None),
    "salmon_percent_mapped": sm.get("percent_mapped", None),
    "salmon_lib_type": sm.get("library_types", []),
    "nuclear_mapped_reads": round(nuc_reads, 1),
    "chloroplast_mapped_reads": round(chloro_reads, 1),
    "rrna_mapped_reads": round(rrna_reads, 1),
    "chloroplast_read_frac": round(chloro_frac, 6),
    "rrna_read_frac": round(rrna_frac, 6),
    "inferred_protocol_task1": inferred_protocol,
    "wall_seconds": int($(date +%s)) - int(${t0}),
}
(out_dir / "${GSM}_qc_summary.json").write_text(json.dumps(summary, indent=2))
PY

touch "$DONE_FLAG"
echo "[DONE] ${GSM} finished in $(($(date +%s) - t0))s"
