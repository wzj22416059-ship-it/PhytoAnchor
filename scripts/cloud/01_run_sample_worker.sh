#!/usr/bin/env bash
# T05 Step 1: Single-Sample Cloud Worker (AWS us-east-1)
# Pipeline:
#   S3 ODP pull (free intra-region) -> fasterq-dump -> seqtk uniform 5M subsample
#   -> fastp QC fingerprint -> Salmon quant (nuclear CDS, plus chloroplast + rRNA)
#   -> minimap2 + bcftools lightweight coding RNA-SNP VCF -> cleanup raw scratch
#
# Optional: ABLATION_HEAD=1 also quantifies head-truncated 5M reads (Literature Gap #3).
#
# QUANT_MODE=split (default, recommended): nuclear TPM comes from a nuclear-only Salmon run whose
#   bias models see nuclear reads only; chloroplast + rRNA reads are counted by a second, small run.
# QUANT_MODE=composite: one run on the composite index (previous behaviour).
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
QUANT_MODE="${QUANT_MODE:-split}"

case "$QUANT_MODE" in
  split) MAIN_INDEX="${REF_DIR}/salmon_index_tomato_nuclear"; ORGANELLE_INDEX="${REF_DIR}/salmon_index_tomato_organelle" ;;
  composite) MAIN_INDEX="${REF_DIR}/salmon_index_tomato_composite" ;;
  *) echo "QUANT_MODE must be 'split' or 'composite'" >&2; exit 2 ;;
esac

SAMPLE_OUT="${OUT_ROOT}/${GSM}"
WORK_DIR="/scratch/work/${GSM}_$$"
DONE_FLAG="${SAMPLE_OUT}/.DONE"
LOG_DIR="${SAMPLE_OUT}/logs"

if [ -f "$DONE_FLAG" ]; then
  echo "[SKIP] ${GSM} already completed."
  exit 0
fi

mkdir -p "$SAMPLE_OUT" "$WORK_DIR" "$LOG_DIR"

cleanup() {
  rm -rf "$WORK_DIR"
}
trap cleanup EXIT
# An EXIT trap alone is NOT run when the worker is signalled (Spot shutdown, kill): without this
# line tens of GB in /scratch/work/<GSM>_<pid> stay behind on the volume after an interruption.
trap 'cleanup; exit 143' TERM INT HUP

PREFER_ENA="${PREFER_ENA:-0}"
echo "[START] ${GSM} | SRRs=${SRR_LIST} | Layout=${LAYOUT} | TargetReads=${SUBSAMPLE_READS} | QUANT_MODE=${QUANT_MODE} | PREFER_ENA=${PREFER_ENA}"
t0=$(date +%s)

# Helper: pull FASTQ directly from ENA HTTPS mirror (free inbound to any AWS region)
fetch_ena_fastq() {
  local srr="$1"
  local ena_urls
  ena_urls=$(curl -fsSL --retry 3 --connect-timeout 30 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${srr}&result=read_run&fields=fastq_ftp&format=tsv" 2>>"${LOG_DIR}/fasterq_dump.log" | awk 'NR==2{print $2}')
  if [ -z "$ena_urls" ]; then
    return 1
  fi
  IFS=';' read -ra FQS <<< "$ena_urls"
  local fq1="" fq2="" fqse=""
  for u in "${FQS[@]}"; do
    case "$u" in
      *_1.fastq.gz) fq1="$u" ;;
      *_2.fastq.gz) fq2="$u" ;;
      *) [ -z "$fqse" ] && fqse="$u" ;;
    esac
  done
  if [ -n "$fq1" ] && [ -n "$fq2" ]; then
    curl -fL --retry 5 --retry-delay 5 --connect-timeout 30 "https://${fq1}" 2>>"${LOG_DIR}/fasterq_dump.log" | gzip -dc > "${WORK_DIR}/${srr}_1.fastq" || true
    curl -fL --retry 5 --retry-delay 5 --connect-timeout 30 "https://${fq2}" 2>>"${LOG_DIR}/fasterq_dump.log" | gzip -dc > "${WORK_DIR}/${srr}_2.fastq" || true
  elif [ -n "$fqse" ]; then
    curl -fL --retry 5 --retry-delay 5 --connect-timeout 30 "https://${fqse}" 2>>"${LOG_DIR}/fasterq_dump.log" | gzip -dc > "${WORK_DIR}/${srr}.fastq" || true
  elif [ "${#FQS[@]}" -ge 2 ]; then
    curl -fL --retry 5 --retry-delay 5 --connect-timeout 30 "https://${FQS[0]}" 2>>"${LOG_DIR}/fasterq_dump.log" | gzip -dc > "${WORK_DIR}/${srr}_1.fastq" || true
    curl -fL --retry 5 --retry-delay 5 --connect-timeout 30 "https://${FQS[1]}" 2>>"${LOG_DIR}/fasterq_dump.log" | gzip -dc > "${WORK_DIR}/${srr}_2.fastq" || true
  elif [ "${#FQS[@]}" -eq 1 ]; then
    curl -fL --retry 5 --retry-delay 5 --connect-timeout 30 "https://${FQS[0]}" 2>>"${LOG_DIR}/fasterq_dump.log" | gzip -dc > "${WORK_DIR}/${srr}.fastq" || true
  fi
}

has_valid_fastq() {
  local srr="$1" fq seq_len
  for fq in "${WORK_DIR}/${srr}_1.fastq" "${WORK_DIR}/${srr}.fastq"; do
    if [ -s "$fq" ]; then
      seq_len=$(awk 'NR==2{print length($0); exit}' "$fq")
      if [ "${seq_len:-0}" -ge 20 ]; then
        return 0
      fi
    fi
  done
  return 1
}

# 1. Pull SRR(s) from ENA/NCBI (PREFER_ENA=1, free inbound anywhere) or AWS us-east-1 ODP S3
IFS=',' read -ra SRRS <<< "$SRR_LIST"
: > "${WORK_DIR}/all_1.fastq"
: > "${WORK_DIR}/all_2.fastq"
: > "${WORK_DIR}/all_se.fastq"

for SRR in "${SRRS[@]}"; do
  SRA_FILE="${WORK_DIR}/${SRR}.sra"
  if [ "$PREFER_ENA" = "1" ]; then
    echo "  [${GSM}] PREFER_ENA=1: pulling ${SRR} directly via ENA HTTPS (zero S3 cross-region)..."
    fetch_ena_fastq "$SRR" || true
    if ! has_valid_fastq "$SRR"; then
      echo "  [${GSM}] ENA mirror missing/empty for ${SRR}; falling back to NCBI HTTPS prefetch (3h limit)..." >&2
      rm -f "${WORK_DIR}/${SRR}_1.fastq" "${WORK_DIR}/${SRR}_2.fastq" "${WORK_DIR}/${SRR}.fastq"
      timeout 3h prefetch --max-size 60G -O "$WORK_DIR" "$SRR" || true
      SRA_FILE="${WORK_DIR}/${SRR}/${SRR}.sra"
      if [ -s "$SRA_FILE" ]; then
        fasterq-dump --split-3 --threads "$THREADS" --temp "$WORK_DIR" --outdir "$WORK_DIR" "$SRA_FILE" 2>>"${LOG_DIR}/fasterq_dump.log" || true
        rm -rf "${WORK_DIR}/${SRR}"
      fi
    fi
  else
    echo "  [${GSM}] Pulling s3://sra-pub-run-odp/sra/${SRR}/${SRR} ..."
    if ! aws s3 cp --no-sign-request --only-show-errors "s3://sra-pub-run-odp/sra/${SRR}/${SRR}" "$SRA_FILE"; then
      echo "  [${GSM}] S3 direct copy failed for ${SRR}; falling back to prefetch (3h limit)..."
      timeout 3h prefetch --max-size 60G -O "$WORK_DIR" "$SRR" || true
      SRA_FILE="${WORK_DIR}/${SRR}/${SRR}.sra"
    fi

    if [ -s "$SRA_FILE" ]; then
      fasterq-dump --split-3 --threads "$THREADS" --temp "$WORK_DIR" --outdir "$WORK_DIR" "$SRA_FILE" 2>>"${LOG_DIR}/fasterq_dump.log" || true
    fi
    rm -f "$SRA_FILE"
    rm -rf "${WORK_DIR}/${SRR}"

    # Guard against NCBI alignment-only SRAs (e.g., GSE206365) that dump 0-byte or 0-length reads
    if ! has_valid_fastq "$SRR"; then
      echo "  [${GSM}] ${SRR} dumped empty/0-bp reads (likely NCBI alignment-only SRA); trying ENA FASTQ fallback..." >&2
      rm -f "${WORK_DIR}/${SRR}_1.fastq" "${WORK_DIR}/${SRR}_2.fastq" "${WORK_DIR}/${SRR}.fastq"
      fetch_ena_fastq "$SRR" || true
    fi
  fi

  if [ -s "${WORK_DIR}/${SRR}_1.fastq" ] && [ -s "${WORK_DIR}/${SRR}_2.fastq" ]; then
    # Disk-peak guard (fixes 56 GB scratch explosion observed in T09):
    # When ABLATION_HEAD=0, subsample each SRR right away before concatenating!
    if [ "$ABLATION_HEAD" = "0" ]; then
      if [ "${#SRRS[@]}" -eq 1 ]; then
        seqtk sample -s"${SEED}" "${WORK_DIR}/${SRR}_1.fastq" "$SUBSAMPLE_READS" > "${WORK_DIR}/all_1.fastq"
        seqtk sample -s"${SEED}" "${WORK_DIR}/${SRR}_2.fastq" "$SUBSAMPLE_READS" > "${WORK_DIR}/all_2.fastq"
      else
        seqtk sample -s"${SEED}" "${WORK_DIR}/${SRR}_1.fastq" "$SUBSAMPLE_READS" >> "${WORK_DIR}/all_1.fastq"
        seqtk sample -s"${SEED}" "${WORK_DIR}/${SRR}_2.fastq" "$SUBSAMPLE_READS" >> "${WORK_DIR}/all_2.fastq"
      fi
    else
      cat "${WORK_DIR}/${SRR}_1.fastq" >> "${WORK_DIR}/all_1.fastq"
      cat "${WORK_DIR}/${SRR}_2.fastq" >> "${WORK_DIR}/all_2.fastq"
    fi
    rm -f "${WORK_DIR}/${SRR}_1.fastq" "${WORK_DIR}/${SRR}_2.fastq" "${WORK_DIR}/${SRR}.fastq"
  elif [ -s "${WORK_DIR}/${SRR}.fastq" ]; then
    if [ "$ABLATION_HEAD" = "0" ]; then
      if [ "${#SRRS[@]}" -eq 1 ]; then
        seqtk sample -s"${SEED}" "${WORK_DIR}/${SRR}.fastq" "$SUBSAMPLE_READS" > "${WORK_DIR}/all_se.fastq"
      else
        seqtk sample -s"${SEED}" "${WORK_DIR}/${SRR}.fastq" "$SUBSAMPLE_READS" >> "${WORK_DIR}/all_se.fastq"
      fi
    else
      cat "${WORK_DIR}/${SRR}.fastq" >> "${WORK_DIR}/all_se.fastq"
    fi
    rm -f "${WORK_DIR}/${SRR}.fastq"
  fi
done

# Fail fast with explicit diagnostic if no valid reads were recovered from S3 or ENA
if [ ! -s "${WORK_DIR}/all_1.fastq" ] && [ ! -s "${WORK_DIR}/all_se.fastq" ]; then
  echo "{\"gsm\":\"${GSM}\",\"srr_list\":\"${SRR_LIST}\",\"status\":\"NO_RAW_READS_ALIGNMENT_ONLY\"}" > "${SAMPLE_OUT}/${GSM}_NO_READS.json"
  echo "[FAIL_NO_READS] ${GSM} (${SRR_LIST}) yielded 0 usable reads from both ODP S3 and ENA." >&2
  exit 2
fi

# Detect actual dumped layout
ACTUAL_LAYOUT="SINGLE"
if [ -s "${WORK_DIR}/all_1.fastq" ] && [ -s "${WORK_DIR}/all_2.fastq" ]; then
  ACTUAL_LAYOUT="PAIRED"
fi

# Run salmon on the fastp-cleaned reads; bias flags are appended by the caller.
salmon_run() {  # salmon_run <pe|se> <index> <outdir> <flags...>
  local mode="$1" index="$2" outdir="$3"; shift 3
  if [ "$mode" = "pe" ]; then
    salmon quant -i "$index" -l A -1 "${WORK_DIR}/clean_1.fastq.gz" -2 "${WORK_DIR}/clean_2.fastq.gz" \
      -p "$THREADS" "$@" -o "$outdir" >>"${LOG_DIR}/salmon.log" 2>&1
  else
    salmon quant -i "$index" -l A -r "${WORK_DIR}/clean_se.fastq.gz" \
      -p "$THREADS" "$@" -o "$outdir" >>"${LOG_DIR}/salmon.log" 2>&1
  fi
}

# 2. Uniform random subsampling via seqtk (NO head truncation bias!)
if [ "$ACTUAL_LAYOUT" = "PAIRED" ]; then
  if [ -s "${WORK_DIR}/all_se.fastq" ]; then
    echo "  [${GSM}] WARNING: unpaired reads found next to proper pairs; they are ignored" >&2
  fi
  # With the same seed, seqtk selects the same records in R1 and R2, so pairs stay together.
  # A file with fewer than SUBSAMPLE_READS fragments yields all of its reads, without any warning.
  seqtk sample -s"${SEED}" "${WORK_DIR}/all_1.fastq" "$SUBSAMPLE_READS" > "${WORK_DIR}/sub_1.fastq"
  seqtk sample -s"${SEED}" "${WORK_DIR}/all_2.fastq" "$SUBSAMPLE_READS" > "${WORK_DIR}/sub_2.fastq"

  # Optional head-vs-seqtk ablation for Smoke Test (Literature Evidence Gap #3)
  if [ "$ABLATION_HEAD" = "1" ]; then
    HEAD_LINES=$((SUBSAMPLE_READS * 4))
    head -n "$HEAD_LINES" "${WORK_DIR}/all_1.fastq" > "${WORK_DIR}/head_1.fastq"
    head -n "$HEAD_LINES" "${WORK_DIR}/all_2.fastq" > "${WORK_DIR}/head_2.fastq"
    fastp -i "${WORK_DIR}/head_1.fastq" -I "${WORK_DIR}/head_2.fastq" \
      -o "${WORK_DIR}/head_clean_1.fastq.gz" -O "${WORK_DIR}/head_clean_2.fastq.gz" \
      -j /dev/null -h /dev/null -w "$THREADS" >>"${LOG_DIR}/fastp_head.log" 2>&1
    salmon quant -i "$MAIN_INDEX" -l A \
      -1 "${WORK_DIR}/head_clean_1.fastq.gz" -2 "${WORK_DIR}/head_clean_2.fastq.gz" \
      -p "$THREADS" --validateMappings --gcBias --seqBias \
      -o "${SAMPLE_OUT}/salmon_head_ablation" >>"${LOG_DIR}/salmon_head.log" 2>&1
    rm -f "${WORK_DIR}/head_1.fastq" "${WORK_DIR}/head_2.fastq" "${WORK_DIR}/head_clean_1.fastq.gz" "${WORK_DIR}/head_clean_2.fastq.gz"
  fi

  rm -f "${WORK_DIR}/all_1.fastq" "${WORK_DIR}/all_2.fastq"

  # 3. fastp QC + technical fingerprint
  fastp -i "${WORK_DIR}/sub_1.fastq" -I "${WORK_DIR}/sub_2.fastq" \
    -o "${WORK_DIR}/clean_1.fastq.gz" -O "${WORK_DIR}/clean_2.fastq.gz" \
    -j "${SAMPLE_OUT}/${GSM}_fastp.json" -h /dev/null -w "$THREADS" >>"${LOG_DIR}/fastp.log" 2>&1
  rm -f "${WORK_DIR}/sub_1.fastq" "${WORK_DIR}/sub_2.fastq"

  # 4. Salmon quantification
  salmon_run pe "$MAIN_INDEX" "${SAMPLE_OUT}/salmon_quant" --validateMappings --gcBias --seqBias
  if [ "$QUANT_MODE" = "split" ]; then
    salmon_run pe "$ORGANELLE_INDEX" "${SAMPLE_OUT}/salmon_quant_organelle" --validateMappings
  fi

  # 5. Lightweight coding RNA-SNP extraction (minimap2 sr -> bcftools mpileup/call)
  minimap2 -ax sr -t "$THREADS" "${REF_DIR}/ITAG4.0_cds.mmi" \
    "${WORK_DIR}/clean_1.fastq.gz" "${WORK_DIR}/clean_2.fastq.gz" 2>>"${LOG_DIR}/minimap2.log" \
    | samtools sort -@ "$THREADS" -o "${WORK_DIR}/cds.bam" -
else
  seqtk sample -s"${SEED}" "${WORK_DIR}/all_se.fastq" "$SUBSAMPLE_READS" > "${WORK_DIR}/sub_se.fastq"

  if [ "$ABLATION_HEAD" = "1" ]; then
    HEAD_LINES=$((SUBSAMPLE_READS * 4))
    head -n "$HEAD_LINES" "${WORK_DIR}/all_se.fastq" > "${WORK_DIR}/head_se.fastq"
    fastp -i "${WORK_DIR}/head_se.fastq" \
      -o "${WORK_DIR}/head_clean_se.fastq.gz" \
      -j /dev/null -h /dev/null -w "$THREADS" >>"${LOG_DIR}/fastp_head.log" 2>&1
    salmon quant -i "$MAIN_INDEX" -l A \
      -r "${WORK_DIR}/head_clean_se.fastq.gz" \
      -p "$THREADS" --validateMappings --seqBias \
      -o "${SAMPLE_OUT}/salmon_head_ablation" >>"${LOG_DIR}/salmon_head.log" 2>&1
    rm -f "${WORK_DIR}/head_se.fastq" "${WORK_DIR}/head_clean_se.fastq.gz"
  fi

  rm -f "${WORK_DIR}/all_se.fastq"

  fastp -i "${WORK_DIR}/sub_se.fastq" \
    -o "${WORK_DIR}/clean_se.fastq.gz" \
    -j "${SAMPLE_OUT}/${GSM}_fastp.json" -h /dev/null -w "$THREADS" >>"${LOG_DIR}/fastp.log" 2>&1
  rm -f "${WORK_DIR}/sub_se.fastq"

  salmon_run se "$MAIN_INDEX" "${SAMPLE_OUT}/salmon_quant" --validateMappings --seqBias
  if [ "$QUANT_MODE" = "split" ]; then
    salmon_run se "$ORGANELLE_INDEX" "${SAMPLE_OUT}/salmon_quant_organelle" --validateMappings
  fi

  minimap2 -ax sr -t "$THREADS" "${REF_DIR}/ITAG4.0_cds.mmi" \
    "${WORK_DIR}/clean_se.fastq.gz" 2>>"${LOG_DIR}/minimap2.log" \
    | samtools sort -@ "$THREADS" -o "${WORK_DIR}/cds.bam" -
fi

samtools index "${WORK_DIR}/cds.bam"
# Note: bcftools >=1.20 rejects INFO/AD,INFO/DP in -a (INFO/DP is emitted by default); fixed per T07b real WSL2 run!
MPILEUP=(bcftools mpileup -Ou -q 20 -Q 20 -d 250
  -a FORMAT/AD,FORMAT/DP,FORMAT/SP,FORMAT/ADF,FORMAT/ADR
  -f "${REF_DIR}/ITAG4.0_cds.fasta" "${WORK_DIR}/cds.bam")
# FORMAT/SP, ADF and ADR give the downstream engine the strand-bias evidence it needs to drop
# ASE / mis-mapping artefacts; they cost nothing to record.
"${MPILEUP[@]}" 2>>"${LOG_DIR}/bcftools.log" \
  | bcftools call -mv -Oz -o "${SAMPLE_OUT}/${GSM}_coding_snps.vcf.gz" 2>>"${LOG_DIR}/bcftools.log"
# "call -mv" writes variant sites only. The fingerprint engine also needs the reference calls (0/0)
# at sites that are polymorphic in the cohort, so every sample gets a gVCF twin that keeps
# homozygous-reference blocks (found by the T06 verification audit; agree with the T07b fix which
# of the two outputs the engine consumes).
"${MPILEUP[@]}" 2>>"${LOG_DIR}/bcftools.log" \
  | bcftools call -m -g 10 -Oz -o "${SAMPLE_OUT}/${GSM}_coding_snps.g.vcf.gz" 2>>"${LOG_DIR}/bcftools.log"
bcftools index -f -t "${SAMPLE_OUT}/${GSM}_coding_snps.vcf.gz"
bcftools index -f -t "${SAMPLE_OUT}/${GSM}_coding_snps.g.vcf.gz"
rm -f "${WORK_DIR}/cds.bam"

# 6. Extract compact per-sample QC + Task 1 Chloroplast/rRNA protocol signature JSON.
# Values are passed as arguments and the heredoc delimiter is quoted, so the shell cannot rewrite the code.
python3 - "${SAMPLE_OUT}" "${GSM}" "${SRR_LIST}" "${ACTUAL_LAYOUT}" "${QUANT_MODE}" "${SUBSAMPLE_READS}" \
  "$(date +%s)" "${t0}" <<'PY'
import json, os, pathlib, sys

out_dir = pathlib.Path(sys.argv[1])
gsm, srr_list, layout, quant_mode = sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
target, t_end, t0 = int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8])
fp = json.loads((out_dir / f"{gsm}_fastp.json").read_text())


def read_quant(folder):
    """Rows of quant.sf plus percent mapped and library type of one salmon output directory."""
    rows = []
    with open(folder / "quant.sf") as f:
        next(f)
        for line in f:
            name, _length, _efflen, _tpm, numreads = line.rstrip("\n").split("\t")
            rows.append((name, float(numreads)))
    meta = json.loads((folder / "aux_info" / "meta_info.json").read_text())
    return rows, meta.get("percent_mapped", None), meta.get("library_types", [])


main_rows, percent_mapped, library_types = read_quant(out_dir / "salmon_quant")
if quant_mode == "split":
    organelle_rows, _, _ = read_quant(out_dir / "salmon_quant_organelle")
    nuclear_reads = sum(nr for _name, nr in main_rows)
else:
    organelle_rows = main_rows
    nuclear_reads = sum(nr for name, nr in main_rows if not name.startswith(("CHLORO_", "RRNA_")))

chloro_reads = sum(nr for name, nr in organelle_rows if name.startswith("CHLORO_"))
rrna_reads = sum(nr for name, nr in organelle_rows if name.startswith("RRNA_"))

tot_mapped = nuclear_reads + chloro_reads + rrna_reads + 1e-9
chloro_frac = chloro_reads / tot_mapped
rrna_frac = rrna_reads / tot_mapped

# Heuristic protocol call based on Choi et al. (2026) Solanaceae plastid separation.
# The 5% thresholds are unvalidated until the T07 smoke run provides labelled protocols.
inferred_protocol = "rRNA_depleted_likely" if (chloro_frac >= 0.05 or rrna_frac >= 0.05) else "polyA_likely"

reads_after = fp["summary"]["after_filtering"]["total_reads"]
min_map_pct = float(os.environ.get("MIN_SALMON_MAP_PCT", "10.0"))
qc_pass = (percent_mapped is not None) and (float(percent_mapped) >= min_map_pct)
summary = {
    "gsm": gsm,
    "srr_list": srr_list,
    "actual_layout": layout,
    "quant_mode": quant_mode,
    "fastp_after_reads": reads_after,
    "fastp_q30_rate": fp["summary"]["after_filtering"]["q30_rate"],
    "fastp_gc_content": fp["summary"]["after_filtering"]["gc_content"],
    "fastp_dup_rate": fp.get("duplication", {}).get("rate", None),
    "salmon_percent_mapped": percent_mapped,
    "min_salmon_map_pct_threshold": min_map_pct,
    "qc_status": "PASS" if qc_pass else "FAIL_LOW_MAPPING",
    "salmon_lib_type": library_types,
    "nuclear_mapped_reads": round(nuclear_reads, 1),
    "chloroplast_mapped_reads": round(chloro_reads, 1),
    "rrna_mapped_reads": round(rrna_reads, 1),
    "chloroplast_read_frac": round(chloro_frac, 6),
    "rrna_read_frac": round(rrna_frac, 6),
    "inferred_protocol_task1": inferred_protocol,
    # SUBSAMPLE_READS counts fragments (pairs for PAIRED data), not individual reads
    "subsampling_target_fragments": target,
    "subsampling_target_reached": reads_after >= 2 * target if layout == "PAIRED" else reads_after >= target,
    "wall_seconds": t_end - t0,
}
(out_dir / f"{gsm}_qc_summary.json").write_text(json.dumps(summary, indent=2))
if not qc_pass:
    sys.stderr.write(f"[QC_FAIL] {gsm}: salmon_percent_mapped={percent_mapped} < {min_map_pct}% (exit 3)\n")
    sys.exit(3)
PY

touch "$DONE_FLAG"
echo "[DONE] ${GSM} finished in $(($(date +%s) - t0))s"
