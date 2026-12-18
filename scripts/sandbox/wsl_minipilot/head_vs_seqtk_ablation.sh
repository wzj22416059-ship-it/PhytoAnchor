#!/usr/bin/env bash
# T07b -- head-5M vs seqtk-5M subsampling ablation, done correctly.
#
# WHY THIS EXISTS: the upstream `01_run_sample_worker.sh` has an ABLATION_HEAD
# branch, but it is broken in two ways:
#   1. it calls salmon on clean_se.fastq.gz / clean_1.fastq.gz *before* fastp has
#      created them, so it aborts with "No such file or directory";
#   2. it writes the truncated reads to head_se.fastq but never passes that file
#      to salmon -- the ablation reads are simply unused.
# Rather than patch a laptop-owned script in place, the ablation lives here.
#
# It answers Literature Evidence Gap #3: does `head -n` truncation (a real
# bias -- Illumina lane/tile ordering is not random) change the quantified
# expression relative to true uniform random subsampling (`seqtk sample`)?
#
# Usage:
#   head_vs_seqtk_ablation.sh <SRR> <REF_DIR> <OUT_DIR> [N_READS] [SRA_FILE]
#
# The input SRA is the 5th positional argument, or ${SRA_DIR}/${SRR}.sra
# when SRA_DIR is set.  There is no machine-specific default path.
#
# Writes:
#   <OUT_DIR>/seqtk/salmon/quant.sf
#   <OUT_DIR>/head/salmon/quant.sf
#   <OUT_DIR>/ablation_meta.json

set -euo pipefail

SRR=${1:?SRR accession}
REF_DIR=${2:?reference dir}
OUT_DIR=${3:?output dir}
N=${4:-5000000}
SEED=42
THREADS=${WORKER_THREADS:-8}

if [ -n "${5:-}" ]; then
  SRA="$5"
elif [ -n "${SRA_DIR:-}" ]; then
  SRA="${SRA_DIR}/${SRR}.sra"
else
  echo "missing SRA path: pass it as the 5th argument or set SRA_DIR" >&2
  exit 1
fi
[ -f "$SRA" ] || { echo "missing $SRA" >&2; exit 1; }

mkdir -p "$OUT_DIR"/{raw,seqtk,head}
WORK="$OUT_DIR/work"
rm -rf "$WORK"; mkdir -p "$WORK"

echo "[1/5] fasterq-dump $SRR"
if [ ! -s "$OUT_DIR/raw/${SRR}.fastq" ]; then
  fasterq-dump --split-3 --threads "$THREADS" --temp "$WORK" \
    --outdir "$OUT_DIR/raw" "$SRA" > /dev/null 2>&1
fi
FQ=$(ls "$OUT_DIR"/raw/*.fastq 2>/dev/null | head -1)
[ -s "$FQ" ] || { echo "no fastq produced" >&2; exit 1; }
echo "      reads: $(( $(wc -l < "$FQ") / 4 ))"

echo "[2/5] two subsampling strategies"
# true uniform random subsampling
seqtk sample -s"$SEED" "$FQ" "$N" > "$WORK/sub_seqtk.fastq"
# naive head truncation -- the biased baseline
head -n $((N * 4)) "$FQ" > "$WORK/sub_head.fastq"
echo "      seqtk: $(( $(wc -l < "$WORK/sub_seqtk.fastq") / 4 )) reads"
echo "      head : $(( $(wc -l < "$WORK/sub_head.fastq") / 4 )) reads"

echo "[3/5] fastp on both arms"
for arm in seqtk head; do
  fastp -i "$WORK/sub_${arm}.fastq" -o "$WORK/clean_${arm}.fastq.gz" \
    -j "$OUT_DIR/${arm}/fastp.json" -h /dev/null -w "$THREADS" \
    > "$OUT_DIR/${arm}/fastp.log" 2>&1
done

echo "[4/5] salmon on both arms (same nuclear index, same flags)"
for arm in seqtk head; do
  salmon quant -i "${REF_DIR}/salmon_index_tomato_nuclear" -l A \
    -r "$WORK/clean_${arm}.fastq.gz" -p "$THREADS" \
    --validateMappings --seqBias -o "$OUT_DIR/${arm}/salmon" \
    > "$OUT_DIR/${arm}/salmon.log" 2>&1
done

echo "[5/5] done"
rm -rf "$WORK"
cat > "$OUT_DIR/ablation_meta.json" <<JSON
{
  "srr": "${SRR}",
  "requested_reads": ${N},
  "seed": ${SEED},
  "threads": ${THREADS},
  "sra_bytes": $(stat -c %s "$SRA"),
  "seqtk_quant": "${OUT_DIR}/seqtk/salmon/quant.sf",
  "head_quant": "${OUT_DIR}/head/salmon/quant.sf"
}
JSON
echo "wrote $OUT_DIR/ablation_meta.json"
