#!/usr/bin/env bash
# T05 Step 2: Parallel Batch Orchestrator (Checkpoint/Resume-Safe for AWS Spot EC2)
# Reads data/manifests/tomato_pilot_284_srr_resolved.csv, groups multi-run GSMs,
# executes concurrent workers (4 threads each on c6i.8xlarge), and aggregates compact matrices.
#
# T05 red-team fixes (see tasks/inbox/T05_redteam_audit/REPORT_T05_REDTEAM.md):
#   - samples with an estimated peak footprint >= BIG_GB run with JOBS_BIG workers instead of JOBS
#   - the GNU parallel joblog is bound to the manifest content: --resume-failed matches jobs by
#     sequence number, so a changed manifest would otherwise skip the wrong samples
#   - stale /scratch/work directories from a signalled worker are swept before a new batch
#   - a failed worker no longer prevents aggregation and upload of everything that succeeded
#   - aggregation requires the .DONE marker, checks transcript consistency and fails on zero samples
#   - results are synced to S3 periodically while the batch runs, not only after it ends
#
# Usage:
#   # Stage 0 Smoke Test (12 samples incl. GSE206365 bridge + head-vs-seqtk ablation):
#   bash scripts/cloud/02_run_pilot_batch.sh --stage smoke --jobs 4
#
#   # Stage 1 Full Pilot (all 272 resolved tomato GSMs):
#   bash scripts/cloud/02_run_pilot_batch.sh --stage full --jobs 8 --s3-dest s3://your-bucket/phytoanchor_pilot/

set -euo pipefail

STAGE="smoke"
JOBS=8
JOBS_BIG=3
BIG_GB=15.0
SCRATCH_ROOT="${SCRATCH_ROOT:-/scratch}"
OUT_ROOT="${OUT_ROOT:-${SCRATCH_ROOT}/out}"
REF_DIR="${REF_DIR:-${SCRATCH_ROOT}/phytoanchor_ref}"
WORK_ROOT="${WORK_ROOT:-${SCRATCH_ROOT}/work}"
MANIFEST="data/manifests/tomato_pilot_284_srr_resolved.csv"
S3_DEST=""
SYNC_EVERY=600

while [[ $# -gt 0 ]]; do
  case "$1" in
    --stage) STAGE="$2"; shift 2 ;;
    --jobs) JOBS="$2"; shift 2 ;;
    --jobs-big) JOBS_BIG="$2"; shift 2 ;;
    --big-gb) BIG_GB="$2"; shift 2 ;;
    --scratch)
      SCRATCH_ROOT="$2"
      OUT_ROOT="${SCRATCH_ROOT}/out"
      REF_DIR="${SCRATCH_ROOT}/phytoanchor_ref"
      WORK_ROOT="${SCRATCH_ROOT}/work"
      shift 2 ;;
    --out) OUT_ROOT="$2"; shift 2 ;;
    --ref) REF_DIR="$2"; shift 2 ;;
    --work) WORK_ROOT="$2"; shift 2 ;;
    --manifest) MANIFEST="$2"; shift 2 ;;
    --s3-dest) S3_DEST="$2"; shift 2 ;;
    --sync-every) SYNC_EVERY="$2"; shift 2 ;;
    *) echo "Unknown arg: $1"; exit 1 ;;
  esac
done

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-${SCRATCH_ROOT}/micromamba}"
eval "$(micromamba shell hook --shell bash)"
micromamba activate phyto

mkdir -p "$OUT_ROOT" "$WORK_ROOT"
JOB_TSV="${OUT_ROOT}/job_queue_${STAGE}.tsv"

# Group multi-run GSMs into 1 line per GSM: gsm \t srr1,srr2 \t layout \t estimated peak GB
python3 - "$MANIFEST" "$STAGE" "$JOB_TSV" <<'PY'
import csv, sys
from collections import defaultdict

manifest, stage, out_tsv = sys.argv[1], sys.argv[2], sys.argv[3]
by_gsm = defaultdict(lambda: {"srrs": [], "layout": "SINGLE", "gse": "", "est_gb": 0.0})

with open(manifest, encoding="utf-8") as f:
    for r in csv.DictReader(f):
        if r["source_api"] == "UNRESOLVED" or not r["run_accession"]:
            continue
        g = r["gsm"]
        by_gsm[g]["srrs"].append(r["run_accession"])
        if r["library_layout"] == "PAIRED":
            by_gsm[g]["layout"] = "PAIRED"
        by_gsm[g]["gse"] = r["gse"]
        # footprint while fasterq-dump runs: SRA + final FASTQ + temporary files (about one more FASTQ)
        by_gsm[g]["est_gb"] += float(r["sra_gb_est"] or 0) + 2.0 * float(r["fastq_gb"] or 0)

items = sorted(by_gsm.items(), key=lambda kv: (0 if kv[1]["gse"] == "GSE206365" else 1, kv[1]["gse"], kv[0]))
if stage == "smoke":
    # Pick 12 samples: 6 from GSE206365 (leaf bridge) + up to 3 from each of 2 other studies
    smoke = [x for x in items if x[1]["gse"] == "GSE206365"][:6]
    other_gses = []
    for x in items:
        if x[1]["gse"] != "GSE206365" and len(smoke) < 12:
            if other_gses.count(x[1]["gse"]) < 3:
                smoke.append(x)
                other_gses.append(x[1]["gse"])
    items = smoke

with open(out_tsv, "w", encoding="utf-8", newline="") as f:
    for gsm, d in items:
        f.write(f"{gsm}\t{','.join(sorted(set(d['srrs'])))}\t{d['layout']}\t{d['est_gb']:.2f}\n")
print(f"[Queue] Stage={stage}: queued {len(items)} unique GSMs -> {out_tsv}")
PY

export ABLATION_HEAD=$([ "$STAGE" = "smoke" ] && echo "1" || echo "0")
export WORKER_THREADS=4
export QUANT_MODE="${QUANT_MODE:-split}"

# Samples at or above BIG_GB (estimated SRA + 2 x FASTQ) run with JOBS_BIG workers:
# the two largest GSMs need ~90 GB each while fasterq-dump is running.
BIG_TSV="${OUT_ROOT}/job_queue_${STAGE}_big.tsv"
REG_TSV="${OUT_ROOT}/job_queue_${STAGE}_regular.tsv"
awk -F'\t' -v big="$BIG_GB" '$4 >= big' "$JOB_TSV" > "$BIG_TSV"
awk -F'\t' -v big="$BIG_GB" '$4 <  big' "$JOB_TSV" > "$REG_TSV"
echo "[QUEUE] $(wc -l < "$REG_TSV") regular samples (<= $JOBS workers) + $(wc -l < "$BIG_TSV") samples >= ${BIG_GB} GB (<= $JOBS_BIG workers)"

# Work directories are only removed by the worker's own cleanup; a signalled worker leaves them behind.
if pgrep -f "01_run_sample_worker.sh" >/dev/null 2>&1; then
  echo "[WARN] other workers are still running; stale directories under $WORK_ROOT are kept"
else
  rm -rf "${WORK_ROOT:?}"/GSM*_* 2>/dev/null || true
fi

# --resume-failed identifies jobs by their position in the input. Binding the joblog name to the
# manifest checksum starts a fresh log whenever the manifest changes, so positions cannot shift.
MANIFEST_TAG="$(sha256sum "$MANIFEST" | cut -c1-12)"
FAILED_BATCHES=0
AGGREGATE_RC=0
run_batch() {  # run_batch <tsv> <jobs> <tag>
  [ -s "$1" ] || return 0
  parallel --colsep '\t' -j "$2" --timeout 8h \
    --joblog "${OUT_ROOT}/parallel_${STAGE}_$3_${MANIFEST_TAG}.log" --resume-failed \
    bash scripts/cloud/01_run_sample_worker.sh {1} {2} {3} "$OUT_ROOT" "$REF_DIR" :::: "$1" \
    || FAILED_BATCHES=$((FAILED_BATCHES + 1))
}

sync_to_s3() {
  aws s3 sync "$OUT_ROOT" "$S3_DEST" --exclude "*/salmon_quant*/aux_info/*" --exclude "*.bam" \
    --exclude "*/logs/*" --only-show-errors
}

SYNC_PID=""
stop_sync() {
  if [ -n "$SYNC_PID" ]; then kill "$SYNC_PID" 2>/dev/null || true; wait "$SYNC_PID" 2>/dev/null || true; SYNC_PID=""; fi
}
if [ -n "$S3_DEST" ] && [ "$SYNC_EVERY" -gt 0 ]; then
  # A Spot interruption terminates the instance by default: whatever reached S3 is what survives.
  ( while sleep "$SYNC_EVERY"; do sync_to_s3 || true; done ) &
  SYNC_PID=$!
  trap stop_sync EXIT
fi

echo "[RUN] Launching GNU parallel (QUANT_MODE=${QUANT_MODE}, ABLATION_HEAD=${ABLATION_HEAD})..."
echo "[RUN] samples >= ${BIG_GB} GB with ${JOBS_BIG} workers ..."
run_batch "$BIG_TSV" "$JOBS_BIG" big
echo "[RUN] remaining samples with ${JOBS} workers ..."
run_batch "$REG_TSV" "$JOBS" regular

echo "[AGGREGATE] Merging per-sample QC summaries & Salmon TPM matrix..."
python3 - "$OUT_ROOT" "$STAGE" "$JOB_TSV" <<'PY' || AGGREGATE_RC=$?
import csv, gzip, json, pathlib, sys

out_root = pathlib.Path(sys.argv[1])
stage = sys.argv[2]
expected = [line.split("\t")[0] for line in pathlib.Path(sys.argv[3]).read_text().splitlines() if line.strip()]

qc_rows = []
tpm_by_gsm = {}
genes = None

for gsm_dir in sorted(out_root.glob("GSM*")):
    if not (gsm_dir / ".DONE").exists():      # outputs of an interrupted sample are never merged
        continue
    qcf = gsm_dir / f"{gsm_dir.name}_qc_summary.json"
    qsf = gsm_dir / "salmon_quant" / "quant.sf"
    if not (qcf.exists() and qsf.exists()):
        continue
    qc_rows.append(json.loads(qcf.read_text()))
    vals = []
    g_list = []
    with open(qsf) as f:
        next(f)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            g_list.append(parts[0])
            vals.append(parts[3])  # TPM
    if genes is None:
        genes = g_list
    elif g_list != genes:
        raise SystemExit(f"[AGGREGATE] transcript list of {gsm_dir.name} differs from the first sample")
    tpm_by_gsm[gsm_dir.name] = vals

if not qc_rows:
    raise SystemExit("[AGGREGATE] no completed sample: nothing to merge")
if genes and tpm_by_gsm:
    gsms = sorted(tpm_by_gsm.keys())
    with gzip.open(out_root / f"tomato_{stage}_tpm_matrix.tsv.gz", "wt") as f:
        f.write("transcript_id\t" + "\t".join(gsms) + "\n")
        for idx, g in enumerate(genes):
            f.write(g + "\t" + "\t".join(tpm_by_gsm[gsm][idx] for gsm in gsms) + "\n")
if qc_rows:
    with open(out_root / f"tomato_{stage}_qc_fingerprints.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(qc_rows[0].keys()))
        w.writeheader()
        w.writerows(qc_rows)

missing = sorted(set(expected) - set(tpm_by_gsm))
print(f"[AGGREGATE] Merged {len(qc_rows)} of {len(expected)} queued samples -> "
      f"tomato_{stage}_qc_fingerprints.csv & tomato_{stage}_tpm_matrix.tsv.gz")
missing_file = out_root / f"tomato_{stage}_missing_samples.txt"
if missing:
    missing_file.write_text("\n".join(missing) + "\n")
    print(f"[AGGREGATE] {len(missing)} samples are not complete; list written to tomato_{stage}_missing_samples.txt")
elif missing_file.exists():
    missing_file.unlink()
    print(f"[AGGREGATE] All samples complete; removed stale {missing_file.name}")
PY

if [ -n "$S3_DEST" ]; then
  stop_sync
  echo "[SYNC] Uploading compact matrices, QC JSONs, and coding SNP VCFs to ${S3_DEST}..."
  sync_to_s3
fi

if [ "$FAILED_BATCHES" -gt 0 ] || [ "$AGGREGATE_RC" -ne 0 ]; then
  echo "[NOT DONE] Stage=${STAGE}: some workers failed or nothing could be merged. Rerun the same command to retry only the unfinished samples." >&2
  exit 1
fi
echo "[ALL DONE] Stage=${STAGE} finished! REMEMBER TO TERMINATE YOUR EC2 INSTANCE ONCE S3 SYNC COMPLETES."
