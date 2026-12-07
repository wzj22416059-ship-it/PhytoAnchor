#!/usr/bin/env bash
# T05 Step 2: Parallel Batch Orchestrator (Checkpoint/Resume-Safe for AWS Spot EC2)
# Reads data/manifests/tomato_pilot_284_srr_resolved.csv, groups multi-run GSMs,
# executes 8 concurrent workers (4 threads each on c6i.8xlarge), and aggregates compact matrices.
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
OUT_ROOT="/scratch/out"
REF_DIR="/scratch/phytoanchor_ref"
MANIFEST="data/manifests/tomato_pilot_284_srr_resolved.csv"
S3_DEST=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --stage) STAGE="$2"; shift 2 ;;
    --jobs) JOBS="$2"; shift 2 ;;
    --out) OUT_ROOT="$2"; shift 2 ;;
    --ref) REF_DIR="$2"; shift 2 ;;
    --manifest) MANIFEST="$2"; shift 2 ;;
    --s3-dest) S3_DEST="$2"; shift 2 ;;
    *) echo "Unknown arg: $1"; exit 1 ;;
  esac
done

eval "$(micromamba shell hook --shell bash)"
micromamba activate phyto

mkdir -p "$OUT_ROOT"
JOB_TSV="${OUT_ROOT}/job_queue_${STAGE}.tsv"

# Group multi-run GSMs into 1 line per GSM: gsm \t srr1,srr2 \t layout
python3 - "$MANIFEST" "$STAGE" "$JOB_TSV" <<'PY'
import csv, sys
from collections import defaultdict

manifest, stage, out_tsv = sys.argv[1], sys.argv[2], sys.argv[3]
by_gsm = defaultdict(lambda: {"srrs": [], "layout": "SINGLE", "gse": "", "role": ""})

with open(manifest, encoding="utf-8") as f:
    for r in csv.DictReader(f):
        if r["source_api"] == "UNRESOLVED" or not r["run_accession"]:
            continue
        g = r["gsm"]
        by_gsm[g]["srrs"].append(r["run_accession"])
        if r["library_layout"] == "PAIRED":
            by_gsm[g]["layout"] = "PAIRED"
        by_gsm[g]["gse"] = r["gse"]

items = sorted(by_gsm.items(), key=lambda kv: (0 if kv[1]["gse"] == "GSE206365" else 1, kv[1]["gse"], kv[0]))
if stage == "smoke":
    # Pick 12 samples: 6 from GSE206365 (leaf bridge) + 6 from 2 other studies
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
        f.write(f"{gsm}\t{','.join(sorted(set(d['srrs'])))}\t{d['layout']}\n")
print(f"[Queue] Stage={stage}: queued {len(items)} unique GSMs -> {out_tsv}")
PY

export ABLATION_HEAD=$([ "$STAGE" = "smoke" ] && echo "1" || echo "0")
export WORKER_THREADS=4

echo "[RUN] Launching GNU parallel (${JOBS} concurrent workers, ABLATION_HEAD=${ABLATION_HEAD})..."
parallel --colsep '\t' -j "$JOBS" --joblog "${OUT_ROOT}/parallel_${STAGE}.log" --resume-failed \
  bash scripts/cloud/01_run_sample_worker.sh {1} {2} {3} "$OUT_ROOT" "$REF_DIR" :::: "$JOB_TSV"

echo "[AGGREGATE] Merging per-sample QC summaries & Salmon TPM matrix..."
python3 - "$OUT_ROOT" "$STAGE" <<'PY'
import csv, gzip, json, pathlib, sys

out_root = pathlib.Path(sys.argv[1])
stage = sys.argv[2]

qc_rows = []
tpm_by_gsm = {}
genes = None

for gsm_dir in sorted(out_root.glob("GSM*")):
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
            if genes is None:
                g_list.append(parts[0])
            vals.append(parts[3])  # TPM
    if genes is None:
        genes = g_list
    tpm_by_gsm[gsm_dir.name] = vals

if qc_rows:
    with open(out_root / f"tomato_{stage}_qc_fingerprints.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(qc_rows[0].keys()))
        w.writeheader()
        w.writerows(qc_rows)

if genes and tpm_by_gsm:
    gsms = sorted(tpm_by_gsm.keys())
    with gzip.open(out_root / f"tomato_{stage}_tpm_matrix.tsv.gz", "wt") as f:
        f.write("transcript_id\t" + "\t".join(gsms) + "\n")
        for idx, g in enumerate(genes):
            f.write(g + "\t" + "\t".join(tpm_by_gsm[gsm][idx] for gsm in gsms) + "\n")

print(f"[AGGREGATE] Merged {len(qc_rows)} samples -> tomato_{stage}_qc_fingerprints.csv & tomato_{stage}_tpm_matrix.tsv.gz")
PY

if [ -n "$S3_DEST" ]; then
  echo "[SYNC] Uploading compact matrices, QC JSONs, and coding SNP VCFs to ${S3_DEST}..."
  aws s3 sync "$OUT_ROOT" "$S3_DEST" --exclude "*/salmon_quant/aux_info/*" --exclude "*.bam"
fi

echo "[ALL DONE] Stage=${STAGE} finished! REMEMBER TO TERMINATE YOUR EC2 INSTANCE ONCE S3 SYNC COMPLETES."
