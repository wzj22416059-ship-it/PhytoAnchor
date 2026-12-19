#!/usr/bin/env bash
# run_il_pan_salmon.sh -- quantify the samples of an explicit samplesheet against the
# M82 x LA0716 dual-parent pan-transcriptome with salmon, then build the unified matrix.
#
# Samplesheet (CSV with a header line; group and replicate are optional):
#     sample_id,r1,r2,group,replicate
#     S26F2148_rep1,S26F2148_rep1_1_URNA.R1.fq.gz,S26F2148_rep1_2_URNA.R2.fq.gz,M82,1
#     IL4-1_leaf_a,IL4-1_leaf_a.fq.gz,,IL,1
#
# Nothing is discovered by a glob: a sample that is not in the sheet is not quantified,
# and a file name may contain anything a CSV value can hold.  sample_id becomes a
# directory name, so it may only contain letters, digits, '.', '_' and '-'.  Read paths
# are taken as written, i.e. relative to the directory the script is run from.
#
# Usage:
#     bash run_il_pan_salmon.sh --samplesheet samplesheet.csv \
#         --pantranscriptome m82_la0716_pantranscriptome.fa \
#         --map pantranscriptome_index_map.tsv --out-dir il_pan_out \
#         [--threads 8] [--kmer 31] [--force] [--rebuild-index] [--libtype A] \
#         [--subsample-reads 0 --subsample-seed 42 --two-pass \
#          --two-pass-mode two_pass_b|strict_pass2] \
#         [--parent-a M82 --parent-b LA0716] \
#         [--num-bootstraps 30] [--thinning-factor N] \
#         [--min-reads 10 --min-genes 5 --aa-max 0.15 --bb-min 0.85 \
#          --switch-rate 0.01 --emission-error 0.05]
#
# Salmon detects the library type of every sample itself (-l A).  What it detected is
# read back from aux_info/lib_format_counts.json and appended to
# strandedness_check.jsonl, so the detection is on record and not just assumed.  A
# sample whose reads fit no single library type stops the run; it can then be re-run
# with --libtype <type>, which only redoes the samples that have no quant.sf yet.
#
# Environment:
#     SALMON_BIN          salmon executable (default: salmon on PATH)
#     SEQTK_BIN           seqtk executable (default: seqtk on PATH; set empty to force Python fallback)
#     IL_PAN_PYTHON       Python 3 interpreter (default: python3, else python)
#     SALMON_INDEX        reuse this index instead of building <out-dir>/salmon_index
#     SALMON_QUANT_FLAGS  default "--validateMappings --gcBias --seqBias"
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SALMON="${SALMON_BIN:-salmon}"
if [ -n "${IL_PAN_PYTHON:-}" ]; then
  PYTHON="$IL_PAN_PYTHON"
elif command -v python3 >/dev/null 2>&1; then
  PYTHON="$(command -v python3)"
else
  PYTHON="$(command -v python)"
fi
THREADS=8
KMER=31
FORCE=0
LIBTYPE="A"
SUBSAMPLE_READS=0
SUBSAMPLE_SEED=42
TWO_PASS=0
TWO_PASS_MODE="two_pass_b"
PARENT_A="M82"
PARENT_B="LA0716"
NUM_BOOTSTRAPS=0
THINNING_FACTOR=""
SAMPLESHEET=""
PAN_FA=""
MAP=""
OUT_DIR=""
PARSE_ARGS=()
read -r -a QUANT_FLAGS <<< "${SALMON_QUANT_FLAGS:---validateMappings --gcBias --seqBias}"

usage() {
  # print the header comment, which ends two lines above "set -euo pipefail"
  sed -n '2,/^set -euo pipefail$/p' "${BASH_SOURCE[0]}" | sed '$d' | sed 's/^# \{0,1\}//'
}

while [ $# -gt 0 ]; do
  case "$1" in
    --samplesheet) SAMPLESHEET="$2"; shift 2 ;;
    --pantranscriptome) PAN_FA="$2"; shift 2 ;;
    --map) MAP="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --kmer) KMER="$2"; shift 2 ;;
    --libtype) LIBTYPE="$2"; shift 2 ;;
    --force) FORCE=1; shift ;;
    --subsample-reads) SUBSAMPLE_READS="$2"; shift 2 ;;
    --subsample-seed) SUBSAMPLE_SEED="$2"; shift 2 ;;
    --two-pass) TWO_PASS=1; shift ;;
    --two-pass-mode) TWO_PASS_MODE="$2"; shift 2 ;;
    --strict-pass2) TWO_PASS_MODE="strict_pass2"; shift ;;
    --parent-a) PARENT_A="$2"; shift 2 ;;
    --parent-b) PARENT_B="$2"; shift 2 ;;
    --num-bootstraps) NUM_BOOTSTRAPS="$2"; shift 2 ;;
    --thinning-factor) THINNING_FACTOR="$2"; shift 2 ;;
    --rebuild-index) REBUILD_INDEX=1; shift ;;
    --min-reads|--min-genes|--aa-max|--bb-min|--switch-rate|--emission-error)
      PARSE_ARGS+=("$1" "$2"); shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown argument '$1' (see --help)" >&2; exit 1 ;;
  esac
done
REBUILD_INDEX="${REBUILD_INDEX:-0}"

die() { echo "ERROR: $*" >&2; exit 1; }
[ $# -eq 0 ] || die "an option is missing its value"
for pair in "SAMPLESHEET:--samplesheet" "PAN_FA:--pantranscriptome" "MAP:--map" "OUT_DIR:--out-dir"; do
  name="${pair%%:*}"
  [ -n "${!name}" ] || die "${pair#*:} is required"
done
[ -f "$SAMPLESHEET" ] || die "samplesheet not found: $SAMPLESHEET"
[ -f "$PAN_FA" ] || die "pan-transcriptome not found: $PAN_FA"
[ -f "$MAP" ] || die "index map not found: $MAP"
command -v "$SALMON" >/dev/null 2>&1 || die "salmon not found ($SALMON); set SALMON_BIN"
command -v "$PYTHON" >/dev/null 2>&1 || die "Python 3 not found; set IL_PAN_PYTHON"
[ "$THREADS" -ge 1 ] 2>/dev/null || die "--threads must be a positive integer"
[ "$KMER" -ge 11 ] 2>/dev/null && [ "$KMER" -le 31 ] 2>/dev/null || die "--kmer must be from 11 to 31"
[ "$SUBSAMPLE_READS" -ge 0 ] 2>/dev/null || die "--subsample-reads must be a non-negative integer"
[ "$SUBSAMPLE_SEED" -ge 0 ] 2>/dev/null || die "--subsample-seed must be a non-negative integer"
[ "$NUM_BOOTSTRAPS" -ge 0 ] 2>/dev/null || die "--num-bootstraps must be a non-negative integer"
case "$TWO_PASS_MODE" in two_pass_b|strict_pass2) ;; *) die "--two-pass-mode must be two_pass_b or strict_pass2" ;; esac
[ -n "$PARENT_A" ] && [ -n "$PARENT_B" ] && [ "$PARENT_A" != "$PARENT_B" ] || die "--parent-a and --parent-b must be non-empty and different"
# --thinningFactor is a Gibbs-only option.  Strip it from SALMON_QUANT_FLAGS
# whenever bootstraps are requested (--numBootstraps 30 is valid), then append
# the requested bootstrap count exactly once.
_BOOT_IN_FLAGS=0
for _flag in ${QUANT_FLAGS[@]+"${QUANT_FLAGS[@]}"}; do
  case "$_flag" in
    --numBootstraps|--numBootstraps=*|--num-bootstraps|--num-bootstraps=*) _BOOT_IN_FLAGS=1 ;;
  esac
done
if [ "$NUM_BOOTSTRAPS" -gt 0 ]; then
  _CLEAN_FLAGS=()
  _i=0
  while [ "$_i" -lt "${#QUANT_FLAGS[@]}" ]; do
    _flag="${QUANT_FLAGS[$_i]}"
    case "$_flag" in
      --thinningFactor|--thinning-factor) echo "[WARN] removing $_flag with --numBootstraps" >&2; _i=$((_i+2)) ;;
      --thinningFactor=*|--thinning-factor=*) echo "[WARN] removing $_flag with --numBootstraps" >&2; _i=$((_i+1)) ;;
      --numBootstraps|--num-bootstraps) _i=$((_i+2)) ;;
      --numBootstraps=*|--num-bootstraps=*) _i=$((_i+1)) ;;
      *) _CLEAN_FLAGS+=("$_flag"); _i=$((_i+1)) ;;
    esac
  done
  QUANT_FLAGS=("${_CLEAN_FLAGS[@]}" --numBootstraps "$NUM_BOOTSTRAPS")
  if [ -n "$THINNING_FACTOR" ]; then
    echo "[WARN] ignoring --thinning-factor because --numBootstraps/--num-bootstraps is used" >&2
  fi
elif [ "$_BOOT_IN_FLAGS" = 1 ]; then
  _CLEAN_FLAGS=()
  _i=0
  while [ "$_i" -lt "${#QUANT_FLAGS[@]}" ]; do
    _flag="${QUANT_FLAGS[$_i]}"
    case "$_flag" in
      --thinningFactor|--thinning-factor) echo "[WARN] removing $_flag with --numBootstraps" >&2; _i=$((_i+2)) ;;
      --thinningFactor=*|--thinning-factor=*) echo "[WARN] removing $_flag with --numBootstraps" >&2; _i=$((_i+1)) ;;
      *) _CLEAN_FLAGS+=("$_flag"); _i=$((_i+1)) ;;
    esac
  done
  QUANT_FLAGS=("${_CLEAN_FLAGS[@]}")
  if [ -n "$THINNING_FACTOR" ]; then
    echo "[WARN] ignoring --thinning-factor because SALMON_QUANT_FLAGS uses --numBootstraps" >&2
  fi
elif [ -n "$THINNING_FACTOR" ]; then
  QUANT_FLAGS+=(--thinningFactor "$THINNING_FACTOR")
fi
mkdir -p "$OUT_DIR"
OUT_DIR="$(cd "$OUT_DIR" && pwd)"
mkdir -p "$OUT_DIR/logs" "$OUT_DIR/quant"

# One record = sample_id, r1, r2, group, replicate, separated by NUL so that any file
# name survives.  The table is read with Python's csv module, not by splitting on commas.
emit_samplesheet() {
  "$PYTHON" - "$SAMPLESHEET" <<'PY'
import csv, os, re, sys

path = sys.argv[1]
with open(path, encoding="utf-8-sig", newline="") as handle:
    reader = csv.DictReader(handle)
    names = [(name or "").strip().lower() for name in (reader.fieldnames or [])]
    for column in ("sample_id", "r1", "r2"):
        if column not in names:
            sys.exit(f"ERROR: {path}: the samplesheet needs the columns sample_id, r1, r2")
    actual = {name.strip().lower(): name for name in reader.fieldnames}

    def field(row, column):
        return (row.get(actual[column]) or "").strip() if column in actual else ""

    seen = set()
    for line, row in enumerate(reader, 2):
        sample_id, r1, r2 = field(row, "sample_id"), field(row, "r1"), field(row, "r2")
        if not (sample_id or r1 or r2):
            continue
        if not re.fullmatch(r"[A-Za-z0-9._-]+", sample_id):
            sys.exit(f"ERROR: {path} line {line}: sample_id '{sample_id}' may only contain letters, "
                     "digits, '.', '_' and '-'")
        if sample_id in seen:
            sys.exit(f"ERROR: {path} line {line}: sample_id {sample_id} appears twice")
        if not r1:
            sys.exit(f"ERROR: {path} line {line}: {sample_id} has no r1")
        for label, value in (("r1", r1), ("r2", r2)):
            if value and not os.path.isfile(value):
                sys.exit(f"ERROR: {path} line {line}: {sample_id}: {label} file not found: {value}")
        seen.add(sample_id)
        sys.stdout.write("\0".join((sample_id, r1, r2, field(row, "group"), field(row, "replicate"))) + "\0")
PY
}

SAMPLE_IDS=()
R1S=()
R2S=()
SAMPLE_GROUPS=()
REPLICATES=()
while IFS= read -r -d '' sample_id && IFS= read -r -d '' r1 && IFS= read -r -d '' r2 \
   && IFS= read -r -d '' group && IFS= read -r -d '' replicate; do
  SAMPLE_IDS+=("$sample_id")
  R1S+=("$r1")
  R2S+=("$r2")
  SAMPLE_GROUPS+=("$group")
  REPLICATES+=("$replicate")
done < <(emit_samplesheet)
[ "${#SAMPLE_IDS[@]}" -gt 0 ] || die "no samples read from $SAMPLESHEET"

# 0. Optional uniform random read subsampling.  seqtk is preferred; if it is
# not installed, parse_il_pan_quant.py applies Algorithm R to complete records.
# Both mates of a pair use the same seed and the same selected record indices;
# we never take the first N reads.
if [ "$SUBSAMPLE_READS" -gt 0 ]; then
  if [ -n "${SEQTK_BIN+x}" ]; then
    SEQTK="$SEQTK_BIN"
  else
    SEQTK="$(command -v seqtk 2>/dev/null || true)"
  fi
  SUBSAMPLE_DIR="$OUT_DIR/subsample/N${SUBSAMPLE_READS}_s${SUBSAMPLE_SEED}"
  mkdir -p "$SUBSAMPLE_DIR"
  for number in "${!SAMPLE_IDS[@]}"; do
    sample_id="${SAMPLE_IDS[$number]}"
    out1="$SUBSAMPLE_DIR/${sample_id}.R1.fq"
    if [ -n "${R2S[$number]}" ]; then
      out2="$SUBSAMPLE_DIR/${sample_id}.R2.fq"
      if [ "$FORCE" = "1" ] || [ ! -s "$out1" ] || [ ! -s "$out2" ]; then
        echo "[SUBSAMPLE] $sample_id ($SUBSAMPLE_READS reads, $( [ -n "$SEQTK" ] && echo seqtk || echo python-Algorithm-R ))"
        if [ -n "$SEQTK" ]; then
          "$SEQTK" sample -s"$SUBSAMPLE_SEED" "${R1S[$number]}" "$SUBSAMPLE_READS" > "$out1"
          "$SEQTK" sample -s"$SUBSAMPLE_SEED" "${R2S[$number]}" "$SUBSAMPLE_READS" > "$out2"
        else
          "$PYTHON" "$SCRIPT_DIR/parse_il_pan_quant.py" subsample \
            --r1 "${R1S[$number]}" --r2 "${R2S[$number]}" \
            --out-r1 "$out1" --out-r2 "$out2" \
            --reads "$SUBSAMPLE_READS" --seed "$SUBSAMPLE_SEED" >/dev/null
        fi
      fi
      R1S[$number]="$out1"
      R2S[$number]="$out2"
    else
      if [ "$FORCE" = "1" ] || [ ! -s "$out1" ]; then
        echo "[SUBSAMPLE] $sample_id ($SUBSAMPLE_READS reads, $( [ -n "$SEQTK" ] && echo seqtk || echo python-Algorithm-R ))"
        if [ -n "$SEQTK" ]; then
          "$SEQTK" sample -s"$SUBSAMPLE_SEED" "${R1S[$number]}" "$SUBSAMPLE_READS" > "$out1"
        else
          "$PYTHON" "$SCRIPT_DIR/parse_il_pan_quant.py" subsample \
            --r1 "${R1S[$number]}" --out-r1 "$out1" \
            --reads "$SUBSAMPLE_READS" --seed "$SUBSAMPLE_SEED" >/dev/null
        fi
      fi
      R1S[$number]="$out1"
    fi
  done
fi

# 0b. Paired-end parity check (especially after seqtk same-seed sampling).
# The two mates must have the same number of records and matching first/last
# read names; otherwise salmon would silently pair unrelated reads.
for number in "${!SAMPLE_IDS[@]}"; do
  if [ -n "${R2S[$number]}" ]; then
    "$PYTHON" - "${R1S[$number]}" "${R2S[$number]}" "${SAMPLE_IDS[$number]}" <<'PY'
import gzip, sys

def open_text(path):
    return gzip.open(path, "rt", errors="replace") if str(path).lower().endswith(".gz") else open(path, errors="replace")

def core_header(line):
    token = line[1:].strip().split()[0]
    for suffix in ("/1", "/2"):
        if token.endswith(suffix):
            token = token[:-2]
            break
    return token

def scan(path):
    n = 0
    first = last = None
    with open_text(path) as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            if not header.startswith("@"):
                raise SystemExit(f"malformed FASTQ header in {path} at record {n + 1}")
            for _ in range(3):
                if not handle.readline():
                    raise SystemExit(f"truncated FASTQ record in {path} at record {n + 1}")
            name = core_header(header)
            if first is None:
                first = name
            last = name
            n += 1
    return n, first, last

r1, r2, sample = sys.argv[1:4]
n1, f1, l1 = scan(r1)
n2, f2, l2 = scan(r2)
if n1 != n2 or f1 != f2 or l1 != l2:
    raise SystemExit(
        f"paired FASTQ parity check failed for {sample}: R1 n={n1} ({f1}..{l1}) "
        f"!= R2 n={n2} ({f2}..{l2})")
print(f"[PARITY] {sample}: {n1} paired records OK")
PY
  fi
done

# 1. One index for every sample.
INDEX_DIR="${SALMON_INDEX:-$OUT_DIR/salmon_index}"
if [ "$REBUILD_INDEX" = "1" ]; then
  if [ -n "${SALMON_INDEX:-}" ]; then
    die "--rebuild-index cannot be combined with SALMON_INDEX; remove that index directory yourself"
  fi
  rm -rf -- "$INDEX_DIR"
fi
if [ ! -s "$INDEX_DIR/info.json" ]; then
  if [ -n "${SALMON_INDEX:-}" ]; then
    die "SALMON_INDEX=$INDEX_DIR holds no info.json, so it is not a salmon index"
  fi
  echo "[INDEX] building the dual-parent index (k=$KMER, --keepDuplicates) from $(basename "$PAN_FA")"
  "$SALMON" index -t "$PAN_FA" -i "$INDEX_DIR" -k "$KMER" --keepDuplicates -p "$THREADS" \
    > "$OUT_DIR/logs/salmon_index.log" 2>&1 || die "salmon index failed, see $OUT_DIR/logs/salmon_index.log"
fi

# 2. Quantify every sample; resume by skipping the ones that already have a quant.sf.
QUANT_SHEET="$OUT_DIR/samplesheet.quant.csv"
printf 'sample_id,quant_sf_path,group,replicate\n' > "$QUANT_SHEET"
for number in "${!SAMPLE_IDS[@]}"; do
  sample_id="${SAMPLE_IDS[$number]}"
  quant_dir="$OUT_DIR/quant/$sample_id"
  log="$OUT_DIR/logs/quant_${sample_id}.log"
  if [ -s "$quant_dir/quant.sf" ] && [ "$FORCE" = "0" ]; then
    echo "[QUANT] $sample_id: quant.sf exists, skipping (use --force to quantify again)"
  else
    if [ -n "${R2S[$number]}" ]; then
      reads=(-1 "${R1S[$number]}" -2 "${R2S[$number]}")
    else
      reads=(-r "${R1S[$number]}")
    fi
    echo "[QUANT] $sample_id"
    if ! "$SALMON" quant -i "$INDEX_DIR" -l "$LIBTYPE" ${QUANT_FLAGS[@]+"${QUANT_FLAGS[@]}"} \
         -p "$THREADS" "${reads[@]}" -o "$quant_dir" > "$log" 2>&1; then
      hint="$(grep -m 2 -i 'library type' "$log" | tr '\n' ' ')"
      die "salmon quant failed for $sample_id, see $log${hint:+ ($hint)}"
    fi
  fi

  # 3. Put what salmon detected about the library type on record.
  "$PYTHON" "$SCRIPT_DIR/parse_il_pan_quant.py" strandedness --quant-dir "$quant_dir" \
    | tee -a "$OUT_DIR/strandedness_check.jsonl"
  # "GROUPS" is a bash built-in (the user's groups), so the arrays carry a prefix; ":-" keeps an
  # empty cell from counting as unset under "set -u" in older bash versions
  "$PYTHON" - "$QUANT_SHEET" "$sample_id" "$quant_dir/quant.sf" "${SAMPLE_GROUPS[$number]:-}" \
    "${REPLICATES[$number]:-}" <<'PY'
import csv, sys

path, sample_id, quant, group, replicate = sys.argv[1:6]
with open(path, "a", encoding="utf-8", newline="") as handle:
    csv.writer(handle, lineterminator="\n").writerow([sample_id, quant, group, replicate])
PY
done
if [ "$LIBTYPE" != "A" ]; then
  echo "[NOTE] library type was set to $LIBTYPE for every sample quantified in this run, not detected"
fi

# 4. Unified matrix, allelic ratios and segments.
echo "[PARSE] unified matrix, allelic ratios and AA/AB/BB segments"
"$PYTHON" "$SCRIPT_DIR/parse_il_pan_quant.py" --samplesheet "$QUANT_SHEET" --map "$MAP" \
  --out-dir "$OUT_DIR" --parent-a "$PARENT_A" --parent-b "$PARENT_B" \
  ${PARSE_ARGS[@]+"${PARSE_ARGS[@]}"}

# 5. Optional two-pass: infer AA/AB/BB from Pass 1, then quantify every sample
# against its own genotype-matched reference (AA keeps M82, BB keeps LA0716
# including true PAVs, AB keeps both).  Counts and TPM are written to two_pass/.
if [ "$TWO_PASS" = "1" ]; then
  TWO_DIR="$OUT_DIR/two_pass"
  mkdir -p "$TWO_DIR/refs" "$TWO_DIR/index" "$TWO_DIR/quant" "$TWO_DIR/logs"
  TWO_SHEET="$TWO_DIR/samplesheet.quant.csv"
  printf 'sample_id,quant_sf_path,group,replicate\n' > "$TWO_SHEET"
  for number in "${!SAMPLE_IDS[@]}"; do
    sample_id="${SAMPLE_IDS[$number]}"
    ref_fa="$TWO_DIR/refs/${sample_id}.fa"
    ref_map="$TWO_DIR/refs/${sample_id}.map.tsv"
    echo "[TWO-PASS] $sample_id: cropping genotype-matched reference"
    "$PYTHON" "$SCRIPT_DIR/parse_il_pan_quant.py" two-pass-crop \
      --pan-fasta "$PAN_FA" --map "$MAP" --segments "$OUT_DIR/il_segments.tsv" \
      --sample-id "$sample_id" --out-fasta "$ref_fa" --out-map "$ref_map" \
      --two-pass-mode "$TWO_PASS_MODE" --parent-a "$PARENT_A" --parent-b "$PARENT_B" \
      > "$TWO_DIR/logs/crop_${sample_id}.json"
    idx_dir="$TWO_DIR/index/$sample_id"
    if [ "$FORCE" = "1" ]; then
      rm -rf -- "$idx_dir"
    fi
    if [ ! -s "$idx_dir/info.json" ]; then
      "$SALMON" index -t "$ref_fa" -i "$idx_dir" -k "$KMER" --keepDuplicates -p "$THREADS" \
        > "$TWO_DIR/logs/index_${sample_id}.log" 2>&1 || die "two-pass salmon index failed for $sample_id, see $TWO_DIR/logs/index_${sample_id}.log"
    fi
    quant_dir="$TWO_DIR/quant/$sample_id"
    log="$TWO_DIR/logs/quant_${sample_id}.log"
    if [ -s "$quant_dir/quant.sf" ] && [ "$FORCE" = "0" ]; then
      echo "[TWO-PASS] $sample_id: quant.sf exists, skipping"
    else
      if [ -n "${R2S[$number]}" ]; then
        reads=(-1 "${R1S[$number]}" -2 "${R2S[$number]}")
      else
        reads=(-r "${R1S[$number]}")
      fi
      echo "[TWO-PASS] $sample_id: salmon quant"
      if ! "$SALMON" quant -i "$idx_dir" -l "$LIBTYPE" ${QUANT_FLAGS[@]+"${QUANT_FLAGS[@]}"} \
           -p "$THREADS" "${reads[@]}" -o "$quant_dir" > "$log" 2>&1; then
        die "two-pass salmon quant failed for $sample_id, see $log"
      fi
    fi
    "$PYTHON" - "$TWO_SHEET" "$sample_id" "$quant_dir/quant.sf" "${SAMPLE_GROUPS[$number]:-}" \
      "${REPLICATES[$number]:-}" <<'PY'
import csv, sys

path, sample_id, quant, group, replicate = sys.argv[1:6]
with open(path, "a", encoding="utf-8", newline="") as handle:
    csv.writer(handle, lineterminator="\n").writerow([sample_id, quant, group, replicate])
PY
  done
  # Denominator transparency: the cropped references differ by sample, so
  # per-sample TPM columns normalize over different transcript sets.  Emit
  # the kept/removed/length summary and make the caveat impossible to miss.
  "$PYTHON" - "$TWO_DIR" <<'PY'
import csv, glob, json, os, sys
two = sys.argv[1]
rows = []
for path in sorted(glob.glob(os.path.join(two, "logs", "crop_*.json"))):
    with open(path, encoding="utf-8") as handle:
        d = json.load(handle)
    total = int(d.get("n_transcripts_total", 0))
    removed = int(d.get("n_removed_transcripts", 0))
    rows.append({
        "sample_id": d.get("sample_id", ""),
        "mode": d.get("mode", ""),
        "n_kept_transcripts": int(d.get("n_kept_transcripts", d.get("n_transcripts_selected", 0))),
        "n_removed_transcripts": removed,
        "removed_fraction": (removed / total) if total else 0.0,
        "ref_length_bp": int(d.get("ref_length_bp", 0)),
        "total_reference_length_bp": int(d.get("total_reference_length_bp", 0)),
    })
if not rows:
    raise SystemExit("no crop JSON files to summarise")
out = os.path.join(two, "pass2_denominators.tsv")
fields = list(rows[0])
with open(out, "w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
print("WARNING: Pass-2 custom references retain different transcript sets per sample; "
      "per-sample TPM denominators differ and are not directly cross-sample comparable. "
      "Use NumReads or common-gene cgCPM for cross-sample comparisons. "
      f"See {out}", file=sys.stderr)
PY
  echo "[TWO-PASS] parsing genotype-matched counts and TPM"
  "$PYTHON" "$SCRIPT_DIR/parse_il_pan_quant.py" --samplesheet "$TWO_SHEET" --map "$MAP" \
    --out-dir "$TWO_DIR" --allow-missing-transcripts --parent-a "$PARENT_A" --parent-b "$PARENT_B" \
    ${PARSE_ARGS[@]+"${PARSE_ARGS[@]}"}
fi
echo "[DONE] results in $OUT_DIR"
