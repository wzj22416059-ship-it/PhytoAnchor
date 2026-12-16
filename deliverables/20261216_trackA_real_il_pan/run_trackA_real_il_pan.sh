#!/usr/bin/env bash
set -euo pipefail

export PATH="/home/hp/miniconda3/envs/lcye/bin:$HOME/tools/minimap2-2.31_x64-linux:$PATH"
THREADS="${THREADS:-8}"

REPO="/mnt/d/Gemini Workspace/phytoanchor"
GENEMAP="/mnt/d/DSH Desktop/会话-Google AI Studio APP/genemap"
READS="/mnt/d/DSH Desktop/会话-Google AI Studio APP/solpan_bundle/pilot/reads"
WORK="/tmp/phyto_trackA_il_pan"
OUT_WIN="$REPO/deliverables/20261216_trackA_real_il_pan"

mkdir -p "$WORK" "$OUT_WIN/artifacts"

echo "[1/5] Preparing clean M82 & LA0716 CDS FASTAs and M82->Solyc map..."
python3 - "$GENEMAP" "$WORK" <<'PY'
import csv, pathlib, sys

genemap = pathlib.Path(sys.argv[1])
work = pathlib.Path(sys.argv[2])

def clean_fa(src, dst, meta_out):
    meta = {}
    with open(src, encoding="utf-8") as fin, open(dst, "w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith(">"):
                hdr = line[1:].strip().split()[0]
                parts = hdr.split("|")
                gid = parts[0]
                if len(parts) >= 6:
                    meta[gid] = (parts[1], int(parts[2]), int(parts[3]), parts[4], int(parts[5]))
                fout.write(f">{gid}\n")
            else:
                fout.write(line)
    with open(meta_out, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["gene_id", "chr", "start", "end", "strand", "cds_len"])
        for gid, vals in meta.items():
            w.writerow([gid, *vals])
    return len(meta)

n_m82 = clean_fa(genemap / "cds/M82T2T.cds.fa", work / "M82.cds.fa", work / "M82.meta.tsv")
n_la  = clean_fa(genemap / "cds/LA0716T2T.cds.fa", work / "LA0716.cds.fa", work / "LA0716.meta.tsv")
print(f"Cleaned CDS: M82={n_m82}, LA0716={n_la}")

# Build m82_to_solyc.tsv (prefer HIGH over MEDIUM; strip .version suffix)
best = {}
rank = {"HIGH": 2, "MEDIUM": 1}
with open(genemap / "deliver/Heinz25_to_M82T2T.id_map.tsv", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        conf = r["Confidence"].strip()
        if conf not in rank:
            continue
        m82 = r["Target_ID"].strip()
        sly = r["Source_ID"].strip().split(".")[0]
        ident = float(r["Identity_pct"] or 0.0)
        cand = (rank[conf], ident, sly)
        if m82 not in best or cand > best[m82]:
            best[m82] = cand

with open(work / "m82_to_solyc.tsv", "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["m82_id", "sly_id"])
    for m82, (_, _, sly) in sorted(best.items()):
        w.writerow([m82, sly])
print(f"Mapped M82->Solyc (HIGH/MEDIUM): {len(best)}")
PY

echo "[2/5] Running reciprocal minimap2 (M82 <-> LA0716 CDS) for 1:1 RBH orthologs..."
if [ ! -s "$WORK/m82_to_la.paf" ]; then
  minimap2 -k 11 -w 5 -n 2 -m 20 -t "$THREADS" "$WORK/LA0716.cds.fa" "$WORK/M82.cds.fa" > "$WORK/m82_to_la.paf" 2>"$WORK/mm2_fwd.log"
fi
if [ ! -s "$WORK/la_to_m82.paf" ]; then
  minimap2 -k 11 -w 5 -n 2 -m 20 -t "$THREADS" "$WORK/M82.cds.fa" "$WORK/LA0716.cds.fa" > "$WORK/la_to_m82.paf" 2>"$WORK/mm2_rev.log"
fi

python3 - "$WORK" <<'PY'
import csv, pathlib, sys

work = pathlib.Path(sys.argv[1])
m82_meta = {}
with open(work / "M82.meta.tsv", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        m82_meta[r["gene_id"]] = (r["chr"], int(r["start"]), int(r["end"]), int(r["cds_len"]))
la_meta = {}
with open(work / "LA0716.meta.tsv", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        la_meta[r["gene_id"]] = (r["chr"], int(r["start"]), int(r["end"]), int(r["cds_len"]))

def best_hits(paf_path):
    best = {}
    with open(paf_path, encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            q, qlen, qs, qe = p[0], int(p[1]), int(p[2]), int(p[3])
            t, tlen, ts, te = p[5], int(p[6]), int(p[7]), int(p[8])
            nmatch, alen = int(p[9]), int(p[10])
            if alen < 120:
                continue
            ident = nmatch / alen
            qcov = (qe - qs) / max(1, qlen)
            tcov = (te - ts) / max(1, tlen)
            score = nmatch * min(qcov, tcov)
            cur = best.get(q)
            if cur is None or score > cur[0]:
                best[q] = (score, t, ident, qcov, tcov, nmatch, alen)
    return best

fwd = best_hits(work / "m82_to_la.paf")
rev = best_hits(work / "la_to_m82.paf")

ortho_rows = []
n_high = n_med = 0
for m82, (sc, la, ident, qcov, tcov, nmatch, alen) in sorted(fwd.items()):
    r_hit = rev.get(la)
    if not r_hit or r_hit[1] != m82:
        continue
    if m82 not in m82_meta or la not in la_meta:
        continue
    m_chr, m_st, m_en, _ = m82_meta[m82]
    l_chr, _, _, _ = la_meta[la]
    cov = min(qcov, tcov)
    if ident >= 0.85 and cov >= 0.70 and m_chr == l_chr:
        tier = "HIGH"
        n_high += 1
    elif ident >= 0.75 and cov >= 0.55:
        tier = "MEDIUM"
        n_med += 1
    else:
        continue
    ortho_rows.append((m82, la, m_chr, m_st, m_en, tier))

with open(work / "m82_la0716_ortho.tsv", "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["m82_id", "la_id", "chr", "start", "end", "tier"])
    w.writerows(ortho_rows)
print(f"RBH 1:1 orthologs: total={len(ortho_rows)} (HIGH={n_high}, MEDIUM={n_med})")
PY

echo "[3/5] Building Dual-Parent Pan-Transcriptome via scripts/sandbox/il_pan/build_dual_parent_pantranscriptome.py..."
python3 "$REPO/scripts/sandbox/il_pan/build_dual_parent_pantranscriptome.py" \
  --m82-cds "$WORK/M82.cds.fa" \
  --la-cds "$WORK/LA0716.cds.fa" \
  --ortho "$WORK/m82_la0716_ortho.tsv" \
  --sly-map "$WORK/m82_to_solyc.tsv" \
  --out-dir "$WORK/pan"

cat "$WORK/pan/pantranscriptome_build_summary.json"

echo "[4/5] Running Dual-Parent Pan-Transcriptome + M82-only + LA0716-only Salmon controls on 4 real MGI IL libraries..."
cat > "$WORK/samplesheet.csv" <<CSV
sample_id,r1,r2,group,replicate
S26F2148_rep1,${READS}/S26F2148_rep1_R1.fastq.gz,${READS}/S26F2148_rep1_R2.fastq.gz,S26F2148,1
S26F2148_rep2,${READS}/S26F2148_rep2_R1.fastq.gz,${READS}/S26F2148_rep2_R2.fastq.gz,S26F2148,2
S26F2149_rep1,${READS}/S26F2149_rep1_R1.fastq.gz,${READS}/S26F2149_rep1_R2.fastq.gz,S26F2149,1
S26F2149_rep2,${READS}/S26F2149_rep2_R1.fastq.gz,${READS}/S26F2149_rep2_R2.fastq.gz,S26F2149,2
CSV

bash "$REPO/scripts/sandbox/il_pan/run_il_pan_salmon.sh" \
  --samplesheet "$WORK/samplesheet.csv" \
  --pantranscriptome "$WORK/pan/m82_la0716_pantranscriptome.fa" \
  --map "$WORK/pan/pantranscriptome_index_map.tsv" \
  --out-dir "$WORK/il_pan_out" \
  --threads "$THREADS"

# Single-parent Salmon controls (M82-only & LA0716-only)
mkdir -p "$WORK/ctrl_m82_idx" "$WORK/ctrl_la_idx" "$WORK/ctrl_m82_q" "$WORK/ctrl_la_q"
salmon index -t "$WORK/M82.cds.fa" -i "$WORK/ctrl_m82_idx" -p "$THREADS" >/dev/null 2>&1
salmon index -t "$WORK/LA0716.cds.fa" -i "$WORK/ctrl_la_idx" -p "$THREADS" >/dev/null 2>&1

for sid in S26F2148_rep1 S26F2148_rep2 S26F2149_rep1 S26F2149_rep2; do
  salmon quant -i "$WORK/ctrl_m82_idx" -l A -1 "${READS}/${sid}_R1.fastq.gz" -2 "${READS}/${sid}_R2.fastq.gz" -p "$THREADS" --validateMappings --gcBias --seqBias -o "$WORK/ctrl_m82_q/${sid}" >/dev/null 2>&1
  salmon quant -i "$WORK/ctrl_la_idx"  -l A -1 "${READS}/${sid}_R1.fastq.gz" -2 "${READS}/${sid}_R2.fastq.gz" -p "$THREADS" --validateMappings --gcBias --seqBias -o "$WORK/ctrl_la_q/${sid}"  >/dev/null 2>&1
done

echo "[5/5] Summarizing real-data comparison & copying compact artifacts to deliverables/..."
python3 - "$WORK" "$OUT_WIN/artifacts" <<'PY'
import csv, json, pathlib, shutil, sys

work = pathlib.Path(sys.argv[1])
art = pathlib.Path(sys.argv[2])
samples = ["S26F2148_rep1", "S26F2148_rep2", "S26F2149_rep1", "S26F2149_rep2"]

def map_pct(p):
    return json.loads((p / "aux_info/meta_info.json").read_text())["percent_mapped"]

def lib_type(p):
    return json.loads((p / "aux_info/meta_info.json").read_text()).get("library_types", [])

# Mapping comparison table
comp_rows = []
for s in samples:
    pan_p = work / "il_pan_out/salmon_quant" / s
    if not pan_p.exists():
        pan_p = work / "il_pan_out/quant" / s
    m82_p = work / "ctrl_m82_q" / s
    la_p  = work / "ctrl_la_q" / s
    pm, mm, lm = map_pct(pan_p), map_pct(m82_p), map_pct(la_p)
    comp_rows.append({
        "sample_id": s,
        "m82_only_map_pct": round(mm, 3),
        "la0716_only_map_pct": round(lm, 3),
        "dual_pan_map_pct": round(pm, 3),
        "gain_over_m82_pct": round(pm - mm, 3),
        "gain_over_la_pct": round(pm - lm, 3),
        "lib_type": ",".join(lib_type(pan_p)),
    })

with open(art / "mapping_comparison_3way.csv", "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(comp_rows[0].keys()))
    w.writeheader()
    w.writerows(comp_rows)

# Count expressed LA0716-only & M82-only PAV genes (TPM >= 1)
pav_counts = {s: {"la_pav_tpm1": 0, "m82_pav_tpm1": 0, "la_pav_tpm10": 0, "m82_pav_tpm10": 0} for s in samples}
with open(work / "il_pan_out/il_unified_gene_tpm.tsv", encoding="utf-8") as f:
    rdr = csv.DictReader(f, delimiter="\t")
    id_col = rdr.fieldnames[0]
    for r in rdr:
        gid = r[id_col]
        is_la = gid.startswith("PAV_LA")
        is_m82 = gid.startswith("PAV_M82")
        if not (is_la or is_m82):
            continue
        for s in samples:
            v = float(r[s])
            if is_la:
                if v >= 1.0: pav_counts[s]["la_pav_tpm1"] += 1
                if v >= 10.0: pav_counts[s]["la_pav_tpm10"] += 1
            else:
                if v >= 1.0: pav_counts[s]["m82_pav_tpm1"] += 1
                if v >= 10.0: pav_counts[s]["m82_pav_tpm10"] += 1

# Copy key outputs
for rel in [
    "pan/pantranscriptome_build_summary.json",
    "il_pan_out/il_introgression_summary.json",
    "il_pan_out/il_segments.tsv",
    "il_pan_out/il_breakpoints.bed",
    "il_pan_out/strandedness_check.jsonl",
    "il_pan_out/il_unified_gene_tpm.tsv",
    "il_pan_out/il_unified_gene_tpm_sly_indexed.tsv",
    "il_pan_out/il_allelic_ratio_by_gene.tsv",
]:
    src = work / rel
    if src.exists():
        shutil.copy2(src, art / src.name)

out_summary = {
    "mapping_comparison": comp_rows,
    "pav_expression_recovery": pav_counts,
    "build_summary": json.loads((work / "pan/pantranscriptome_build_summary.json").read_text()),
    "introgression_summary": json.loads((work / "il_pan_out/il_introgression_summary.json").read_text()),
}
(art / "trackA_real_il_pan_summary.json").write_text(json.dumps(out_summary, indent=2), encoding="utf-8")
print("=== TRACK A REAL M82xLA0716 SUMMARY ===")
print(json.dumps({"mapping": comp_rows, "pav": pav_counts}, indent=2))
print("=== SEGMENTS ===")
print((work / "il_pan_out/il_segments.tsv").read_text()[:2500])
PY
echo "TRACK_A_COMPLETE"
