# Task T16: M82 × LA0716 Dual-Parent Pan-Transcriptome Engine + AWS 260-Sample QC/RefBias Audit & Fig 6

- **Task-ID**: `T16_il_pantranscriptome_and_coexpr_viz`
- **Target-Agent**: `pc-zcode`
- **Priority**: P0 (PI Direct Directive — Tomato Introgression Line IL/BIL pipeline + Real 260-sample AWS Audit & Publication Fig 6)
- **Inputs (already committed in repo — ZERO download needed!)**:
  - `data/pilot_260/tomato_full_qc_fingerprints.csv` (`260` real AWS PASS tomato samples)
  - `data/pilot_260/tomato_full_missing_samples.txt` (`12` missing samples)
  - `data/pilot_260/tomato_smoke_qc_fingerprints.csv`
  - `data/canonical/tomato_samples_clean.csv` & `data/manifests/tomato_pilot_284_srr_resolved.csv`
- **File Ownership (Zero Conflict with `pc-deepseek`)**:
  - Allowed write paths: `scripts/sandbox/il_pan/`, `scripts/sandbox/viz/`, `tests/test_il_pan.py`, `tasks/inbox/T16_il_pan_and_260_audit/`, `board/CHANNEL.jsonl`.
  - Forbidden paths: `PROJECT_STATE.md`, `data/canonical/`, `docs/`, `scripts/sandbox/coexpr/`, `tests/test_coexpr_engine.py`, `tasks/inbox/T15_*`.

---

## Subtask 1: M82 × LA0716 Dual-Parent Pan-Transcriptome Pipeline (`scripts/sandbox/il_pan/`)

The user's core thesis research studies **Tomato Introgression Lines (ILs & BILs: recipient *S. lycopersicum* cv. M82 T2T × donor *S. pennellii* LA0716 T2T)**. Neither single-parent reference captures true IL expression (reference bias & PAV dropout), while building per-IL temporary genomes from RNA-seq is fragile and `cactus` is too heavy.

Build a **clean, portable, zero-third-party-dependency Python 3 package** in `scripts/sandbox/il_pan/` + `run_il_pan_salmon.sh` that solves this via a **Unified Dual-Parent Pan-Transcriptome (M82 + LA0716)**:

1. **`build_dual_parent_pantranscriptome.py`**:
   - Inputs: `--m82-cds <fasta>`, `--la-cds <fasta>`, `--ortho <tsv>` (reciprocal ortholog table with `m82_id`, `la_id`, `chr`, `start`, `end`, `tier` = `HIGH`/`MEDIUM`), plus optional `--sly-map <tsv>` (`M82_T2T -> Solyc` ID bridge for PhytoAnchor co-expression!).
   - Emits:
     - `m82_la0716_pantranscriptome.fa` with deterministic tagged headers:
       - 1:1 ortholog pairs (`HIGH`/`MEDIUM`): `>OG00001|M82|<m82_id>` and `>OG00001|LA0716|<la_id>`
       - M82-only PAV genes: `>PAV_M82_0001|M82|<m82_id>`
       - LA0716-only PAV genes: `>PAV_LA_0001|LA0716|<la_id>`
     - `pantranscriptome_index_map.tsv` (mapping every transcript header to `orthogroup_id`, `parent`, `gene_id`, `sly_id`, `m82_chr`, `m82_start`, `m82_end`, `is_pav`).
   - Strict sanity checks: reject duplicate headers, verify CDS lengths `>= 90 bp`, log exact counts of 1:1 pairs vs M82 PAV vs LA0716 PAV.

2. **`parse_il_pan_quant.py`**:
   - Inputs: `--samplesheet <csv>` (explicit `sample_id,quant_sf_path,group,replicate` — **fixing SolPan v3 N-1 glob bug!**), `--map pantranscriptome_index_map.tsv`, `--out-dir <dir>`.
   - Outputs:
     - `il_unified_gene_tpm.tsv`: **Reference-bias-free unified gene expression matrix** (summing `M82 + LA0716` allele TPMs per `orthogroup_id` + keeping all M82/LA PAV genes, indexed by `orthogroup_id` + `sly_id` so it plugs straight into PhytoAnchor Co-expression!).
     - `il_allelic_ratio_by_gene.tsv`: Per-gene `la_frac = LA_reads / (M82_reads + LA_reads)` for every 1:1 ortholog with `M82_reads + LA_reads >= 10` (plus `la_reads`, `m82_reads`, `m82_chr`, `m82_start`).
     - `il_breakpoints.bed` & `il_segments.tsv`: **Deterministic 3-state segment caller (`AA` = M82 hom `la_frac <= 0.15`, `AB` = het `0.15 < la_frac < 0.85`, `BB` = LA0716 hom `la_frac >= 0.85`)** using sliding-window / Viterbi HMM over ordered expressed genes per chromosome (`min_genes >= 5` to call a segment), plus per-sample introgression summary JSON!

3. **`run_il_pan_salmon.sh`** (Linux/WSL2/HPC bash runner, LF line endings, `bash -n` verified):
   - Reads explicit `samplesheet.csv` (`sample_id,r1,r2` — supports arbitrary filenames like `S26F2148_rep1_1_URNA.R1.fq.gz`!),
   - Builds `salmon index`, runs `salmon quant -l A --validateMappings --gcBias --seqBias` (auto-detects strandedness — **fixing SolPan v3 N-2!** — and logs `lib_format_counts.json` strandedness check!), then invokes `parse_il_pan_quant.py`.

4. **`tests/test_il_pan.py`** (deterministic pytest suite):
   - Synthetic 2-chromosome M82 + LA0716 fixture containing 1:1 orthologs, M82 PAVs, LA0716 PAVs, and a simulated IL carrying a `BB` introgression block on `chr04` + an `AB` heterozygous block on `chr01`;
   - Verifies: exact PAV retention, zero double-counting in unified TPM, exact breakpoint recovery (`chr04 BB` + `chr01 AB`), and pure-M82 negative control (`0` false `BB` segments!).

---

## Subtask 2: Real 260-Sample AWS QC, Protocol & Heinz Reference-Bias Audit + Publication Fig 6

Using `data/pilot_260/tomato_full_qc_fingerprints.csv` joined with `data/canonical/tomato_samples_clean.csv` and `data/manifests/tomato_pilot_284_srr_resolved.csv`:
1. Compute and report in `REPORT_T16_IL_PAN_AND_AWS260.md` + `aws260_audit_summary.json`:
   - Completion audit (`260 / 272` PASS, exact breakdown of the `12` missing samples);
   - **Task 1 Protocol Landscape**: `polyA_likely` vs `rRNA_depleted_likely` counts, bimodal separation of `chloroplast_read_frac` and `rrna_read_frac`;
   - **First Quantitative Heinz 4.0 Reference-Bias Measurement across 260 Real Samples**: compare `salmon_percent_mapped` across `Heinz 1706`, `M82`, `Moneymaker`, `Ailsa Craig`, `Micro-Tom`, and `other/wild` (Mann-Whitney / Kruskal-Wallis test!) — directly motivating the M82×LA0716 Pan-Transcriptome!
   - **Exact AWS Scaling Arithmetic**: mean/median/p95 `wall_seconds` across the 260 samples, giving exact CPU-hour & dollar projections for `1,000` and `3,206` samples.
2. **Publication Fig 6 (`tasks/inbox/T16_il_pan_and_260_audit/fig6_aws260_qc_protocol_and_refbias.{png,pdf,svg}`)**:
   - **Strictly journal-compliant 180 mm width (`7.09 in`), minimum rendered font size `>= 6.5 pt` at 180 mm** (verified in `width_check_fig6.json`!), 300 DPI PNG + vector PDF/SVG:
     - Panel A: `chloroplast_read_frac` vs `rrna_read_frac` scatter across 260 real samples showing clear `polyA` vs `rRNA-depleted` separation;
     - Panel B: `salmon_percent_mapped` by canonical cultivar (box + jitter strip plot quantifying Heinz 4.0 reference bias across cultivars);
     - Panel C: `wall_seconds` distribution & cost/time scaling curve (`260 -> 1,000 -> 3,206` samples).

When done, run `pytest` (must be 100% green), commit once with `[to:laptop-orchestrator]`, post `DONE` via `board_sync.py post`, `git pull --rebase origin main`, and push.
