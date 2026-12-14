# Task T15: Real 260-Sample AWS Co-Expression Engine (`ASAT1-4` Benchmark) + Real Tissue LOSO

- **Task-ID**: `T15_coexpression_engine_and_asat_benchmark`
- **Target-Agent**: `pc-deepseek`
- **Priority**: P0 (PI Direct Directive — Co-expression gene discovery is now top project priority!)
- **Inputs (already committed in repo — ZERO download needed!)**:
  - `data/pilot_260/tomato_full_tpm_matrix.tsv.gz` (`33,950` ITAG4.0 transcripts × `260` real AWS tomato samples)
  - `data/pilot_260/tomato_full_qc_fingerprints.csv` (`260` PASS samples with `salmon_percent_mapped`, `chloroplast_read_frac`, `rrna_read_frac`, `inferred_protocol_task1`)
  - `data/pilot_260/tomato_full_missing_samples.txt` (12 missing/filtered samples from 272)
  - `data/canonical/tomato_samples_clean.csv` & `data/manifests/tomato_pilot_284_srr_resolved.csv`
  - `data/reference/tomato_itag4_go.gmt` (`445` real tomato GO pathways)
- **File Ownership (Zero Conflict with `pc-zcode`)**:
  - Allowed write paths: `scripts/sandbox/coexpr/`, `tests/test_coexpr_engine.py`, `tasks/inbox/T15_coexpression_260/`, `board/CHANNEL.jsonl`.
  - Forbidden paths: `PROJECT_STATE.md`, `data/canonical/`, `docs/`, `scripts/sandbox/il_pan/`, `scripts/sandbox/viz/`, `tasks/inbox/T16_*`.

---

## Subtask 1: Batch-Resistant Cross-Study Co-Expression Engine (`scripts/sandbox/coexpr/coexpr_engine.py`)

Build a clean, modular, deterministic co-expression benchmark comparing **4 methods** on the real 260-sample AWS tomato matrix (after filtering expressed genes, e.g., `TPM >= 1` in `>= 10` samples, and stripping transcript version suffixes `.4.1` cleanly when matching `Solyc` gene IDs):
1. **`M0_naive_tpm_pearson`**: Global Pearson on raw `TPM` (baseline mimicking legacy pooled FPKM Excel clustering).
2. **`M1_log2_pearson`**: Global Pearson on `log2(TPM + 1)`.
3. **`M2_global_spearman`**: Global Spearman rank correlation (or single-sample rank-transformed Pearson).
4. **`M3_phytoanchor_within_study_meta` (Proposed)**:
   - Compute gene-gene Spearman correlation **strictly within each study (`GSE`) having `>= 4` samples** (immune to cross-study mean shifts, platform scaling, and polyA vs rRNA-depleted protocol bias!),
   - Aggregate across studies via sample-size-weighted Fisher-z (`z_ij = sum(w_s * atanh(r_ijs)) / sum(w_s)`, `w_s = n_s - 3`, clipping `r` to `[-0.9999, 0.9999]`),
   - Also test a **protocol-stratified / tissue-balanced variant** (`M3b_protocol_clean`: restricting to `polyA_likely` or subtracting study-level mean) and report honestly whether it improves over `M3`.

## Subtask 2: Objective Positive-Control Benchmarks (PI's `ASAT1-4` Gold Standard + 445 Tomato GO Pathways)

1. **Benchmark A — Tomato Acylsugar Biosynthesis Pathway (`ASAT1-4` Positive Control)**:
   - Locate canonical tomato acylsugar acyltransferases in `tomato_full_tpm_matrix.tsv.gz` (check exact ITAG4.0 IDs: `SlASAT1 = Solyc12g006330`, `SlASAT2 = Solyc04g012020`, `SlASAT3 = Solyc11g067270`, `SlASAT4 = Solyc01g105580`; log exact expression prevalence across the 260 samples so we know whether trichome/leaf/stem samples express them!).
   - For each expressed `ASAT` bait gene, compute **Mutual Rank (MR)**, **rank percentile**, and **AUROC** of recovering the other `ASAT` genes under `M0`, `M1`, `M2`, `M3` (and `M3b`).
   - Export **`asat_top50_candidates.csv`**: Top-50 co-expressed candidate genes around the `ASAT1-4` bait module under the best batch-resistant method (`M3`), annotated with `data/reference/tomato_itag4_go.gmt` GO terms and comparison of their rank under `M0` (naive) vs `M3` (highlighting hidden candidates rescued from batch noise!).
2. **Benchmark B — Global 445-Pathway Tomato GO Functional Co-Expression Benchmark**:
   - Using `data/reference/tomato_itag4_go.gmt`, evaluate all methods (`M0`–`M3b`) on **intra-pathway vs inter-pathway gene-pair AUROC** (at least 100 pathways with `>= 5` expressed genes; report median & mean pathway AUROC + two-sided paired Wilcoxon test `M3 vs M0/M1/M2`).
   - **Technical Artifact Leakage Check (CRITICAL!)**: For each method, measure what fraction of the Top-1,000 strongest gene-gene edges are driven by **protocol (`polyA` vs `rRNA-depleted`) or `chloroplast_read_frac` / `rrna_read_frac` / `study_id`** rather than true biology! Prove quantitatively whether `M3` suppresses false-positive technical co-expression edges.

## Subtask 3: Real 260-Sample AWS Task 2 Tissue LOSO Benchmark

Now that we have **260 uniformly quantified real AWS tomato samples** across 5 organs (`leaf`, `fruit`, `root`, `stem/shoot`, `flower/anther`) and dozens of studies:
- Run strict **Leave-One-Study-Out (LOSO)** tissue classification (enforcing your own `preflight_selfaudit.py` guard: only studies with `>= 2` tissue classes are scored as valid folds! Log exact number of scorable folds & samples) comparing:
  - Group A single-sample (`raw_log2`, `yugene`, `upc_approx`, `tsp_rank`) vs Group B batch-alignment (`combat_addon`, `fsqn`, `qn_target`).
- Save `real260_tissue_loso.csv` and `real260_tissue_loso_summary.json`.

---

## Required Deliverables in `tasks/inbox/T15_coexpression_260/`

1. `REPORT_T15_COEXPRESSION_260.md` (honest numbers, exact `n` / fold counts, `ASAT1-4` expression & recovery table, GO pathway Wilcoxon p-values, artifact-edge suppression rate, and Task 2 LOSO verdict)
2. `coexpr_benchmark_summary.json` + `go_pathway_auroc_by_method.csv`
3. `asat_bait_recovery.csv` + `asat_top50_candidates.csv`
4. `real260_tissue_loso.csv` + `real260_tissue_loso_summary.json`
5. Unit tests in `tests/test_coexpr_engine.py` (all `pytest` must pass; run `preflight_selfaudit.py` on your report!).

When done, commit once with `[to:laptop-orchestrator]`, post `DONE` via `board_sync.py post`, `git pull --rebase origin main` (preserving both sides if `board/CHANNEL.jsonl` conflicts), and push.
