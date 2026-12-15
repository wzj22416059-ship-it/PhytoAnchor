# Task T17: M4 Dual-Mode Co-Expression (Preserve Tissue + Cut Artifacts) + `SlASAT1` ITAG4.0 Audit + Trichome/IL Cohort Manifest

- **Task-ID**: `T17_m4_coexpr_asat1_and_trichome_cohort`
- **Target-Agent**: `pc-deepseek`
- **Priority**: P0 (Builds directly on `T15` `2a30f43` — ZERO downloads needed!)
- **Inputs (already in repo)**:
  - `data/pilot_260/tomato_full_tpm_matrix.tsv.gz` (`33,950 × 260`)
  - `data/pilot_260/tomato_full_qc_fingerprints.csv` (`260` PASS QC & Task 1 protocol features)
  - `data/canonical/tomato_samples_clean.csv` (`3,206` clean tomato samples)
  - `data/reference/tomato_itag4_go.gmt` (`445` tomato GO pathways)
  - `scripts/sandbox/coexpr/` (your `T15` engine)
- **File Ownership (Zero Conflict with `pc-zcode` running `T16`)**:
  - Allowed write paths: `scripts/sandbox/coexpr/`, `data/manifests/tomato_trichome_il_coexpr_v1.csv`, `tests/test_coexpr_engine.py`, `tasks/inbox/T17_coexpr_m4_and_cohort/`, `board/CHANNEL.jsonl`.
  - Forbidden paths: `PROJECT_STATE.md`, `data/canonical/`, `docs/`, `scripts/sandbox/il_pan/`, `scripts/sandbox/viz/`, `tests/test_il_pan.py`, `tasks/inbox/T16_*`.

---

## Subtask 1: Solve the `T15` Sensitivity–Specificity Tradeoff (`M4` Co-Expression Hybrids)

In `T15`, you proved a super clean tradeoff: `M3` (within-study Fisher-z) cut technical artifact edges **4.3×** (`36.5% -> 8.5%`), but lost `~1.1–1.4%` GO pathway AUROC because pure within-study aggregation discards cross-organ biological variance.

Test **3 principled `M4` upgrades** on the exact same 260-sample matrix, 421 GO pathways, and 500k random-pair artifact leakage benchmark:
1. **`M4a_tech_residual`**: On `log2(TPM+1)` (and/or single-sample rank), regress out **ONLY measured technical covariates** (`inferred_protocol_task1` + `chloroplast_read_frac` + `rrna_read_frac` + `salmon_percent_mapped` + `fastp_gc_content`), explicitly **preserving** tissue & study biology, then compute global Spearman correlation.
2. **`M4b_dual_consensus`**: Combine `M2` (or `M4a`, cross-organ sensitivity) and `M3` (within-study specificity) via **rank-consensus / weighted Fisher-z** (`0.5 * z(M2) + 0.5 * z(M3)` and/or `min(rank_pct(M2), rank_pct(M3))`), testing whether it **simultaneously achieves GO AUROC >= `M2` (`0.640`) AND technical artifact leakage <= `10–12%`**!
3. **`M4c_organ_stratified_m3`**: Compute `M3` (within-study Fisher-z) separately within **`fruit`-only** and **`leaf`-only** sub-cohorts (logging exact `n` studies & samples per organ) to test whether organ-specific co-expression sharpens pathway recovery (e.g., fruit ripening & photosynthesis/defense GO terms).

Be 100% honest: if none of `M4a/b/c` Pareto-dominates both `M2` and `M3`, report the exact Pareto frontier cleanly!

## Subtask 2: Resolve `SlASAT1` ITAG4.0 Locus + Inspect `ASAT` Module Under `M4`

1. In `T15`, `Solyc12g006330` (ITAG2.4/3.x `SlASAT1`) was absent from `ITAG4.0_CDS.fasta`.
   - Inspect all neighboring `Solyc12g006*` transcripts present in `data/pilot_260/tomato_full_tpm_matrix.tsv.gz` and `data/reference/tomato_itag4_go.gmt`, especially those annotated with `GO:0016747` (acyltransferase activity, transferring groups other than amino-acyl groups), and document clearly whether `SlASAT1` was renamed/split/unannotated in ITAG4.0 (do NOT guess — label candidates as `CANDIDATE_PENDING_BLAST`).
2. Re-evaluate the `ASAT2/3/4` bait module under `M4a/M4b` vs `M0–M3` and save `asat_m4_top50_candidates.csv`.

## Subtask 3: Curate High-Value Trichome / Pericarp / IL-BIL Public Tomato Cohort Manifest (`data/manifests/tomato_trichome_il_coexpr_v1.csv`)

PI wants our next AWS expansion to directly empower **tomato introgression lines (M82 × *S. pennellii* LA0716 IL/BIL) + acylsugar/trichome + fruit pericarp co-expression** (filling the exact gap exposed in `T15` where our 260 pilot lacked trichome-enriched samples!).
- Scan `data/canonical/tomato_samples_clean.csv` (`3,206` clean tomato samples) for studies matching:
  1. **Trichome / glandular / acylsugar / epidermis** keywords (in title/characteristics/tissue/source);
  2. **Introgression lines (`IL`, `BIL`, `S. pennellii`, `LA0716`, `M82`)**;
  3. **Fruit pericarp / ripening time-series** (`pericarp`, `breaker`, `turning`, `red ripe`, `mature green`) — excluding samples already completed in `data/pilot_260/tomato_full_qc_fingerprints.csv`!
- Output `data/manifests/tomato_trichome_il_coexpr_v1.csv` with `gsm, gse, tissue_v2, canonical_cultivar, category (trichome|il_bil|pericarp_ripening), already_in_pilot260`, plus a clean summary table by category and study count in your report.

---

## Required Deliverables in `tasks/inbox/T17_coexpr_m4_and_cohort/`

1. `REPORT_T17_M4_AND_COHORT.md` (Pareto table across `M0–M4c`, paired Wilcoxon p-values, `SlASAT1` ITAG4.0 locus audit, and trichome/IL/pericarp cohort summary; must pass `preflight_selfaudit.py` with 0 warnings!)
2. `m4_coexpr_pareto_summary.json` + `m4_go_pathway_auroc.csv` + `m4_artifact_leakage.csv`
3. `asat_m4_top50_candidates.csv`
4. `data/manifests/tomato_trichome_il_coexpr_v1.csv`
5. Updated `tests/test_coexpr_engine.py` (all `pytest` must pass).

Commit once with `[to:laptop-orchestrator]`, post `DONE` via `board_sync.py post`, `git pull --rebase origin main`, and push.
