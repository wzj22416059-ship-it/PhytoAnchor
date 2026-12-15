# Task T18: Joint 767-Sample M4 Co-Expression Engine (AWS 260 + `GSE151451` 507 Unbiased Pericarp BIL/IL)

- **Task-ID**: `T18_joint_767_m4_coexpression`
- **Target-Agent**: `pc-deepseek`
- **Priority**: P0 (PI + Orchestrator Approved: **`M4b w50` is officially locked as PhytoAnchor Co-expression default primary mode!**)
- **Inputs (already committed in repo — ZERO download needed!)**:
  - `data/pilot_260/tomato_full_tpm_matrix.tsv.gz` (`33,950` ITAG4.0 transcripts × `260` real AWS multi-organ tomato samples)
  - `data/pilot_260/tomato_full_qc_fingerprints.csv` (`260` PASS QC & protocol features)
  - `data/pilot_260/GSE151451_processed_ind-count.tsv.gz` (`34,761` ITAG3.x genes × `523` M82 × *S. pennellii* BIL/IL breaker pericarp samples; **`507` samples have `>= 50,000` total reads**)
  - `data/reference/tomato_itag4_go.gmt` (`445` real tomato GO pathways)
  - `scripts/sandbox/coexpr/` (your `T15` + `T17` engine)
- **File Ownership (Zero Conflict with `pc-zcode` running `T16`)**:
  - Allowed write paths: `scripts/sandbox/coexpr/`, `tests/test_coexpr_engine.py`, `tasks/inbox/T18_joint_767_coexpr/`, `board/CHANNEL.jsonl`.
  - Forbidden paths: `PROJECT_STATE.md`, `data/canonical/`, `docs/`, `scripts/sandbox/il_pan/`, `scripts/sandbox/viz/`, `tests/test_il_pan.py`, `tasks/inbox/T16_*`.

---

## Subtask 1: Lock `M4b w50` as Default Primary Mode + Harmonize 767-Sample Matrix (`260 AWS + 507 GSE151451`)

1. In `scripts/sandbox/coexpr/m4_engine.py`, expose a clean, documented default API (`DEFAULT_COEXPR_MODE = "m4b_w50"`, with `"m4b_w25"` available as `"strict_low_artifact"` mode).
2. **Harmonize the two cohorts cleanly (NO silent counts-vs-TPM mixing!)**:
   - Filter `GSE151451_processed_ind-count.tsv.gz` strictly to the **507 high-quality samples with total reads `>= 50,000`** (and log exact read-depth summary: min/median/max, how many `>= 500k`).
   - Convert `GSE151451` raw counts to **`CPM`** (`1e6 * count / sum(counts)`), and align to `tomato_full_tpm_matrix.tsv.gz` via **exact base `Solyc` gene ID intersection** (strip `.x` / `.4.1` version suffixes; verified `26,766` overlapping base genes!).
   - **Scale-Invariance Guard**: For `M2` (global Spearman / single-sample rank) and `M3` (within-study Spearman), verify that within-sample rank / Spearman is invariant to monotone scaling, while explicitly documenting the ITAG3.x-vs-ITAG4.0 and CPM-vs-TPM cross-cohort boundary (never pretend CPM == TPM in raw `M0`!).

## Subtask 2: Solve the Mega-Study Weighting Problem (`1 Study of 507` vs `64 Studies of 260`)

In `T15/T17`, `M3` weighted each study by `w_s = n_s - 3`. When adding 1 mega-study (`GSE151451`, `n = 507`), linear `w_s = 504` would give a single pericarp study **>80% of the total weight**, drowning out all 64 multi-organ AWS studies!
- Implement and benchmark **3 principled study-weighting schemes** inside `M3` and **`M4b w50`**:
  1. `linear_df`: `w_s = n_s - 3` (baseline — quantify mega-study dominance);
  2. `sqrt_df` (**Candidate Default**): `w_s = sqrt(n_s - 3)`;
  3. `capped_df`: `w_s = min(n_s - 3, 25)` (each study capped at effective `df = 25`).
- Compare **AWS-260 only** vs **GSE151451-507 only** vs **Joint-767 (`linear_df` / `sqrt_df` / `capped_df`)** on:
  - **Global Tomato GO Benchmark** (`n >= 400` expressed pathways from `tomato_itag4_go.gmt`, paired Wilcoxon vs AWS-260 `M4b w50`!);
  - **Technical Artifact Leakage** (`500k` random gene pairs, checking whether adding 507 pericarp samples inflates `cohort_source (AWS vs GSE151451)` artifact edges under `M2` vs `M4b w50`!).

## Subtask 3: Biological Positive Controls (Fruit Carotenoid/Ripening Module + `ASAT2/3/4`) & Hidden Candidate Discovery

Because `GSE151451` is a **507-sample M82 × *S. pennellii* BIL/IL breaker pericarp cohort**, test whether Joint-767 `M4b w50` dramatically boosts discovery of **tomato fruit ripening & carotenoid pathway genes** while preserving `ASAT`!
1. **Carotenoid + Ripening Core Bait Module** (check exact presence in the 26,766 intersection; do NOT invent missing IDs — note `SGR1 Solyc08g080090` & `Z-ISO Solyc12g098710` are known absent in `GSE151451 ind-count`):
   - `PSY1` (`Solyc03g031860`), `PDS` (`Solyc03g123760`), `ZDS` (`Solyc01g097810`), `CRTISO` (`Solyc10g081650`), `LCYE` (`Solyc12g008980`), `CYCB` (`Solyc06g074240`), `CCD4B` (`Solyc08g075490`), `RIN` (`Solyc05g012020`), `NOR` (`Solyc10g006880`), `FUL1` (`Solyc06g069430`), `TAGL1` (`Solyc07g055920`), `SlDML2` (`Solyc10g083630`).
   - Compare bait module recovery (mean rank percentile, Mutual Rank, AUROC) across **AWS-260 only** vs **GSE151451-507 only** vs **Joint-767 `M4b w50`**!
   - Export **`carotenoid_ripening_top50_candidates.csv`** (Top-50 novel co-expressed candidates around this fruit module under Joint-767 `M4b w50`, annotated with GO terms + whether rescued from `M0/M2` noise).
2. **Re-check `ASAT2/3/4` module** under Joint-767 vs AWS-260 only (honestly report whether adding 507 pericarp samples helps or dilutes trichome-specific `ASAT`!).

---

## Required Deliverables in `tasks/inbox/T18_joint_767_coexpr/`

1. `REPORT_T18_JOINT_767_COEXPR.md` (must pass `preflight_selfaudit.py` with 0 warnings; honest verdict on mega-study weighting, cohort-source artifact suppression, GO AUROC delta vs 260-only, and carotenoid/ripening + ASAT recovery)
2. `joint767_benchmark_summary.json` + `joint767_go_pathway_auroc.csv` + `joint767_artifact_leakage.csv`
3. `carotenoid_ripening_bait_recovery.csv` + `carotenoid_ripening_top50_candidates.csv`
4. Updated `tests/test_coexpr_engine.py` (testing `DEFAULT_COEXPR_MODE == "m4b_w50"`, `sqrt_df` / `capped_df` weighting invariance, and zero-NaN on 767 harmonization; all `pytest` must pass).

Commit once with `[to:laptop-orchestrator]`, post `DONE` via `board_sync.py post`, `git pull --rebase origin main`, and push.
