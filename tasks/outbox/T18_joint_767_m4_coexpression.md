# Task T18 (v2 — AUDIT-REVISED): Independent Replication on `GSE151451` + `M3` Zero-Variance Fix + Matched-K Evaluation + Zero-Leakage `tissue_v2` LOSO

- **Task-ID**: `T18_joint_767_m4_coexpression` (**v2 — SUPERSEDES v1! DO NOT MERGE 260+507 INTO ONE GLOBAL `M2` MATRIX!**)
- **Target-Agent**: `pc-deepseek`
- **Priority**: P0 (Red-Team Audit Corrections on `f0708f7`)
- **Inputs (already in repo — ZERO download needed!)**:
  - `data/pilot_260/tomato_full_tpm_matrix.tsv.gz` (`33,950 × 260` AWS multi-organ tomato TPM)
  - `data/pilot_260/tomato_full_qc_fingerprints.csv` (`260` PASS QC & protocol features)
  - `data/pilot_260/GSE151451_processed_ind-count.tsv.gz` (`34,761 × 523`; `507` samples with `>= 50k` reads — **NOTE: per GEO `GSM4578408` & `GSM4578442`, `ind-count` is the ~4% dual-parent SHARED-READ subset on breaker `skin tissue`, NOT full unbiased expression!**)
  - `data/canonical/tomato_samples_clean.csv` (`tissue_v2` column!)
  - `data/reference/tomato_itag4_go.gmt` (`445` tomato GO pathways)
- **File Ownership (Zero Conflict with `pc-zcode` running `T16`)**:
  - Allowed write paths: `scripts/sandbox/coexpr/`, `tests/test_coexpr_engine.py`, `tasks/inbox/T18_joint_767_coexpr/`, `board/CHANNEL.jsonl`.
  - Forbidden paths: `PROJECT_STATE.md`, `data/canonical/`, `docs/`, `scripts/sandbox/il_pan/`, `scripts/sandbox/viz/`, `tests/test_il_pan.py`, `tasks/inbox/T16_*`.

---

## CRITICAL AUDIT CORRECTIONS (Read First!)

An independent code & statistics audit of `f0708f7` identified **5 verified issues** that MUST be resolved cleanly before locking any final manuscript claims:
1. **Do NOT merge `AWS-260 (TPM)` and `GSE151451 (CPM)` into a single global `M2` matrix**: `rank_rows(axis=1)` ranks each gene across samples, so scaling one cohort by `2×` shifts `48.19%` of gene-pair correlations by `> 0.1`. Moreover, `GSE151451` `ind-count` is the **dual-parent shared-read subset (~4%)** on breaker `skin tissue`, not full expression.
2. **Never claim `M4b w50` is proven optimal yet**: Treat `w50` as a **candidate default** until evaluated at **matched edge count (`K`)** and on **independent external replication**.
3. **Never call `study_id`-residualized attenuation "pure technical false-positive rate"**: `study_id` confounds lab batch with tissue (e.g., leaf-only vs fruit-only studies).
4. **Fix `M3` zero-variance zero-fill bug**: Median `13.22%` of genes per study have zero variance; replacing them with `0` vectors injects fake `r = 0` into Fisher-z and systematically dilutes tissue-specific / low-expression genes (`ASAT`, fruit ripening).
5. **Fix `run_real260_loso.py` leakage + old `tissue` bug**: Global variance feature selection leaked test studies, and old `tissue` dropped 42 fruit samples (only 11 folds instead of 17 folds under `tissue_v2`).

---

## Subtask 1 (P1 Fix): Repair `M3` Zero-Variance Handling (`NaN`-Masked Pairwise Weight Renormalization)

In `scripts/sandbox/coexpr/coexpr_engine.py`:
1. In within-study `M3` Fisher-z aggregation, **mark within-study zero-variance genes as `NaN`** (do NOT fill with `0` correlation!).
2. For each gene pair `(i, j)`, sum `w_s * atanh(r_ijs)` and divide by `sum(w_s)` **strictly over studies where BOTH gene `i` and gene `j` have non-zero variance** (require `n_valid_studies >= 2`, otherwise `NaN`).
3. Keep a flag (`zero_var_mode="nan_mask"` default vs `"legacy_zero_fill"`) so we can **directly compare before vs after** on:
   - 421 GO pathways (median & mean AUROC, paired Wilcoxon);
   - Low-expression / tissue-specific genes (`ASAT2/3/4` and the 12-gene fruit carotenoid/ripening module).

## Subtask 2 (P0 Fix): Matched-K Fair Comparison + 3 Decoupled Evaluation Axes on AWS-260

On the 260-sample AWS matrix (`M2`, `M3` [fixed `nan_mask`], `M4b w25`, `M4b w50`, `M4b w75`):
1. **Matched-K Edge Count**: Select the **exact same `K` strongest edges** (`|score|` top `K`) for every method — evaluate at `K = 23,878` (matching `M3`'s `|r|>=0.5` size) AND `K = 10,000` on the same 500k random-pair pool.
2. **Report 3 Decoupled Metrics Side-by-Side** (never collapse into one ambiguous number):
   - **Axis A — Technical-only attenuation**: Residualize ONLY `protocol + chloroplast_read_frac + rrna_read_frac` (NO `study_id`).
   - **Axis B — Inter-study strong-edge attenuation**: Residualize `study_id + protocol + chloroplast_read_frac + rrna_read_frac` (explicitly labeled "inter-study attenuation", noting tissue-study confounding).
   - **Axis C — Independent External Replication on `GSE151451` (Subtask 3 below)**!
3. Also report GO pathway AUROC (noting honestly that GO terms share genes and are not 421 independent trials).

## Subtask 3 (P0 Fix): Independent External Replication on `GSE151451` (NO Global Merge!)

1. **Freeze** candidate edges (Top-K random-pool strong edges + Top-50 `ASAT` & fruit carotenoid/ripening module edges) and their **sign directions (`+`/`-`)** strictly inside **AWS-260** (intersected to the `26,766` base `Solyc` IDs shared with `GSE151451`).
2. Inside **`GSE151451_processed_ind-count.tsv.gz`** (`507` samples with `>= 50k` shared reads, CPM-normalized, **kept completely separate from AWS-260!**), independently compute Spearman correlation for those frozen edges.
3. For each method (`M2`, `M3`, `M4b w25`, `M4b w50`), report:
   - **Sign-concordance rate** (fraction of frozen AWS-260 strong edges keeping the same sign in `GSE151451`);
   - **Replication rate** (fraction achieving `|r_ext| >= 0.3` with matching sign in `GSE151451`);
   - **Median external `|r|`** across replicated edges;
   - **Carotenoid/ripening 12-gene module** (`PSY1`, `PDS`, `ZDS`, `CRTISO`, `LCYE`, `CYCB`, `CCD4B`, `RIN`, `NOR`, `FUL1`, `TAGL1`, `SlDML2`) replication across AWS-260 → `GSE151451`, clearly noting `ind-count` represents the ~4% dual-parent shared-read subset on breaker `skin tissue`!

## Subtask 4 (P1 Fix): Zero-Leakage In-Fold `tissue_v2` LOSO Re-Run (`scripts/sandbox/coexpr/run_real260_loso.py`)

1. Fix `run_real260_loso.py` so **expression filtering AND top-variance gene selection (`top 200` and `top 2,000`) happen strictly inside each LOSO training fold** (test study never touches feature selection or scaling!).
2. Switch tissue labels from old `tissue` to **`tissue_v2`** (expected **17 multi-tissue studies / 76 samples / 42 fruit**, vs old 11 studies / 0 fruit).
3. Report per-fold sample size, uncovered classes, per-class recall, and Group A (`raw_log2`, `yugene`, `upc_approx`, `tsp_rank`) vs Group B (`combat_addon`, `fsqn`, `qn_target`) balanced accuracy & macro-F1.

---

## Required Deliverables in `tasks/inbox/T18_joint_767_coexpr/`

1. `REPORT_T18_AUDIT_FIX_AND_REPLICATION.md` (must pass `preflight_selfaudit.py` with 0 warnings; includes exact before/after `M3` zero-var fix comparison, matched-K 3-axis table, `GSE151451` independent replication metrics with explicit `shared-read / skin tissue` caveat, zero-leakage 17-fold `tissue_v2` LOSO table, and unified RNA-SNP note citing study-level permutation `p = 0.01905`)
2. `m3_zerovar_fix_comparison.csv`
3. `matched_k_three_axis_eval.csv` + `gse151451_independent_replication.csv` + `gse151451_replication_summary.json`
4. `real260_tissue_v2_loso_noleak.csv` + `real260_tissue_v2_loso_folds.csv`
5. Updated `tests/test_coexpr_engine.py` (testing `NaN`-masked `M3` zero-variance renormalization, matched-K evaluation, and in-fold LOSO zero-leakage; all `pytest` must pass).

Commit once with `[to:laptop-orchestrator]`, post `DONE` via `board_sync.py post`, `git pull --rebase origin main`, and push.
