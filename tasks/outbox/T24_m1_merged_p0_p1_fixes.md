# Task T24 (`M1-Fix`): Merged P0/P1 Remediation from Dual `T22` Audits (`19044` DeepSeek + `19045` Codex)

- **Task-ID**: `T24_m1_merged_p0_p1_fixes`
- **Target-Agent**: `pc-deepseek` (Builder role on `pc-20240723nbsk`)
- **Priority**: P0 (`M1` remediation prior to `tasks/verified/` promotion and Wave-2 ingestion)
- **Base Commit**: `0d6b2ad` (`origin/main`, after `git pull --rebase origin main`)
- **Allowed Write Paths**:
  - `PROJECT_STATE.md`, `README.md`, `HANDOFF_ENV_SETUP.md`, `requirements.txt`, `.gitignore`
  - `scripts/sandbox/coexpr/merge_wave2_and_run_cards.py`, `scripts/sandbox/coexpr/evidence_cards.py`, `scripts/sandbox/coexpr/study_dedup.py`, `scripts/sandbox/coexpr/build_trichome_cohort.py`
  - `scripts/sandbox/qc/preflight_selfaudit.py`, `scripts/sandbox/manuscript_tables/lint_retracted_claims.py`
  - `scripts/sandbox/il_pan/README.md`, `scripts/sandbox/il_pan/run_il_pan_salmon.sh` (usage header only)
  - `scripts/verify/run_T01_clean_audit.py`, `scripts/verify/recompute_t09b_study_permutation.py` (new)
  - Hardcoded-path cleanup ONLY in executable `scripts/` (e.g., `scripts/sandbox/wsl_minipilot/`, `scripts/sandbox/norm_bench/`)
  - `tests/` (new & updated regression tests)
  - `data/manifests/tomato_wave2_summary.json` (add explicit `excluded_external_replication_gse151451_gsms` & `eligible_resolved_gsms` fields; do NOT rename/delete rows from existing `*_resolved.csv`)
  - `tasks/inbox/T24_m1_fixes/`, `board/CHANNEL.jsonl`
- **Strictly Forbidden (Out of Scope / Zero Conflict)**:
  - **DO NOT** modify `scripts/sandbox/il_pan/parse_il_pan_quant.py` or `build_dual_parent_pantranscriptome.py` (frozen until `M0` sign-off; `Pass-2b` / `D-P1-01` / `D-P1-02` run in `T25`).
  - **DO NOT** create/edit `tasks/verified/T20*`, `T21*`, `T22*` (orchestrator/PI writes after verifying `T24`).
  - **DO NOT** touch `tasks/inbox/T01*`–`T23*` (leave `T23` to `pc-zcode` and preserve historical inbox records!).
  - **DO NOT** `git rm` already-tracked files under `deliverables/20261216_trackA_real_il_pan/` (only add `deliverables/` to `.gitignore`).
  - **DO NOT** alter `r_within_lcb90` numeric formula or `study_dedup.py` 64-study canonical IDs (add warnings/docs only).
  - **DO NOT** set `M2` comparability thresholds or touch private/unpublished data.

---

## Required Fixes (10 Items)

### Group A — P0 Blockers
1. **`T22-01` + `D-P1-08` (Wave-2 × `GSE151451` study-level leakage guard & blank-run filter)** in `scripts/sandbox/coexpr/merge_wave2_and_run_cards.py`:
   - Add `--exclude-studies` (default `GSE151451`, comma-separated) and optional `--exclude-gsms`.
   - Before pooling, resolve every sample's `gse` / study membership across **all** supplied manifests AND `clean_meta` (critical: `GSE151451` is in the Wave-2 manifest with `40` GSMs but absent from `tomato_samples_clean.csv`!). Hard-exclude any GSM belonging to an excluded study even if its GSM ID is absent from `pilot` and `clean_meta`.
   - Write `excluded_studies_ledger.tsv` (`gsm, wave, matched_study, wave2_category, line_name, reason`) and record counts in `wave2_gain_audit.json`.
   - Ensure manifest readers filter out blank/non-`SRR` `run_accession` rows (`8` in Wave-2, `12` in pilot) and log `n_blank_run_rows` / `n_resolved_gsms`.
   - Verify exact `GSE151451` resolved count in `data/manifests/tomato_wave2_trichome_pericarp_il_srr_resolved.csv` and update `data/manifests/tomato_wave2_summary.json` with additive fields (`excluded_external_replication_studies`, `excluded_external_replication_gsms`, `eligible_resolved_gsms`, `eligible_resolved_gsms_by_category`).
2. **`D-P0-01` / `T22-02` + `D-P1-05` / `T22-11` (`PROJECT_STATE.md` stale retraction & ledger status)**:
   - Update `PROJECT_STATE.md:85` (`T17` row) so `Solyc12g006820` is explicitly marked retracted (`已撤销候选；T19 序列核验 0/419 8-mer，非 SlASAT1`), keeping historical row intact.
   - Update `PROJECT_STATE.md` header timestamp and `T20` row (and add `T21` & `T22` rows) with honest status `INBOX_AUDITED_PENDING_VERIFIED` (not `DISPATCHED`, not `DONE`).

### Group B — P1 Engineering & Statistical Receipts
3. **`D-P1-03` / `T22-07` (`merge_wave2_and_run_cards.py` QC-before-dedup + raw duplicate header & QC conflict checks)**:
   - In `_read_matrix(path)`: read the raw first line (`gzip.open`/`open` + `csv.reader`) **before** `pd.read_csv`; raise `ValueError` on duplicate raw column headers (preventing pandas from silently renaming `GSM1` → `GSM1.1`).
   - In `_read_qc(path)`: check duplicate `gsm` rows before `drop_duplicates`; if duplicate rows disagree on `salmon_percent_mapped` (`> 1e-6`), raise `ValueError` rather than silent row-order-dependent `keep="first"`. (If identical, deduplicate deterministically and log warning.)
   - Fix QC vs. overlap ordering: after excluding `--exclude-studies`, run `_gate_samples` (`mapping >= min_mapped`) on **all** `pilot` columns and **all** `wave2` columns **first**, then deduplicate among QC-passing columns with pilot priority. If `pilot` fails QC while `wave2` passes, retain `wave2` and log `chosen="wave2_replacement_for_failed_pilot"` in `overlap_records` and `wave2_gain_audit.json`.
   - Add regression tests in `tests/test_wave2_merge.py` for: (a) `GSE151451` GSM absent from `pilot` & `clean_meta` excluded + logged, (b) raw duplicate header `GSM1, GSM1` raises, (c) conflicting duplicate QC rows raise & row-order invariance holds for identical duplicates, (d) overlap GSM with failing pilot + passing wave2 retains wave2.
4. **`D-P1-04` (`T09b` exact `12/630` study-level permutation script & receipt)**:
   - Add `scripts/verify/recompute_t09b_study_permutation.py` using committed `tasks/inbox/T09b_forensic_snp/t09b_r2_ibs_distance.csv` + `real_16_qc_fingerprints.csv` (and 1-NN metadata), excluding `salmon_percent_mapped < 10%` (`GSE148887`) → `n = 14`, `7` studies, `84` cross-study pairs (`12` same, `72` diff), ties = `0.5`, deterministically enumerating all `630` distinct study-level cultivar assignments preserving study sizes & cultivar multiplicities.
   - Export `tasks/inbox/T24_m1_fixes/t09b_exact_permutation_630.csv` + `t09b_exact_permutation_summary.json` and add `tests/test_t09b_permutation.py` asserting `812/864` and `12/630`.
5. **`D-P1-06` / `T22-05` + `D-P2-04` / `D-P2-05` (`preflight_selfaudit.py` + `tests/test_il_pan.py`)**:
   - In `scripts/sandbox/qc/preflight_selfaudit.py`: capture subprocess `returncode`, parse `failed` and `errors` counts, include them in `check_claim_reproducible`, and set `ok = False` whenever `returncode != 0`, `failed > 0`, or `errors > 0`. Strip Markdown inline backticks/asterisks before `RETRACTION_NEGATION_RE` so ``非 `SlASAT1` `` passes while un-negated lines fail. Extend `FOLD_HINT_RE` to recognize Chinese counts (`折|样本|例|研究|对`) and full-width `n＝`. Add unit tests in `tests/`.
   - In `tests/test_il_pan.py`: on Windows, avoid selecting `C:\Windows\system32\bash.exe` (WSL launcher that rejects `C:/...` paths); prefer Git Bash when available, or skip cleanly with an explicit message if only WSL `system32\bash.exe` exists.
6. **`D-P2-06` (`lint_retracted_claims.py` `--files` mode)**:
   - Add `--files FILE [FILE ...]` to `scripts/sandbox/manuscript_tables/lint_retracted_claims.py` (runs Gate 1 + Gate 2 without requiring `MANUSCRIPT_METHODS_RESULTS_DRAFT.md`; keep `--kit` backwards-compatible). Add `--allow-retraction-context` (reports `WARNING` instead of `FAIL` on explicit retraction lines like `已撤回 / 正式撤回 / withdrawn / retracted`). Verify via unit test.

### Group C — Safe P2 Logic & Receipt Fixes
7. **`T22-09` + `D-P2-08` + `D-P2-07` (`evidence_cards.py` & `study_dedup.py`)**:
   - Fix `evidence_cards.py:369` to `stable = np.where(np.isfinite(full) & any_drop, ~flip, np.nan)` (and verify scalar `drop1_stability` returns `NaN`/`None` when `n_drop == 0`). Add regression test.
   - Document in `evidence_cards.py` docstring that `r_within_lcb90` is a heuristic conservative lower bound (not a coverage-calibrated DL 90% CI); keep formula unchanged.
   - In `study_dedup.py`, add per-component `bridge_gsm_count` to the audit output and record warnings for single-GSM bridges or `UNASSIGNED_<gsm>` samples (keep existing 64-study canonical IDs unchanged). Add 1 regression test.
8. **`D-P2-02` / `D-P2-03` (`T01` Cramér's V `0.847` & bridge study `20 vs 21`)**:
   - Fix `cramers_v` in `scripts/verify/run_T01_clean_audit.py` to include zero-count expected cells (matching `scipy.stats.chi2_contingency` → `0.847`), add regression test.
   - Verify exact multi-tissue bridge study count (`20` vs `21` with/without `callus/cell`) in `T24` report and align `PROJECT_STATE.md:36` (explicitly state tissue-set definition).

### Group D — Privacy, Packaging & Honest Documentation
9. **`D-P2-10` + `D-P1-07` / `T22-06` + `D-P1-09`**:
   - Append `deliverables/` and `PRIVATE_DATASET_KEY.md` to `.gitignore` (do NOT `git rm` already-tracked `deliverables/20261216_trackA_real_il_pan/`).
   - Clean `requirements.txt` (remove hardcoded `D:\plantbio-venv` comment; list optional viz/fetch deps `matplotlib`, `Pillow`, `requests` and `torch` in clearly separated comments or `requirements-optional.txt`, noting missing `torch` skips 17 NN tests). Update `HANDOFF_ENV_SETUP.md` (consistent Python `3.11–3.12`, Git Bash PATH on Windows, required vs. optional binaries).
   - Replace hardcoded absolute paths (`C:\Users\Administrator`, `D:\`, `/home/hp`, `/mnt/d`) inside executable `scripts/` with CLI args / env vars / repo-relative `Path(__file__)` defaults.
10. **`T22-04` / `T22-10` / `T22-13` / `D-P2-01` / `T22-14` / `D-P3-01` / `D-P3-04` (Honest docs)**:
    - Tighten `README.md` & `PROJECT_STATE.md`: replace “无偏/消除” with “降低参考偏倚/诊断混杂与异质性”；note `Heinz` polyA `p = 0.797` is `n = 4` single-study; revise `T18` LOSO from “A 组全面胜出” to “A 组均值领先（200 特征 `0.8235` vs `0.7418`；2000 特征 `0.8235` vs `0.7908`），但 2000 特征下 B 组单方法 `combat_addon` 最高（`0.8480`）”; reconcile `175` DOI wording with `docs/verified_papers.json` (`80`) + `LIT01` proposed (`104`, union `184`); state `GSE151451` sign concordance `66.38%` vs. `|r| >= 0.3` `0.385%`; note `T14` tomato 28 pairs include within-study pairs; note `T07b` `head vs seqtk` is `n = 1` SRR (`SRR1706546`).
    - Update `scripts/sandbox/il_pan/README.md` (and `run_il_pan_salmon.sh` usage header for `--rebuild-index`) to document **actual `0dc1d9d` T21 flags & outputs** (`--homolog-links`, `--subsample-reads`, `--subsample-seed`, `--two-pass`, `--rebuild-index`, `il_unified_gene_counts*.tsv` labeled *Salmon estimated counts (`NumReads`, fractional)*, `two_pass/`), **and** explicitly document current `0dc1d9d` caveats (LA0716 `is_pav` kept in all states; mapped `M82` `is_pav` dropped in `BB`; per-sample Pass-2 TPM denominator shifts across samples).

---

## Verification & Deliverables (`tasks/inbox/T24_m1_fixes/`)
1. `REPORT_T24_M1_FIXES.md` — mapping every defect ID (`T22-01..14`, `D-P0-01`, `D-P1-03..09`, `D-P2-01..10`) to `FIXED` or `DEFERRED_TO_T25` with exact file/line + test proof.
2. `t09b_exact_permutation_630.csv` & `t09b_exact_permutation_summary.json`.
3. `metrics.json` — pytest `passed/failed/skipped/returncode`, preflight results on `README.md` & `PROJECT_STATE.md` & `REPORT_T24` (**all must be `ok: true`!**), `lint_retracted_claims.py --files --allow-retraction-context` results, `bash -n` results, and Wave-2 `GSE151451` exclusion counts.

Run full `pytest tests -q -rs` (verify under default PATH on Windows AND Git Bash!), `preflight_selfaudit.py --report` on `README.md`, `PROJECT_STATE.md`, and `REPORT_T24_M1_FIXES.md`, `lint_retracted_claims.py --files`, and `git grep` absolute-path check on `scripts/`.
Commit cleanly with `[to:laptop-orchestrator] fix(T24-M1): ...`, `git pull --rebase origin main`, push, and reply with the 4-line closing block.
