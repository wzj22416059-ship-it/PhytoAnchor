# Task T20: Evidence Card Support-Aware Ranking, GO + GSE151451 Replication Columns, Retraction Guard, and Wave-2 669-Sample Auto-Merger

- **Task-ID**: `T20_evidence_card_ranking_annotation_and_wave2_ready`
- **Target-Agent**: `pc-deepseek`
- **Priority**: P0 (Phase 3B Production Polish + Wave-2 Ready-on-Arrival)
- **Inputs (already in repo — ZERO large downloads!)**:
  - `data/pilot_260/tomato_full_tpm_matrix.tsv.gz` (`33,950 × 260`)
  - `data/pilot_260/tomato_full_qc_fingerprints.csv` (`260` PASS)
  - `data/pilot_260/GSE151451_processed_ind-count.tsv.gz` (`507` independent fruit-pericarp BIL/IL samples, ~4% dual-parent shared-read subset — strictly external replication, NEVER pooled with global M2!)
  - `data/canonical/tomato_samples_clean.csv` (`3,206` clean samples, `tissue_v2`)
  - `data/manifests/tomato_pilot_284_srr_resolved.csv` & `data/manifests/tomato_wave2_trichome_pericarp_il_srr_resolved.csv` (`409` Wave-2 resolved GSMs)
  - `data/reference/tomato_itag4_go.gmt` (`445` tomato GO pathways)
  - `scripts/sandbox/coexpr/{evidence_cards.py,query_coexpr_card.py,study_dedup.py}`
  - `scripts/sandbox/manuscript/lint_retracted_numbers.py` (or `preflight_selfaudit.py` — check repo)
- **File Ownership (Zero Conflict with Local Track A / `pc-zcode`)**:
  - Allowed write paths: `scripts/sandbox/coexpr/`, `scripts/verify/preflight_selfaudit.py` (only if adding the `Solyc12g006820 != SlASAT1` guard rule; otherwise add rule to `scripts/sandbox/coexpr/` or `tests/`), `tests/test_evidence_cards.py`, `tests/test_wave2_merge.py`, `tasks/inbox/T20_evidence_cards_v2/`, `board/CHANNEL.jsonl`.
  - Forbidden paths: `PROJECT_STATE.md`, `README.md`, `data/canonical/`, `docs/`, `scripts/sandbox/il_pan/`, `scripts/sandbox/viz/`, `deliverables/`.

---

## Context & Why T20 Matters
T19 passed independent audit (`254 passed / 11 skipped`, exact 10-shuffle invariance, and sequence-verified `SlASAT1` absence in `ITAG4.0`). Two concrete gaps remain before we put Phase 3B Evidence Cards in front of the PI and ingest incoming AWS Wave-2 (`409` trichome/pericarp/IL samples):
1. In T19 Top-50 CSVs, genes with tiny `n_valid_studies = 5` (small `N_eff`) currently outrank rock-solid `n_valid_studies = 43–44` hits (e.g., `PSY1` rank #1 has `n=5`, ahead of `Solyc09g091580` with `n=44, r=+0.883`), and rows lack GO functional context and external `GSE151451` pericarp replication support.
2. When AWS Wave-2 (`~409` new GSMs, including `34` trichome + `265` pericarp + `110` IL/BIL) lands from S3, we want a **1-command, battle-tested auto-merge & re-carding pipeline** ready to turn `260 → ~660+` samples in <60 seconds.

---

## Subtask 1 (P0): Support-Aware Evidence Tiering + GO Annotation + `GSE151451` External Replication in `evidence_cards.py`

Upgrade `scripts/sandbox/coexpr/evidence_cards.py` and `query_coexpr_card.py` (keeping full backwards compatibility with all 13 T19 tests!):
1. **Support-Aware Conservative Score & Evidence Tier**:
   - Keep raw `r_global` and `r_within` unchanged!
   - Add **`r_within_shrunk`** (support-shrunk within-study score, e.g. `sign(r_within) * |r_within| * sqrt(N_eff / (N_eff + k))` with default `k = 5.0`, plus sensitivity check at `k = 3.0, 5.0, 10.0` documented in the report) AND **`r_within_lcb90`** (conservative lower-magnitude bound from the random-effects SE `sqrt(1 / sum(w_s) + tau2 / N_eff)` on Fisher-z scale, clamped at 0 if crossing zero!).
   - Assign explicit **`evidence_tier`**:
     - `CONFLICT`: `simpson_conflict == True` (always surfaced, never buried!)
     - `GOLD`: `missing_reason == "OK"` AND `sign_stable_drop1 == True` AND `N_eff >= 10` AND `|r_within| >= 0.40` AND `r_within_lcb90 >= 0.25`
     - `SILVER`: `missing_reason == "OK"` AND `sign_stable_drop1 == True` AND `N_eff >= 5` AND `|r_within| >= 0.35`
     - `BRONZE`: `missing_reason == "OK"` AND `sign_stable_drop1 == True` AND `n_valid_studies >= 5`
     - `LOW_SUPPORT`: all other valid pairs (`n_valid_studies < 5` or unstable drop-1)
   - Support `--rank-by shrunk|raw|lcb90` in `query_coexpr_card.py` (default `shrunk` so high-`N_eff` reproducible hits surface first!).
2. **GO Functional Annotation Column**:
   - Load `data/reference/tomato_itag4_go.gmt` and attach `go_n_terms`, `go_terms_preview` (top 3 GO IDs/names), and `shared_go_with_bait` (`bool` + shared term count) to every Evidence Card row.
3. **Independent `GSE151451` Fruit-Pericarp Replication Columns (External Only — NEVER pooled into M2/M3!)**:
   - Load `data/pilot_260/GSE151451_processed_ind-count.tsv.gz` (`>=50k` total count filter, `n=507` samples, log2 CPM/TPM normalized within GSE151451; explicitly note in metadata/report that it is the ~4% dual-parent shared-read fruit-pericarp subset).
   - Attach `r_gse151451_pericarp` (Spearman within GSE151451, `NaN` if either gene is zero-variance or absent) and `gse151451_sign_agree` (`True/False/NA` comparing against `r_fruit_within` if available, else `r_within`).
4. **Regenerate Curated Top-50 Evidence Cards (`--rank-by shrunk`)** for:
   - **Carotenoid / Ripening**: `LCYE (Solyc12g008980)`, `PSY1 (Solyc03g031860)`, `RIN (Solyc05g012020)` → `tasks/inbox/T20_evidence_cards_v2/lcye_psy1_rin_cards_v2.csv`
   - **Acylsugar (CLEANED — remove retracted `Solyc12g006820` from bait list!)**: `ASAT2 (Solyc04g012020)`, `ASAT3 (Solyc11g067270)`, `ASAT4 (Solyc01g105580)` → `tasks/inbox/T20_evidence_cards_v2/asat234_cards_v2.csv`
   - Also export a compact **PI-ready Gold-Tier Highlights table** (`pi_gold_highlights_v2.csv`: top 15 `GOLD` or `SILVER` + `gse151451_sign_agree==True` candidates per module, plus top 10 high-interest `CONFLICT` cross-organ pairs!).

---

## Subtask 2 (P0): Wave-2 Auto-Ingestion & 669-Sample Joint Pipeline (`scripts/sandbox/coexpr/merge_wave2_and_run_cards.py`)

Build a standalone, deterministic, resumable CLI script `merge_wave2_and_run_cards.py`:
- Inputs: `--pilot-dir data/pilot_260` + `--wave2-dir <dir containing tomato_full_tpm_matrix.tsv.gz & tomato_full_qc_fingerprints.csv>` + `--manifests data/manifests/tomato_pilot_284_srr_resolved.csv data/manifests/tomato_wave2_trichome_pericarp_il_srr_resolved.csv` + `--clean-meta data/canonical/tomato_samples_clean.csv` + `--out-dir <out>`.
- Logic:
  1. Enforces identical transcript axis & QC gate (`salmon_percent_mapped >= 10.0`), deduplicates any overlapping GSMs deterministically (preferring pilot or warning if duplicate with >1e-3 TPM diff), and writes merged `joint_tpm_matrix.tsv.gz` + `joint_qc_fingerprints.csv`.
  2. Runs `study_dedup.py` connected-component canonical study deduplication across BOTH manifests + `tomato_samples_clean.csv` so Wave-2 SuperSeries/SubSeries never split across folds.
  3. Produces a **Before-vs-After Coverage Report (`wave2_gain_audit.json`)**: counts of total GSMs, canonical studies, multi-tissue studies, trichome samples/studies, fruit/pericarp samples/studies, and `ASAT2/3/4` `n_valid_studies` & `N_eff` gain!
  4. Immediately runs `evidence_cards.py` v2 on the merged cohort.
- Validate end-to-end in `tests/test_wave2_merge.py` using a synthetic 2-wave mini-fixture (including 2 overlapping GSMs, 1 low-mapping `<10%` sample to reject, and 1 cross-wave SuperSeries overlap to merge into 1 canonical study!).

---

## Subtask 3 (P1): Add `Solyc12g006820 != SlASAT1` Guard & Update Retraction Self-Audit

- Check `scripts/verify/preflight_selfaudit.py` (or wherever retracted claims are checked): add a rule flagging any future report text that calls `Solyc12g006820` a `SlASAT1` candidate/ortholog without negation (while allowing accurate statements like "`Solyc12g006820` is NOT `SlASAT1`"). Add a unit test confirming the guard fires on false claims and passes on the corrected statement.

---

## Required Deliverables in `tasks/inbox/T20_evidence_cards_v2/`

1. `REPORT_T20_EVIDENCE_CARDS_V2.md` (must pass `preflight_selfaudit.py` with 0 problems; include `k=3,5,10` ranking sensitivity, `GOLD/SILVER/BRONZE/CONFLICT` tier counts, `GSE151451` replication summary for `LCYE/PSY1/RIN`, and Wave-2 merger dry-run verification).
2. `lcye_psy1_rin_cards_v2.csv`, `asat234_cards_v2.csv`, `pi_gold_highlights_v2.csv`.
3. `scripts/sandbox/coexpr/merge_wave2_and_run_cards.py` + updated `evidence_cards.py` / `query_coexpr_card.py`.
4. `tests/test_evidence_cards.py` (expanded) + `tests/test_wave2_merge.py` — all `pytest` must pass!

Commit once with `[to:laptop-orchestrator]`, post `DONE` via `board_sync.py post`, `git pull --rebase origin main`, and push.
