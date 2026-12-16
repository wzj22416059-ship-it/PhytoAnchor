# Task T19: Multi-GSE Study Deduplication + Structured Co-Expression Evidence Cards + `SlASAT1` Sequence Verification

- **Task-ID**: `T19_evidence_cards_gse_dedup_and_asat1`
- **Target-Agent**: `pc-deepseek`
- **Priority**: P0 (Phase 3B Official Launch — Option B Approved!)
- **Inputs (already in repo — ZERO large downloads!)**:
  - `data/pilot_260/tomato_full_tpm_matrix.tsv.gz` (`33,950 × 260`)
  - `data/pilot_260/tomato_full_qc_fingerprints.csv` (`260` PASS QC & protocol features)
  - `data/canonical/tomato_samples_clean.csv` (`3,206` clean samples, `tissue_v2`)
  - `data/manifests/tomato_pilot_284_srr_resolved.csv`
  - `data/reference/tomato_itag4_go.gmt` (`445` tomato GO pathways)
  - `scripts/sandbox/coexpr/`
- **File Ownership (Zero Conflict with `pc-zcode` / Local Track A)**:
  - Allowed write paths: `scripts/sandbox/coexpr/`, `tests/test_evidence_cards.py`, `tests/test_coexpr_engine.py`, `tasks/inbox/T19_evidence_cards/`, `board/CHANNEL.jsonl`.
  - Forbidden paths: `PROJECT_STATE.md`, `README.md`, `data/canonical/`, `docs/`, `scripts/sandbox/il_pan/`, `scripts/sandbox/viz/`, `tasks/inbox/T16_*`.

---

## Subtask 1 (P0 Engineering Fix): Canonical Study Deduplication for the 35 Multi-GSE GSMs

An independent audit found that **35 of the 260 AWS GSMs belong to multiple GSEs** (GEO SuperSeries / SubSeries overlap), causing `first`-row vs `last`-row deduplication to yield `64` vs `65` studies and risking split-fold leakage.
1. Implement `scripts/sandbox/coexpr/study_dedup.py`:
   - Inspect all 260 GSMs across `tomato_samples_clean.csv` and `tomato_pilot_284_srr_resolved.csv` and output `multi_gse_audit_260.csv` listing all 35 multi-GSE GSMs and their full GSE membership sets.
   - Build a **deterministic, row-order-invariant canonical study assignment** (group GSMs sharing overlapping GSEs via connected components or canonical SubSeries resolution so co-archived biological series NEVER split across LOSO folds!).
   - Verify with a **row-shuffling invariance test**: shuffling input metadata rows 10 times MUST produce 100% identical canonical study IDs, identical study counts, and identical `tissue_v2` LOSO / `M3` scores!
2. Re-run `run_real260_loso.py` (`tissue_v2`, zero-leakage in-fold feature selection) using the canonical study IDs and verify whether the 17-fold Group A (`BA ~0.82`) vs Group B result remains completely stable.

## Subtask 2 (P0 Method Upgrade): Structured Co-Expression Evidence Cards (`scripts/sandbox/coexpr/evidence_cards.py`)

Per the 2026-12-16 methodology review, **stop summarizing a gene pair with only a single opaque score (`w50`)**, because `M2 = +0.8` + `M3 = -0.8` cancels to `0` and hides genuine cross-tissue vs within-study biology!
Implement `evidence_cards.py` + a clean CLI (`query_coexpr_card.py --bait <SolycID> --top 50`) outputting a **Structured Evidence Card** for every candidate gene pair `(i, j)`:
1. **Correlation & Direction Decomposition**:
   - `r_global` (`M2` global Spearman across 260 samples)
   - `r_within` (`M3` `nan_mask` Fisher-z pooled within canonical studies)
   - `r_leaf_within` & `r_fruit_within` (organ-specific within-study estimates where `n_valid_studies >= 2`, else `NaN`)
   - `simpson_conflict` (`bool`: `True` when `sign(r_global) != sign(r_within)` and `min(|r_global|, |r_within|) >= 0.25`)
2. **Coverage & Dominance Diagnostics**:
   - `n_valid_studies`, `n_valid_samples`, `missing_reason` (`OK` / `INSUFFICIENT_STUDIES` / `ZERO_VAR_ALL`)
   - **Effective independent study count**:
     $$N_{\text{eff}} = \frac{\left(\sum_s w_s\right)^2}{\sum_s w_s^2}$$
     (computed strictly over valid studies for that gene pair!)
3. **Cross-Study Heterogeneity & Leave-One-Study-Out Stability**:
   - **DerSimonian-Laird random-effects heterogeneity**: $\tau^2_{ij}$ and $I^2_{ij}$ on Fisher-$z_{ijs}$ across valid studies
   - **Leave-one-study-out stability**: `r_within_min_drop1`, `r_within_max_drop1`, `sign_stable_drop1` (whether dropping any single study flips the sign of `r_within`)
4. **Technical Sensitivity Analysis (NOT called "false-positive rate")**:
   - Compare `r_global` against technical-covariate adjusted residual correlation in two nested modes:
     - `delta_r_proto_rrna`: adjusting `inferred_protocol_task1 + rrna_read_frac + salmon_percent_mapped` ONLY
     - `delta_r_plus_chloro`: additionally adjusting `chloroplast_read_frac` (kept strictly as sensitivity analysis since leaf vs fruit chloroplast differs `10.8×` biologically!)
5. **Apply & Export Evidence Cards** for:
   - **Module 1 (Carotenoid/Ripening & `LCYE` bait)**: `LCYE (Solyc12g008980)`, `PSY1 (Solyc03g031860)`, `RIN (Solyc05g012020)` → Top-50 Evidence Cards (`lcye_psy1_rin_evidence_cards.csv`);
   - **Module 2 (Acylsugar `ASAT` bait)**: `ASAT2 (Solyc04g012020)`, `ASAT3 (Solyc11g067270)`, `ASAT4 (Solyc01g105580)` + `Solyc12g006820` → Top-50 Evidence Cards (`asat_evidence_cards.csv`).

## Subtask 3 (Targeted Verification): Resolve `SlASAT1` (`Solyc12g006330`) True ITAG4.0 ID by Sequence Alignment

- Retrieve the published *Solanum lycopersicum* `SlASAT1` (`Solyc12g006330`, Fan et al. 2016 *PNAS*, UniProt/NCBI RefSeq) protein or CDS sequence (if online access is available on `pc-deepseek`; if blocked/offline, document honestly) and align against your local `ITAG4.0_cds.fasta` (e.g., `minimap2` / `tblastn` / exact translated k-mer match) to determine with **100% sequence certainty** whether `Solyc12g006820` or another ITAG4.0 gene is `SlASAT1` (or if `SlASAT1` is genuinely absent from ITAG4.0 CDS annotation!).

---

## Required Deliverables in `tasks/inbox/T19_evidence_cards/`

1. `REPORT_T19_EVIDENCE_CARDS.md` (must pass `preflight_selfaudit.py` with 0 warnings!)
2. `multi_gse_audit_260.csv` + `real260_loso_canonical_study.csv`
3. `lcye_psy1_rin_evidence_cards.csv` + `asat_evidence_cards.csv`
4. `slasat1_sequence_verification.json`
5. `tests/test_evidence_cards.py` (testing row-shuffle invariance of study dedup, exact $N_{\text{eff}} \approx 1.23$ on `[0.90] + [0.01]*10`, Simpson conflict detection on `+0.8 / -0.8`, DerSimonian-Laird $\tau^2$, and drop-1 stability; all `pytest` must pass!).

Commit once with `[to:laptop-orchestrator]`, post `DONE` via `board_sync.py post`, `git pull --rebase origin main`, and push.
