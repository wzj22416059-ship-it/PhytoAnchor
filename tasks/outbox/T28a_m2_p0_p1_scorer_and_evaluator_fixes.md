# T28a: Close All Dual-Checker P0/P1 Audit Findings in `evaluate_comparability_benchmark.py` & `score_comparability.py`

- **Assignee**: `pc-deepseek` (DSH)
- **Role**: Builder (Surgical P0/P1 Remediation + Regression Tests)
- **Prerequisite**: `git pull origin main` (includes `T26a/T26b` verified receipts and this task sheet).
- **Write Scope (Zero Conflict with T28b)**:
  - `scripts/sandbox/il_pan/evaluate_comparability_benchmark.py`
  - `scripts/sandbox/il_pan/score_comparability.py`
  - `scripts/sandbox/il_pan/configs/default_comparability_weights.json`
  - `tests/test_comparability_benchmark.py`
  - `tests/test_comparability_scorer.py`
  - `tasks/inbox/T28a_m2_p0_p1_fixes/` (`REPORT_T28a.md`, `metrics.json`, evidence)
  - **DO NOT touch** `extract_salmon_infrv.py`, `build_cross_species_orthologs.py`, `scripts/sandbox/sim/`, `BENCHMARK_PROTOCOL.md`, `tasks/verified/`, or any held-out dataset.

## Mandatory P0 Fixes (All 4 Block M2 Lock)

1. **`P0-01` — Order-Invariant Tie Handling in `AURC / E-AURC / G3` (`evaluate_comparability_benchmark.py` L260–276, L440–505, L594–639)**:
   - Replace input-order-dependent stable sort tie breaking with **exact expected tie-group prefix risk** in BOTH point estimates and every bootstrap replicate:
     - When `n_0` rows with cumulative loss `e_0` precede a tied score group of `m` rows having total loss `k`, the expected prefix risk at the `j`-th position (`j = 1..m`) inside the tie group is `(e_0 + j * (k / m)) / (n_0 + j)`.
   - Must guarantee bit-identical / float-tolerant-identical `AURC`, `E-AURC`, `ΔE-AURC`, 95% CIs, and `G3` pass/fail across arbitrary row permutations (all-tied, partially-tied, and untied inputs).

2. **`P0-02` — Single Authoritative `comparison_action` & `prediction_scope` Contract (`evaluate_comparability_benchmark.py` L67, L171–189, L511–537, L660–676; `score_comparability.py`)**:
   - `--q-direct` MUST read and preserve `sample_id, gene_id, q_direct` plus `comparison_action`, `prediction_scope`, and `reason_tags` when present (and fail fast on duplicate `(sample_id, gene_id)` keys rather than keeping the last row).
   - When `comparison_action` is supplied by the scorer, `G2` (`ABSTAIN` vs `DIRECT`) and `G4` MUST use the scorer's authoritative `comparison_action` (NEVER re-thresholding with `q_direct < 0.5` to override `ABSTAIN`/`PRESENCE_ONLY`/`GROUP_ONLY` into `DIRECT`). Only fall back to `--abstain-threshold` when `comparison_action` is absent (and log that fallback explicitly).
   - Rows with `prediction_scope == GROUP_ONLY` (or `comparison_action == GROUP_ONLY`) MUST be excluded from individual-gene `G2/G3/G4` regardless of whether input arrives via `--q-direct` or `--arms` (identical row counts across both input paths!).

3. **`P0-03` — Explicit Denominator / Missingness Accounting, All-Zero Library Penalty & `M5-OFF` Arm Isolation (`evaluate_comparability_benchmark.py` L158–227, L710–737, L830–848, L945–982)**:
   - Audit `(sample_id, gene_id)` completeness per arm; record `n_expected_rows`, `n_scored_rows`, `n_dropped_missing_q`, `n_dropped_missing_infrv` explicitly in `benchmark_gates.json` / `evaluator_metadata.json` (never silently drop rows).
   - For an all-zero library (`sum(NumReads) == 0` on `U_ref_expr`), `cgCPM_hat` is 0 for all expressed genes and MUST incur maximal severe error (`loss_cat_2x = 1`, `loss_cat_4x = 1`), NEVER `NaN -> 0` error.
   - Scope external `--q-direct` injection by `arm` (or target arm only) and assert `M5-OFF` scores are NEVER overwritten by `M5-ON` scores.

4. **`P0-04` — Unambiguous `GROUP_ONLY` Aggregation & Cross-Arm Isolation (`evaluate_comparability_benchmark.py` L748–801)**:
   - Separate member-count summation vs pre-aggregated family-total semantics cleanly (e.g. explicit `group_value_mode` or deduplicated family totals when `gene_id == orthogroup_id` vs summed member rows when `gene_id != orthogroup_id`), strictly isolated per `arm` so a perfect prediction yields `0.0` error and adding a second arm never perturbs the first arm's metrics.

## Mandatory High-Priority P1 Fixes (`score_comparability.py` & Config)

5. **Fix `PAV` Cross-Chromosome False Penalty (`score_comparability.py` L386–390, CE2)**:
   - When `is_pav == 1` or `same_chromosome` is missing/blank/NaN, do NOT treat the gene as cross-chromosome and do NOT add `REFERENCE_BIAS` penalty.
6. **Fix `_probability` Batch Contamination (`score_comparability.py` L264–270, CE4)**:
   - Remove batch-wide `/100` auto-scaling triggered by a single value `> 1.0`. Enforce strict `[0, 1]` unit validation (allowing tiny float rounding tolerance e.g. `<= 1.0005` clamped to `1.0`; fail fast on percentage-scale values `> 1.01` unless an explicit `--percent-scale` flag is passed).
7. **Truth-Column Leakage Guard (`score_comparability.py` L379–384, GPT P1-01 / Claude P1)**:
   - Explicitly reject forbidden ground-truth columns (`E_count`, `loss`, `loss_cat_2x`, `error`, `abs_log2fc`, `is_true_deg`, `mismatch_stratum`, `stratum`) if passed in input tables, and remove overly broad column aliases (`state`, bare `identity`) so simulator truth columns cannot be accidentally ingested (require explicit `genotype_state`, `parent_identity`, `paralog_identity`).
8. **High-`InfRV` & Zero-Coverage Action Guard (`score_comparability.py` L460–484, GPT P1-02 / Claude P1)**:
   - Zero-read / `UNMEASURABLE` / `STRUCTURAL_ABSENCE` rows and extreme `InfRV` (e.g. `InfRV >= 10` or `50`) MUST trigger `INSUFFICIENT_COVERAGE` or `PARALOG_AMBIGUITY` / `HIGH_INFERENTIAL_UNCERTAINTY` and MUST NOT be assigned `DIRECT`.
   - Distinguish true low coverage (`NumReads < threshold`) from missing coverage metadata (`NaN`).
9. **Flagged Table Completeness & `.tsv.gz` / `pandas 3.x` Safety (GPT P1-05, P2)**:
   - Include `DIRECT` rows that carry non-empty `reason_tags` in `flagged_for_targeted_study.tsv` (protocol §5); support `.tsv.gz` transparently in both scorer and evaluator; fix `pandas 3.x` missing-value `.str.lower()` edge case on partial `homology_class`; keep `configs/default_comparability_weights.json` updated with any newly externalized constants (no hidden formula constants).

## Required Regression Tests (GPT Section 05 Checklist)
1. **Tie permutation invariance**: all-tied, partially-tied, and untied inputs under random row permutations produce identical `G3` point estimates, 95% CIs, and gate status.
2. **Action/scope contract end-to-end**: CE5 (`1.5x` CDS length diff) & CE8 (`GROUP_ONLY` via `--q-direct` vs `--arms`) yield identical scored row counts and identical `DIRECT/ABSTAIN` classification.
3. **Missingness, duplicate keys, all-zero library & `M5-OFF` isolation**: verify fail-fast on duplicate keys, explicit dropped-row counts, severe-error penalty on all-zero library, and unchanged `M5-OFF` scores.
4. **`GROUP_ONLY` exactness**: both member-count and family-total perfect predictions produce `0.0` error and remain invariant when a second arm is added.
5. **Scorer P1 regressions**: PAV with blank `same_chromosome` gets no `REFERENCE_BIAS`; single `1.0004` value does not alter other rows; `E_count`/`state`/`identity` rejected or ignored; `InfRV=50` does not get `DIRECT`.

Run full `pytest` and `scripts/sandbox/qc/preflight_selfaudit.py --report tasks/inbox/T28a_m2_p0_p1_fixes/REPORT_T28a.md`, then commit and push to `main`.
