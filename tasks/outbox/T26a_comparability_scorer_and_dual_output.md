# T26a: Three-Axis Comparability Scorer (`q_direct` / `q_group`) & Dual-Output Module

- **Assignee**: `pc-deepseek` (DSH)
- **Role**: Builder
- **Prerequisite**: `git pull origin main` (includes frozen `BENCHMARK_PROTOCOL.md` v1.3-final, verified `T25a/T25b`, and sealed `tasks/verified/M2_sim_lock_receipt.json`).
- **Write Scope (Zero Conflict with T26b & T26c)**:
  - `scripts/sandbox/il_pan/score_comparability.py` (new module + CLI)
  - `scripts/sandbox/il_pan/configs/default_comparability_weights.json` (new externalized weight/threshold config ready for `DEV-SIM-01` tuning and later `M2_rules_lock_receipt.json` locking)
  - `tests/test_comparability_scorer.py` (new test suite)
  - `tasks/inbox/T26a_comparability_scorer/` (`REPORT_T26a.md`, `metrics.json`, evidence)
  - **DO NOT touch** `BENCHMARK_PROTOCOL.md`, `scripts/sandbox/sim/`, `build_cross_species_orthologs.py`, `tasks/verified/`, or any held-out dataset.

## Objectives (Strictly Following `BENCHMARK_PROTOCOL.md` v1.3-final §3 & §6)

### 1. Three-Axis Orthogonal Comparability Classifier
Implement `scripts/sandbox/il_pan/score_comparability.py` taking per-gene/per-sample features (orthology/paralog multiplicity, CDS length ratio between parents, sequence identity / k-mer overlap with paralogs/PAVs, Salmon `NumReads`, `InfRV` from bootstraps, genotype block state `AA/BB/AB` and posterior confidence) and assigning:
1. **Axis 1 — `homology_class`**: `ONE_TO_ONE | ONE_TO_MANY | MANY_TO_MANY | PAV`
2. **Axis 2 — `measurement_quality`**: `HIGH | MODERATE | LOW | UNRESOLVED`
3. **Axis 3 — `comparison_action`**: `DIRECT | GROUP_ONLY | PRESENCE_ONLY | ABSTAIN`
4. **Non-exclusive `reason_tags`** (pipe-delimited multi-label): `ANNOTATION_ASYMMETRY`, `PARALOG_AMBIGUITY`, `REFERENCE_BIAS`, `INSUFFICIENT_COVERAGE`, `GENOTYPE_UNCERTAIN`, `TRANSCRIPT_STRUCTURE_DIFFERENCE`.

### 2. Decoupled Continuous Risk Scores (`q_direct(g, s)` & `q_group(og, s)`)
- **`q_direct(g, s) ∈ [0, 1]`**: Continuous reliability score for individual-gene quantification at `(gene g, sample s)` (higher = more reliable, lower risk of `|Δlog2(cgCPM+1)| >= 1.0`).
  - Must integrate BOTH **sample-level inferential uncertainty (`InfRV`, coverage)** AND **cross-parent structural/homology features** (CDS length asymmetry `|log2(len_b / len_a)|`, paralog multiplicity / high-identity competitor presence, sequence divergence / cross-chromosome status, genotype uncertainty).
  - Crucially: a gene with low `InfRV` but severe cross-parent CDS length asymmetry or tandem paralog competition MUST receive a penalized `q_direct(g, s)` (directly addressing `B3 -InfRV`'s blind spot observed on `DEV-REAL-IL-01`).
  - All feature weights and decision thresholds MUST be loaded from an external JSON config (`configs/default_comparability_weights.json`) so `DEV-SIM-01` tuning updates ONLY the JSON config and can be frozen cleanly in `M2_rules_lock_receipt.json`.
- **`q_group(og, s) ∈ [0, 1]`**: Separate group-level reliability score strictly for `GROUP_ONLY` multi-copy families (`ONE_TO_MANY` / `MANY_TO_MANY` / `HOMOLOG_LINKED`), never conflated with `q_direct`.

### 3. Dual-Output & Seamless Integration with `evaluate_comparability_benchmark.py`
Emit three clean tables under `--out-dir`:
1. `comparability_full_scores.tsv`: all `(gene_id, sample_id)` rows with the 3 axes, `reason_tags`, `q_direct`, `q_group`, `prediction_scope` (`DIRECT` vs `GROUP_ONLY`), directly consumable by `evaluate_comparability_benchmark.py --q-direct`.
2. `comparable_direct_genes.tsv`: high-confidence `DIRECT` loci suitable for quantitative cross-genotype comparison.
3. `flagged_for_targeted_study.tsv`: `GROUP_ONLY` / `PRESENCE_ONLY` / `ABSTAIN` loci with explicit `reason_tags` (preserving biologically interesting structural/copy-number variants rather than discarding them silently).

## Verification & Delivery
1. Write `tests/test_comparability_scorer.py` covering: (a) 1:1 clean gene → `DIRECT` high `q_direct`; (b) tandem paralog cluster (`MANY_TO_MANY` / high competitor overlap) → `GROUP_ONLY` + `PARALOG_AMBIGUITY`; (c) severe CDS length asymmetry with low `InfRV` → penalized `q_direct` + `ANNOTATION_ASYMMETRY`; (d) wild `PAV` in `BB` block → `PRESENCE_ONLY`; (e) external JSON config loading & determinism; (f) end-to-end pipe into `evaluate_comparability_benchmark.py` passing without schema errors.
2. Run full `pytest` and `scripts/sandbox/qc/preflight_selfaudit.py --report tasks/inbox/T26a_comparability_scorer/REPORT_T26a.md`.
3. Commit and push to `main`.
