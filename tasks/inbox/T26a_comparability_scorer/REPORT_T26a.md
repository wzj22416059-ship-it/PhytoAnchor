# T26a Delivery Report — Three-Axis Comparability Scorer & Dual Output

- **Task**: `tasks/outbox/T26a_comparability_scorer_and_dual_output.md`
- **Protocol**: `BENCHMARK_PROTOCOL.md` v1.3-final §3 & §6, read after `git pull origin main`
- **Base commit**: `d081ff8da7ca73a39399e6e28db47155e41c5eb2` (contains accepted T25a/T25b and sealed `tasks/verified/M2_sim_lock_receipt.json`)
- **Write scope only**: new files under `scripts/sandbox/il_pan/score_comparability.py`, `scripts/sandbox/il_pan/configs/default_comparability_weights.json`, `tests/test_comparability_scorer.py`, and `tasks/inbox/T26a_comparability_scorer/`
- **Not touched**: `BENCHMARK_PROTOCOL.md`, `scripts/sandbox/sim/`, `build_cross_species_orthologs.py`, `tasks/verified/`, any held-out FASTQ or unpublished dataset
- **Data status**: synthetic unit tests only; no held-out or truth/error labels were read by the scorer

## 1. Deliverables

| File | Content |
| :--- | :--- |
| `scripts/sandbox/il_pan/score_comparability.py` | Pure deterministic feature → three-axis/continuous-score module + CLI |
| `scripts/sandbox/il_pan/configs/default_comparability_weights.json` | External weights, penalties, scales and all decision thresholds (`sha256 9EF9BDBD35B15E2D5B357B6DFF1E5BFF964F22F3B91D4DDE23A1FE0740C8203F`) |
| `tests/test_comparability_scorer.py` | 11 synthetic tests including T25a evaluator end-to-end pipe |
| `tasks/inbox/T26a_comparability_scorer/evidence/` | Raw full-pytest output and synthetic score example TSV |

The scorer does not import `scripts/sandbox/sim`, does not inspect `E_count`/planted error labels, and reads only allowed feature columns. It returns a deterministic, sample/gene-sorted table and takes no RNG path.

## 2. Implementation

### Input / CLI

`python scripts/sandbox/il_pan/score_comparability.py --observations OBS.tsv [--features FEAT.tsv] [--config CONFIG.json] --out-dir OUT`

`--observations` requires `sample_id`, `gene_id`, `NumReads` and accepts the T26b tidy columns (`TPM`, `InfRV_mean`, `InfRV_var`, `InfRV`, `boot_cv`). Structural features may be in the same table or in a separate `--features` file joined on `gene_id` (and on `sample_id` when present). Numeric aliases and tolerant column matching cover multiplicity, CDS lengths/ratios, parent identity, paralog identity/k-mer overlap, competitor counts, `InfRV`, coverage depth, genotype posterior, and explicit `annotation_asymmetry` / `reference_bias` / `transcript_structure_difference` flags. Missing structural values use the external `missing_component` scale; invalid identifiers or duplicate `(sample_id, gene_id)` rows fail fast.

### Orthogonal three-axis classifier

- **`homology_class`**: `ONE_TO_ONE | ONE_TO_MANY | MANY_TO_MANY | PAV | UNRESOLVED` (the input class is normalized; canonical protocol enums include `UNRESOLVED`). Derivation precedence: explicit `homology_class` → `kind` (`shared`/`pav_a`/`pav_b`/`linked_b`) → orthogroup prefix metadata → `is_pav` → `homolog_linked`/tier → multiplicities → high paralog-competition fallback → default `ONE_TO_ONE`.
- **`measurement_quality`**: `HIGH | MODERATE | LOW | UNRESOLVED` from the configuration thresholds on the applicable score (`q_group` for multi-copy groups, otherwise `q_direct`). `UNRESOLVED` is reserved for unresolved homology.
- **`comparison_action`**: `DIRECT` for single-copy non-PAV families with `q_direct >= direct_min_quality`; `GROUP_ONLY` for `ONE_TO_MANY`/`MANY_TO_MANY`/homolog-linked families or high paralog competition when `q_group >= group_only_min_quality`; `PRESENCE_ONLY` for good-quality `PAV` rows; otherwise `ABSTAIN`.
- **`reason_tags`**: pipe-delimited multi-label from the exact six requested tags:
  `ANNOTATION_ASYMMETRY`, `PARALOG_AMBIGUITY`, `REFERENCE_BIAS`, `INSUFFICIENT_COVERAGE`, `GENOTYPE_UNCERTAIN`, `TRANSCRIPT_STRUCTURE_DIFFERENCE`.
  Triggers include `|log2(len_b/len_a)|` (PAV also counts as annotation/presence asymmetry), paralog identity/k-mer/count risk, parent divergence + cross-chromosome status, read-depth threshold, genotype posterior/state validity, and explicit/derived transcript-structure risk. All numeric thresholds are in the JSON config.

### Decoupled continuous scores

For both score families six components in `[0,1]` are computed: `inference` (`exp(-InfRV / infrv_scale)`), `coverage` from `log1p(depth)`, `annotation` (`exp(-|log2(len_b/len_a)| / length_asymmetry_scale)`), `paralog` (`1 -` composite identity/k-mer/count competition), `divergence` (parent identity plus cross-chromosome penalty), and `genotype` (posterior or external default/unknown confidence). The configured formula is:

`q = clip(sum_i weight_i * component_i - sum_i penalty_i * (1 - component_i), 0, 1)`

- **`q_direct`** uses the `weights.q_direct` / `penalties.q_direct` block. Severe annotation asymmetry and paralog competition are strongly penalized even when InfRV is low, which directly targets the `B3 -InfRV` blind spot.
- **`q_group`** uses the separate `weights.q_group` / `penalties.q_group` block and is aggregated to one value per `(sample_id, orthogroup_id)` family (`q_group(og,s)`), assigned to every member row. It is never substituted for `q_direct`.
- **All weights, penalties, scales and thresholds** are read only from `configs/default_comparability_weights.json`; the Python module contains no embedded weights or thresholds. `validate_config()` rejects missing/invalid keys. A test changes one JSON penalty and observes the expected score change, and verifies deterministic identical output under row shuffling.

### Outputs

`--out-dir` writes:

1. `comparability_full_scores.tsv` — every input `(gene_id, sample_id)` row with the 3 axes, `reason_tags`, `q_direct`, `q_group`, `prediction_scope`, `availability_status`, `genotype_state`, `genotype_posterior`, `dist_to_breakpoint_bp`, `expr_counts`, `expr_full_cpm`, `expr_tpm`, `in_independent_study_table`, plus diagnostic components. It includes `sample_id`, `gene_id`, `q_direct` and is accepted directly by `evaluate_comparability_benchmark.py --q-direct` (tested end-to-end).
2. `comparable_direct_genes.tsv` — only `comparison_action == DIRECT`, i.e. the high-confidence single-gene DIRECT loci.
3. `flagged_for_targeted_study.tsv` — all `GROUP_ONLY`, `PRESENCE_ONLY`, and `ABSTAIN` rows with their explicit `reason_tags`; no structural/copy-number variant is silently discarded.
4. `scorer_metadata.json` — config version/SHA-256, row/action/quality/homology counts and scope note (reproducibility only).

`prediction_scope` is the score scope: `GROUP_ONLY` only when action is `GROUP_ONLY`, otherwise `DIRECT`. `q_direct` remains a numeric diagnostic for all rows, but only `comparison_action == DIRECT` rows are admitted to the comparable direct table; flagged rows retain the orthogonal action/reason fields. The T25a evaluator end-to-end test feeds the full-score file through `--q-direct` with a synthetic truth/arm bundle and confirms it writes `benchmark_gates.json` and `summary_table.tsv` without schema errors.

## 3. Synthetic evidence (not a performance claim)

From `evidence/synthetic_score_examples.tsv` (one sample, default config):

| gene_id | homology_class | measurement_quality | comparison_action | q_direct | q_group | prediction_scope | reason_tags |
| :--- | :--- | :--- | :--- | ---: | ---: | :--- | :--- |
| clean | ONE_TO_ONE | HIGH | DIRECT | 0.960770 | 0.963944 | DIRECT | |
| asym | ONE_TO_ONE | LOW | ABSTAIN | 0.459028 | 0.637799 | DIRECT | ANNOTATION_ASYMMETRY\|TRANSCRIPT_STRUCTURE_DIFFERENCE |
| tandem | MANY_TO_MANY | HIGH | GROUP_ONLY | 0.571403 | 0.875451 | GROUP_ONLY | PARALOG_AMBIGUITY |
| pav | PAV | MODERATE | PRESENCE_ONLY | 0.599499 | 0.684521 | DIRECT | ANNOTATION_ASYMMETRY |

The asymmetric gene has a *lower* InfRV (`0.01`) than clean (`0.02`) yet `q_direct` drops to `0.459028`; this is the required B3 blind-spot test. The tandem paralog row has `q_group (0.875451) >> q_direct (0.571403)`, is `GROUP_ONLY`, and carries `PARALOG_AMBIGUITY`. A separate synthetic row combining all six triggers yields all six pipe-delimited tags and `ABSTAIN`.

## 4. Verification

- Full suite after this delivery: **359 passed, 11 skipped, 0 failed, returncode 0** (`evidence/raw_pytest.txt`); baseline was `348 passed, 11 skipped` at `d081ff8`, plus 11 new `tests/test_comparability_scorer.py` tests.
- New tests cover: clean 1:1 → DIRECT/high `q_direct`; tandem MANY_TO_MANY and high-overlap ONE_TO_ONE → GROUP_ONLY + `PARALOG_AMBIGUITY`; severe CDS length asymmetry with lower InfRV → penalized `q_direct` + `ANNOTATION_ASYMMETRY`; wild PAV in BB → PRESENCE_ONLY; external JSON config + determinism + changed-penalty sensitivity + invalid config fail-fast; feature/observation merge and CLI; three-table dual-output contract; q_group orthogroup-level equality; end-to-end feed into `evaluate_comparability_benchmark.py` (both CLI and API).
- `preflight_selfaudit.py --report tasks/inbox/T26a_comparability_scorer/REPORT_T26a.md`: `ok: true`, `problems: []`, `retraction_guard_ok: true`, exit 0 (`evidence/raw_preflight_T26a_report.txt`).
- `git diff --check` clean; only the allowed new paths are present.

## 5. Boundaries / next decisions

- **Default weights are untuned heuristics**, not calibrated probabilities and not tuned on `DEV-SIM-01` or `HELDOUT-SIM-01`. They must be tuned/validated before any `M2_rules_lock_receipt.json` lock; this delivery does not write `tasks/verified/` or change the existing simulator lock. `q_direct`/`q_group` are risk-ordering scores, not automatic p-values.
- **No held-out or real dataset claim**: all numbers in §3 are synthetic unit-test fixtures; no `L3/L4a/L4b` or G5 claim is made.
- **q_group aggregation** is the mean of member-row group scores per `(sample, orthogroup)`; if a family has heterogeneous member features, this is a transparent starting rule that can be replaced during DEV-SIM tuning.
- **Missing structural values** fall back to the configured `missing_component` and missing InfRV/length inputs are not silently treated as perfect; production input should provide the full T25b/T26b feature columns. `UNRESOLVED` homology maps to `ABSTAIN`.
- **PAV in AA/BB**: action is `PRESENCE_ONLY` when quality suffices for any PAV; the exact parental presence/absence call remains a genotype-layer decision. PAV rows can still be checked in the flagged table; no silent dropping.
- **T26b/T26c** are outside this write scope and were not touched or run.
