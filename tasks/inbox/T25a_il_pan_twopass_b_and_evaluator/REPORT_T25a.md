# T25a Delivery Report — Two-Pass-b Integration & M2 Comparability Evaluator

- **Task**: `tasks/outbox/T25a_il_pan_twopass_b_and_evaluator.md`
- **Protocol read before coding**: `BENCHMARK_PROTOCOL.md` v1.3-final (pulled main base `4c784b68f4e421328a8d0f50f2acdbf9f7fd453c`, including the orthogroup/Parent-A block-pruning addendum)
- **Write scope respected**: only `scripts/sandbox/il_pan/`, `tests/test_il_pan.py`, `tests/test_comparability_benchmark.py`, `tasks/inbox/T25a_il_pan_twopass_b_and_evaluator/`
- **Not touched**: `scripts/sandbox/sim/`, `BENCHMARK_PROTOCOL.md`, `tasks/verified/`, any held-out FASTQ or unpublished internal dataset
- **Data status**: synthetic/unit tests only; **zero held-out FASTQ access**

## 1. Part 1 — Two-Pass-b and deferred-item closure

### Two-Pass-b symmetric PAV conditioning

`parse_il_pan_quant.py` now has explicit `TWO_PASS_MODES = ("two_pass_b", "strict_pass2")`; `two_pass_b` is the default Pass-2 mode and `strict_pass2` is the explicit strict-drop ablation.

- **AA block**: keep Parent-A transcripts (including Parent-A PAVs); drop Parent-B orthologs and Parent-B PAVs that map to the AA interval.
- **BB block**: keep Parent-B orthologs and `TRUE_PAV` rows; additionally retain unpaired Parent-A PAV rows (`parent_a` with `is_pav=1`) to prevent the `12G001568` zeroing-out failure.
- **AB block / unsegmented**: keep both parents, and all PAV rows that have no Parent-A interval.
- **Cross-chromosome orthologs**: block state is looked up only through each row's Parent-A `m82_chr/m82_start/m82_end` interval (the shared `orthogroup_id` coordinates). Parent-B gene-id chromosome prefixes are never parsed. A test covers a Parent-B gene named `LA_chr02x` whose orthogroup maps to Parent-A `chr12` and is retained in a BB block.
- **Strict ablation**: `--two-pass-mode strict_pass2` (or the shorthand `--strict-pass2`) performs strict AA/BB/drop selection without the BB Parent-A PAV retention. The synthetic test proves the Parent-A PAV is present under `two_pass_b` and absent under `strict_pass2`.
- CLI surfaces: `parse_il_pan_quant.py two-pass-crop --two-pass-mode ...`, main parser `--parent-a/--parent-b`, and `run_il_pan_salmon.sh --two-pass-mode ...` / `--strict-pass2`.

### D-P1-02 denominator transparency

- `crop_two_pass_reference()` adds `n_kept_transcripts`, `n_removed_transcripts`, `ref_length_bp`, `total_reference_length_bp`, `mode`, `parent_a`, `parent_b`, `n_parent_a_selected`, `n_parent_b_selected`, and a `denominator_warning` to every per-sample crop JSON.
- `run_il_pan_salmon.sh` writes `two_pass/pass2_denominators.tsv` with one row per sample (`sample_id`, `mode`, `n_kept_transcripts`, `n_removed_transcripts`, `removed_fraction`, `ref_length_bp`, `total_reference_length_bp`) and emits a visible stderr warning that per-sample TPM denominators differ and that `NumReads` / common-gene cgCPM should be used for cross-sample comparison.
- `parse_il_pan_quant.run()` also records `two_pass_denominator_warning` and the `parent_a`/`parent_b` labels in its summary when `--allow-missing-transcripts` is used.

### D-P3-02 / D-P3-03 hygiene

- `read_map()` validates `is_pav` strictly as string `0`/`1` and fails fast otherwise; it also validates `allele_resolvable` in `{0, 1}`. The Two-Pass selector independently validates `is_pav` in `{0, 1}` before use.
- `run_il_pan_salmon.sh` runs a paired-end mate parity check after optional seqtk/Python subsampling and before Salmon: record counts must be equal and first + last normalized read names must match; mismatches make the runner stop with an explicit error. Both mates are counted through the same FASTQ records.

### Cross-species parent labels and Salmon bootstrap hygiene

- `build_dual_parent_pantranscriptome.py` accepts `--parent-a`/`--parent-b` (defaults `M82`/`LA0716`); the parent column, transcript IDs, PAV id prefixes, summary labels, and cluster labels use those names. Synthetics verify `Nipponbare`/`93-11` build and parser output without code edits.
- `parse_il_pan_quant.py` accepts the same two flags in normal and `two-pass-crop` modes; `run_il_pan_salmon.sh` forwards them to every parser call.
- `run_il_pan_salmon.sh` accepts `--num-bootstraps N` and `--thinning-factor N`. When bootstraps are requested, `--thinningFactor`/`--thinning-factor` are stripped from `SALMON_QUANT_FLAGS` and from the CLI-derived flags with a warning, and `--numBootstraps N` is appended once (excluding the Gibbs-only thinning option). An environment `SALMON_QUANT_FLAGS` containing `--numBootstraps` is also sanitized.

## 2. Part 2 — Independent evaluator `evaluate_comparability_benchmark.py`

The evaluator is a standard-library + numpy/pandas/scipy implementation under `scripts/sandbox/il_pan/`. It accepts a tidy truth table and a long arm table so it is independent of simulator internals.

- **Inputs**: `--truth` TSV (`sample_id, gene_id, E_count, CDS_length_bp, chrom, start, end` plus optional orthogroup/homology/genotype/stratum/PAV metadata), `--arms` TSV (`arm, sample_id, gene_id, NumReads, TPM` plus optional `InfRV_mean`, `InfRV_var`, `q_direct`, `q_group`, `p_hat`, `prediction_scope`, `availability_status`), optional `--q-direct`, `--m5-off-arms`, `--group-only-arms`.
- **Individual-gene separation**: `q_direct` loss is computed per `(gene_id, sample_id)` on individual-gene cgCPM; an orthogroup sum is never substituted. A synthetic two-copy swap test `(150,50) -> (50,150)` keeps the OG sum unchanged but both individual genes receive a 2× loss. `prediction_scope=GROUP_ONLY` rows are excluded from direct scoring and evaluated only via the separate `group_only_metrics.json` / `evaluate_group_only()` path with `q_group`.
- **Universe and exact scale**: primary universe is per-sample `U_ref_expr(s) = {E_count >= 10}`. `cgCPM_true(g,s) = 1e6 * E_count(g,s) / sum_{j in U_ref_expr(s)} E_count(j,s)` and `cgCPM_hat(g,s) = 1e6 * NumReads_hat(g,s) / sum_{j in U_ref_expr(s)} NumReads_hat(j,s)`, both using the same universe. Primary scale is `log2(cgCPM + 1)`; raw `NumReads`, TPM, full-library CPM, and secondary losses (`2x`, `4x`, `1.5x`, absolute, squared) are present as columns.
- **Availability**: `MEASURED`, `STRUCTURAL_ABSENCE`, `UNMEASURABLE`, `TRUE_ZERO` are produced explicitly; `arm_metrics.tsv` and `structural_absence_views.tsv` report per-arm status counts, native measurable-set error, and end-to-end zero-imputed error. Missing single-parent PAV rows are inferred as structural absence; explicit `availability_status` overrides inference.
- **Risk–coverage**: `aurc`, `oracle_aurc`, `eaurc` helpers; B0 constant-risk, B1 higher predicted cgCPM, B2 higher `CDS_length_bp`, B3 `-InfRV` using `InfRV = max(0, (var - mean)/(mean + 5)) + 0.01`, B4 true-loss oracle (`-loss_cat_2x`). B1/B2/B3 directions are locked by implementation and covered by tests.
- **G3 unique primary statistic**: `block_bootstrap_g3()` recomputes, in every block-bootstrap replicate, each sample's `ΔE-AURC(s) = E-AURC_s(q_direct) - E-AURC_s(baseline)` and takes the median over samples inside that replicate. Defaults are `B=1000`, `seed=20261218`; 95% paired CIs are percentile intervals from the B replicates. The pooled `(g,s)` Δ and per-sample table are explicitly labeled secondary descriptive only.
- **Gene blocks / chaining sensitivity**: blocks connect shared `orthogroup_id` / `homolog_link` and same-chromosome `|start_i-start_j| <= 100000 bp` components; `block_sizes` reports the full distribution (`n_blocks`, `min`, quartiles, `p95`, `max`, blocks >1/>10, largest blocks). `fixed_gene_bins()` performs the non-overlapping fixed 100 kb physical-bin bootstrap sensitivity check.
- **Gates**: `benchmark_gates.json` emits `G1`–`G6` dictionaries and `summary_table.tsv` emits tidy gate/check rows:
  - G1 includes zero-look/zero-leakage attestation, expected-arm presence, and optional breakpoint IoU `>=0.95`, introgression wild PAV recall `>=0.80`, false-PAV rate `<=0.01` evidence; absent optional evidence is `NOT_EVALUABLE`, not promoted to pass.
  - G2 computes pooled Risk(ABSTAIN)/Risk(DIRECT), difference, gene-block bootstrap CIs, and per-stratum results for available mismatch strata.
  - G3 evaluates B0–B3 with paired CIs strictly below zero, reports B4 as oracle context, and reports per-stratum results; pass requires all four M1–M4 strata evaluable and at most one failing stratum.
  - G4 computes false-abstention rate, optional true-DEG retention, and relative risk reduction; G5 is emitted `NOT_EVALUABLE` because PRJDB14723 cross-species inputs are held out and not accessed; G6 computes Brier/ECE only when `p_hat` is supplied.
  - M5-ON is the main `gates` block; `--m5-off-arms` adds a paired `m5_off`/`m5_on_off` report and M5-OFF summary rows.

### Evaluator CLI outputs

`--out-dir` receives `benchmark_gates.json`, `summary_table.tsv`, `arm_metrics.tsv`, `structural_absence_views.tsv`, `per_sample_eaurc.tsv`, `g3_point_delta_eaurc.tsv`, `block_sizes.json`, `group_only_metrics.json`, and `evaluator_metadata.json`.

## 3. Verification (actual runs)

- Full suite: **313 passed, 11 skipped, 0 failed, returncode 0** (`evidence/raw_pytest.txt`; existing 298 + 6 new `test_il_pan.py` tests + 9 new `test_comparability_benchmark.py` tests).
- New T25a tests cover: Two-Pass-b BB Parent-A PAV retention vs strict drop, AA/AB PAV semantics, cross-chromosome state lookup, denominator fields/warning, strict `is_pav` failure, Nipponbare/93-11 parent names, cgCPM exact formula, orthogroup-sum-hidden paralog swap, B0–B3 directionality, gene-block chaining and fixed bins, bootstrap determinism, gate/summary/JSON output, GROUP_ONLY separation, and availability views.
- `run_il_pan_salmon.sh` syntax: `bash -n` exit 0 (`evidence/raw_bash_n.txt`).
- `preflight_selfaudit.py --report tasks/inbox/T25a_il_pan_twopass_b_and_evaluator/REPORT_T25a.md`: `ok: true`, `problems: []`, `retraction_guard_ok: true` (exit 0); output stored in `evidence/raw_preflight_T25a_report.txt`. The updated il_pan README also passed the same check (`evidence/raw_preflight_il_pan_README.txt`).
- `git diff --check` exit 0; only allowed paths are modified/untracked; no `scripts/sandbox/sim/`, protocol, `tasks/verified/`, held-out FASTQ, or private data was touched.

## 4. Honest limitations / what this delivery does not claim

- **No held-out or biological validation**: all new values and assertions are synthetic unit/gate mechanics; no observation licenses `L3/L4a/L4b` or cross-species G5 performance. The synthetic fixture's gate booleans are not manuscript results.
- **G5 is a protocol stub output**: the evaluator emits explicit `NOT_EVALUABLE` for G5 until the held-out rice bundle (`U_cross_obs`, four diploid libraries and applicable arms) exists; T25a does not read it.
- **G6 is optional**: it runs only with calibrated `p_hat`; absent that column it is `NOT_EVALUABLE`.
- **G1 optional evidence**: breakpoint IoU and PAV recall/false-PAV must be supplied explicitly or G1 remains not evaluable; the evaluator does not derive breakpoint truth from held-out files.
- **Evaluator input schema**: this is a documented tidy schema (truth/arms TSVs); future T25b/T26 output must be adapted to it or to thin wrapper scripts. The code does not import `scripts/sandbox/sim/`.
- **No real IL12-2 Pass-2 validation** and **Pass-1 → Pass-2 circularity** remain: the synthetic tests exercise code paths, not independent genotype validation. Two-Pass-b with coordinate-less PAV rows still leaves those rows unsegmented (documented in the README).
- **G4 true-DEG retention** is calculated from the explicit `is_true_deg` field; the full paired 6-vs-6 condition design belongs to the T25b simulator and is not synthesized here.
- **T25b/T26 work** (real simulator lock receipt, rice ortholog builder, actual quantified arm tables) is outside T25a and was not touched.
