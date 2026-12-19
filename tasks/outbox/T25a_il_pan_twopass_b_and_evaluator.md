# T25a: Core `il_pan` Two-Pass-b Integration, Cross-Species Generalization & M2 Comparability Evaluator

- **Assignee**: `pc-deepseek` (DSH)
- **Role**: Builder (tracked code + unit tests)
- **Prerequisite**: Pull latest `main` including frozen `BENCHMARK_PROTOCOL.md` (`v1.3-final`, commit `8a7b4d903bd694b4b310564c14fd17a33abc8689`) and `tasks/verified/M0_protocol_freeze_receipt.json`.
- **Write Scope (Zero Conflict with T25b)**:
  - `scripts/sandbox/il_pan/`
  - `tests/test_il_pan.py` and `tests/test_comparability_benchmark.py`
  - `tasks/inbox/T25a_il_pan_twopass_b_and_evaluator/` (delivery report + `metrics.json`)
  - **DO NOT touch** `scripts/sandbox/sim/`, `BENCHMARK_PROTOCOL.md`, `tasks/verified/`, or any held-out dataset.

## Objectives

### Part 1: Integrate `Two-Pass-b` & Close T22/T24 Deferred Items in `scripts/sandbox/il_pan/`
1. **`Two-Pass-b` symmetric PAV cropping** (`D-P1-01`):
   - In `parse_il_pan_quant.py` and `build_dual_parent_pantranscriptome.py`, implement the Two-Pass-b reference conditioning mode:
     - In `AA` blocks: keep Parent-A transcripts (including Parent-A PAVs); drop Parent-B orthologs and Parent-B PAVs.
     - In `BB` blocks: keep Parent-B orthologs + `TRUE_PAV_B`, **AND retain unpaired Parent-A PAVs (`PAV_A` with no Parent-B ortholog)** to prevent zeroing-out true Parent-A genes (the `12G001568` failure mode).
     - In `AB` blocks: retain both parents' orthologs and PAVs.
   - **Cross-chromosome ortholog pruning rule (critical fix)**: Determine `AA/BB/AB` block membership for every orthogroup strictly from **`orthogroup_id` / Parent-A (`m82_chr`) block coordinates** (never by parsing chromosome prefixes from the Parent-B gene ID string), so valid cross-chromosome orthologs (e.g., a Parent-A `chr12` gene whose Parent-B ortholog resides on `chr02`) are retained inside `BB` blocks rather than mistakenly pruned.
   - Keep `Pass-2` (strict drop) selectable via explicit CLI flag for ablation reproducibility, with `two_pass_b` as the recommended default Pass-2 mode.
2. **Pass-2 denominator transparency** (`D-P1-02`):
   - Emit per-sample `n_kept_transcripts`, `n_removed_transcripts`, `ref_length_bp` summary JSON/TSV and explicit warning that per-sample TPM denominators differ across Pass-2 custom references; recommend `NumReads` / `cgCPM` for cross-sample comparison.
3. **Input hygiene & parity checks** (`D-P3-02`, `D-P3-03`):
   - Validate `is_pav` strictly in `{0, 1}` (fail fast on malformed values).
   - In `run_il_pan_salmon.sh`, verify paired-end `seqtk` mate read count / header parity before Salmon.
4. **Cross-species parameterization** (`P1-2` for `G5` rice `PRJDB14723`):
   - Replace hardcoded `M82` / `LA0716` constants with `--parent-a` (default `M82`) and `--parent-b` (default `LA0716`) across `build_dual_parent_pantranscriptome.py`, `parse_il_pan_quant.py`, and `run_il_pan_salmon.sh` so `Nipponbare` / `93-11` works without code edits.
   - Remove `--thinningFactor` whenever `--numBootstraps` is used (`--numBootstraps 30` is valid; `--thinningFactor` is Gibbs-only).

### Part 2: Tracked Arm-Independent M2 Benchmark Evaluator
Create `scripts/sandbox/il_pan/evaluate_comparability_benchmark.py` strictly implementing `BENCHMARK_PROTOCOL.md` `v1.3-final` (§6, §7, §8):
1. **Unified Orthogroup (OG) Space & Individual-Gene Separation (`P0-01`)**:
   - Map all 7 arms into a shared OG coordinate table while preserving individual-gene ground truth and predictions wherever 1:1 / resolved.
   - Evaluate `q_direct(g, s)` strictly on individual-gene error (never allow OG-sum cancellation to mask swapped paralog counts); evaluate `GROUP_ONLY` separately via `q_group`.
2. **Primary Universe & Scale**:
   - Primary expressed universe `U_ref_expr(s)`: `E_count(g, s) >= 10` (for real cross-species `G5` without ground truth: `U_cross_obs`, median `NumReads >= 10` across the 7 arms on the 4 diploid embryo libraries).
   - Primary scale: `log2(cgCPM + 1)` with exact `cgCPM_true(g, s) = 1e6 * E_count(g, s) / sum_{j in U_ref_expr(s)} E_count(j, s)` and matching `cgCPM_hat`.
   - Secondary scales: `log2(NumReads + 1)` and `log2(TPM + 1)`.
   - 3-View Structural Absence reporting (`MEASURED`, `STRUCTURAL_ABSENCE`, `UNMEASURABLE`, `TRUE_ZERO`).
3. **Risk–Coverage & Unique Primary `G3` Verdict Statistic (`P0-02`)**:
   - Compute `AURC`, `E-AURC`, and paired `ΔE-AURC` against locked baselines `B0` (random), `B1` (mean expression), `B2` (longer `CDS_length_bp` = higher reliability), `B3` (`-InfRV` from Salmon bootstraps), and `B4` (Terminus group size / collapse indicator).
   - **Unique primary G3 statistic**: median of per-sample paired `ΔE-AURC`, recomputed inside each `100 kb` / orthogroup gene-block bootstrap replicate (`B = 1000`, `seed = 20261218`).
   - Also output: (a) pooled `(g, s)` `ΔE-AURC` (descriptive secondary), (b) gene-block size distribution (to detect 100 kb chaining), and (c) non-overlapping fixed `100 kb` physical-bin bootstrap sensitivity check.
4. **Gates `G1–G6` & `M1–M4` / `M5-ON/OFF` Reporting**:
   - Output machine-readable `benchmark_gates.json` + `summary_table.tsv` with explicit pass/fail flags for `G1–G6`, per-stratum `M1–M4` results, and `M5-ON` vs `M5-OFF` comparison.

## Verification & Delivery
1. Add comprehensive synthetic unit tests in `tests/test_comparability_benchmark.py` (covering OG vs individual-gene paralog swap detection, `cgCPM` exact formula, `ΔE-AURC` block bootstrap determinism, `B0–B3` directionality, `--parent-a/--parent-b` rice names, `Two-Pass-b` PAV preservation).
2. Run full `pytest` + `scripts/verify/preflight_selfaudit.py --report tasks/inbox/T25a_il_pan_twopass_b_and_evaluator/REPORT_T25a.md`.
3. Write `REPORT_T25a.md` + `metrics.json` in `tasks/inbox/T25a_il_pan_twopass_b_and_evaluator/`.
4. **STRICTLY ZERO-LOOK**: Do NOT download or inspect `HELDOUT-PUB-CROSS-01` (`PRJDB14723`) FASTQs or any unpublished internal data.
