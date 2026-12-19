# T28b: Close Dual-Checker P0-05 (`InfRV` `ddof=1`) & Rice Ortholog Builder P1-06 / P1-07 Fixes

- **Assignee**: `pc-zcode` (ZCode)
- **Role**: Builder (Surgical P0/P1 Remediation + Regression Tests)
- **Prerequisite**: `git pull origin main` (includes `T26a/T26b` verified receipts and this task sheet).
- **Write Scope (Zero Conflict with T28a)**:
  - `scripts/sandbox/il_pan/extract_salmon_infrv.py`
  - `scripts/sandbox/il_pan/build_cross_species_orthologs.py`
  - `tests/test_extract_salmon_infrv.py`
  - `tasks/inbox/T26b_rice_orthologs_and_infrv/rice_nipponbare_9311_orthologs.tsv.gz` (and updated `rice_ortholog_summary.json`)
  - `tasks/inbox/T28b_m2_infrv_and_rice_fixes/` (`REPORT_T28b.md`, `metrics.json`)
  - **DO NOT touch** `score_comparability.py`, `evaluate_comparability_benchmark.py`, `scripts/sandbox/sim/`, `BENCHMARK_PROTOCOL.md`, `tasks/verified/`, or any held-out FASTQ (`PRJDB14723` remains strictly ZERO-LOOK!).

## Mandatory P0 & P1 Fixes

1. **`P0-05` — Align `InfRV` Sample Variance to `ddof=1` (`Swish` / `fishpond::computeInfRV`) (`extract_salmon_infrv.py` L134)**:
   - Change bootstrap variance computation from population variance (`ddof=0`) to unbiased sample variance (**`ddof=1`**, matching R `fishpond::computeInfRV` / `matrixStats::rowVars`), and fail fast if `num_bootstraps < 2`.
   - Also fix P2 `--tx-map` hygiene (`extract_salmon_infrv.py` L76–87): deduplicate identical `(transcript_id, gene_id)` rows cleanly, and fail fast if the same `transcript_id` maps to two conflicting `gene_id`s.
   - Update `tests/test_extract_salmon_infrv.py` (including L67/L86) to assert exact `ddof=1` variance and `InfRV = max(0, (var_ddof1 - mean) / (mean + 5)) + 0.01`, plus duplicate vs conflicting `--tx-map` tests.

2. **`P1-07` — Select Best Hit as a Whole PAF Record (`build_cross_species_orthologs.py` L309–327)**:
   - Fix the bug where fields (`identity`, `coverage`, `aligned_len`) from different PAF hits of the same `(query, target)` pair could be mixed together (e.g., `(0.80, 0.56, 0.56, 60)` followed by `(0.99, 0.99, 0.99, 200)` returning `(0.99, 0.56, 0.56, 60)`).
   - Select the single best PAF record atomically by deterministic tuple key `(aligned_len, identity, min_coverage)` and keep all fields from that winning record.
   - Add a reverse-order regression test proving `(hit1, hit2)` and `(hit2, hit1)` produce identical whole-record winners.

3. **`P1-06` & Claude P1 — Add Both Parent CDS Lengths (`cds_length_a_bp` & `cds_length_b_bp`) to Rice Ortholog Table (`build_cross_species_orthologs.py`)**:
   - Emit `cds_length_a_bp` (retaining `CDS_length_bp` as alias for Parent-A length for backward compatibility) **AND `cds_length_b_bp`** (Parent-B CDS length, empty/NaN only for Parent-A-only PAVs) so `G5` cross-species evaluation can score cross-parent CDS length asymmetry cleanly.
   - Also fix P2 (`build_cross_species_orthologs.py` L350–373): always write filtered CDS outputs even when no multi-isoform collapse occurred.
   - Re-run `build_cross_species_orthologs.py` on the cached local `Nipponbare` + `93-11` NCBI CDS files to regenerate `tasks/inbox/T26b_rice_orthologs_and_infrv/rice_nipponbare_9311_orthologs.tsv.gz` (and record updated SHA-256, how many pairs changed after the P1-07 whole-record fix, organelle/unplaced counts, and `|log2(len_b/len_a)| >= 0.5` counts in `rice_ortholog_summary.json`).

## Verification & Delivery
1. Run `pytest tests/test_extract_salmon_infrv.py` + full `pytest`.
2. Run `scripts/sandbox/qc/preflight_selfaudit.py --report tasks/inbox/T28b_m2_infrv_and_rice_fixes/REPORT_T28b.md`.
3. Commit and push to `main` (never commit raw `.fna.gz` CDS files or touch `PRJDB14723` FASTQs).
