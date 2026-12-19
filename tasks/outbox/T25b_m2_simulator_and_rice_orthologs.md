# T25b: Locked Synthetic IL RNA-seq Simulator (`DEV-SIM-01` / `HELDOUT-SIM-01`) & Rice Ortholog Builder

- **Assignee**: `pc-zcode` (ZCode)
- **Role**: Builder (simulation harness + cross-species ortholog metadata prep)
- **Prerequisite**: Pull latest `main` including frozen `BENCHMARK_PROTOCOL.md` (`v1.3-final`, commit `8a7b4d903bd694b4b310564c14fd17a33abc8689`) and `tasks/verified/M0_protocol_freeze_receipt.json`.
- **Write Scope (Zero Conflict with T25a)**:
  - `scripts/sandbox/sim/` (new directory)
  - `scripts/sandbox/il_pan/build_cross_species_orthologs.py` (new standalone script — do NOT modify existing files in `scripts/sandbox/il_pan/`)
  - `tests/test_sim_generator.py`
  - `tasks/inbox/T25b_m2_simulator_and_rice_orthologs/` (delivery report + `metrics.json` + draft `M2_sim_lock_receipt.json`)
  - **DO NOT touch** `BENCHMARK_PROTOCOL.md`, existing `scripts/sandbox/il_pan/{parse_il_pan_quant.py,build_dual_parent_pantranscriptome.py,run_il_pan_salmon.sh}`, or any held-out FASTQs.

## Objectives

### Part 1: Deterministic Synthetic Read Generator (`scripts/sandbox/sim/`)
Implement `scripts/sandbox/sim/simulate_divergent_il_rnaseq.py` + locked JSON configs (`configs/dev_sim_01.json`, `configs/heldout_sim_01.json`) strictly following `BENCHMARK_PROTOCOL.md` `v1.3-final` (§4.2, §5, §8):
1. **Common Read & Library Physics**:
   - Paired-end `150 bp` reads, fragment length `N(300, 40)` clamped to `[160, 600]`, uniform `0.2%` per-base substitution error, configurable read-pair depth (default `5M` pairs in full config; fast `--smoke-pairs 20000` mode for CI/unit tests).
   - `12` mosaic IL libraries per dataset: `3` distinct introgression configurations × `2` Condition A vs `2` Condition B (`6 vs 6` DEG contrast, `10%` of expressed genes planted with `2x–8x` true fold-change).
   - `50%` of Parent-B PAVs inside `BB` blocks set to `TRUE_ZERO` (`E_count = 0`) to test false-positive PAV detection without trivial pruning.
   - Output ground-truth tables: `ground_truth_counts.tsv`, `ground_truth_deg.tsv`, `ground_truth_segments.tsv`, `ground_truth_strata.tsv`, `manifest.tsv`, plus gzipped FASTQ pairs.
2. **Anti-Circularity Separation (`DEV-SIM-01` vs `HELDOUT-SIM-01`)**:
   - **`DEV-SIM-01`** (`seed = 20261218`): uses a disjoint development gene-family split and **STRICTLY EXCLUDES** mismatch regimes `M1–M5` (`enable_m1_m4 = false`, `enable_m5 = false`).
   - **`HELDOUT-SIM-01`** (`seed = 20270101`): uses held-out gene families disjoint from `DEV-SIM-01`, includes the 4 gene-level reference-mismatch strata **`M1–M4`** (unannotated UTR/exon extension, missing isoform/intron retention, collapsed tandem paralog in reference, unmodeled structural indel/truncation), and supports global **`M5-ON` vs `M5-OFF`** toggle (global GC/fragment-length bias shift affecting all transcripts) so the evaluator can run paired `M5-ON`/`M5-OFF` comparisons.
3. **Pre-Tuning Lock Receipt Generator**:
   - Write `scripts/sandbox/sim/emit_sim_lock_receipt.py` that computes SHA-256 hashes of `simulate_divergent_il_rnaseq.py`, `configs/dev_sim_01.json`, and `configs/heldout_sim_01.json` and emits a draft `M2_sim_lock_receipt.json` ready to be verified and moved into `tasks/verified/` **before** any `DEV-SIM-01` parameter tuning begins.

### Part 2: Rice `Nipponbare × 93-11` Ortholog Table Builder (`G5` Prerequisite)
Create `scripts/sandbox/il_pan/build_cross_species_orthologs.py`:
- Takes `--cds-a` (`Nipponbare` `GCF_034140825.1` CDS FASTA), `--cds-b` (`93-11` `GCA_000004655.2` CDS FASTA), `--parent-a Nipponbare`, `--parent-b 93-11`, and builds a Track-A-compatible `orthologs.tsv` (minimap2 RBH + orthogroup IDs + `CDS_length_bp` + `is_pav` in `{0, 1}` + synteny/paralog multiplicity columns).
- Include `--dry-run` / synthetic mini-FASTA unit test so it runs in seconds offline; also record exact NCBI RefSeq/GenBank CDS URLs for `GCF_034140825.1` and `GCA_000004655.2` in the report.
- **STRICTLY ZERO-LOOK**: Do NOT download `PRJDB14723` FASTQs, do NOT run Salmon on `PRJDB14723`, and do NOT generate `HELDOUT-SIM-01` FASTQs yet (only test `simulate_divergent_il_rnaseq.py` on a tiny synthetic mini-fixture in `tests/test_sim_generator.py`).

## Verification & Delivery
1. Add unit tests in `tests/test_sim_generator.py` verifying: deterministic seed reproducibility, disjoint `DEV-SIM-01` vs `HELDOUT-SIM-01` gene splits, `DEV-SIM-01` zero `M1–M5` strata, `HELDOUT-SIM-01` `M1–M4` tags + `M5-ON/OFF` toggle, `6 vs 6` DEG labels, `50%` true-zero `BB` wild PAVs, and rice ortholog builder mini-fixture output schema.
2. Run `pytest tests/test_sim_generator.py` + full `pytest` + `scripts/verify/preflight_selfaudit.py --report tasks/inbox/T25b_m2_simulator_and_rice_orthologs/REPORT_T25b.md`.
3. Deliver `REPORT_T25b.md`, `metrics.json`, and draft `M2_sim_lock_receipt.json` under `tasks/inbox/T25b_m2_simulator_and_rice_orthologs/`.
