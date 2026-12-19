# T26b: Real Rice `Nipponbare × 93-11` Ortholog Table (`G5` Prep) & Salmon `InfRV` Extractor

- **Assignee**: `pc-zcode` (ZCode)
- **Role**: Builder
- **Prerequisite**: `git pull origin main` (includes frozen `BENCHMARK_PROTOCOL.md` v1.3-final, verified `T25a/T25b`, and sealed `tasks/verified/M2_sim_lock_receipt.json`).
- **Write Scope (Zero Conflict with T26a & T26c)**:
  - `scripts/sandbox/il_pan/extract_salmon_infrv.py` (new standalone CLI + library)
  - `scripts/sandbox/il_pan/build_cross_species_orthologs.py` (minor refinements only if needed for real NCBI rice CDS headers)
  - `tests/test_extract_salmon_infrv.py` (new test suite)
  - `tasks/inbox/T26b_rice_orthologs_and_infrv/` (`REPORT_T26b.md`, `metrics.json`, lightweight rice ortholog summary JSON/TSV; do NOT commit large raw `.fna.gz` CDS files!)
  - **STRICT ZERO-LOOK REDLINE**: Do NOT download `PRJDB14723` FASTQs/SRAs, do NOT run Salmon on `PRJDB14723`, and do NOT touch `BENCHMARK_PROTOCOL.md`, `scripts/sandbox/sim/`, `score_comparability.py`, or `tasks/verified/`.

## Objectives

### Part 1: Real Rice `Nipponbare × 93-11` Ortholog Table (`G5` Engineering Prerequisite)
1. Download the two official NCBI rice CDS FASTA files verified in `T25b` into a local scratch directory outside git:
   - `Nipponbare` (`GCF_034140825.1`): `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/034/140/825/GCF_034140825.1_ASM3414082v1/GCF_034140825.1_ASM3414082v1_cds_from_genomic.fna.gz`
   - `93-11` (`GCA_000004655.2`): `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/004/655/GCA_000004655.2_ASM465v1/GCA_000004655.2_ASM465v1_cds_from_genomic.fna.gz`
2. Inspect real NCBI `cds_from_genomic.fna.gz` header formatting (longest-isoform-per-gene collapsing + chromosome/coordinate extraction) and ensure `build_cross_species_orthologs.py` handles real NCBI rice CDS cleanly.
3. Build the real `Nipponbare × 93-11` `orthologs.tsv` (using `minimap2` if installed in WSL/local, or clearly documenting the exact runnable command + verifying isoform collapsing & schema on real headers if `minimap2` is unavailable).
4. Smoke-verify that `build_dual_parent_pantranscriptome.py --parent-a Nipponbare --parent-b 93-11` consumes the generated rice table cleanly (metadata/index-map check only; zero FASTQ).
5. Record exact input SHA-256 hashes, gene/orthogroup/tier/`is_pav`/cross-chromosome counts in `tasks/inbox/T26b_rice_orthologs_and_infrv/rice_ortholog_summary.json` (and commit compressed `rice_nipponbare_9311_orthologs.tsv.gz` only if <= 3 MB; otherwise keep local and record SHA-256 + reproducible build command).

### Part 2: Standalone Salmon Bootstrap → `InfRV` Extractor (`scripts/sandbox/il_pan/extract_salmon_infrv.py`)
Create a clean, standard-library + `numpy`/`pandas` CLI tool that reads a directory of `Salmon quant --numBootstraps N` outputs (`quant.sf`, `aux_info/meta_info.json`, `aux_info/bootstrap/bootstraps.gz`) and computes:
- Canonical `Swish` `InfRV = max(0, (var - mean) / (mean + 5)) + 0.01`
- Secondary inferential uncertainty metrics: `boot_mean`, `boot_var`, `boot_cv = sd / (mean + 1)`
- Optional transcript-to-gene/orthogroup aggregation (`--tx-map` TSV)
- Outputs tidy long table (`sample_id, gene_id, NumReads, TPM, InfRV_mean, InfRV_var, InfRV, boot_cv`) directly compatible with `evaluate_comparability_benchmark.py` and `T26a`'s `score_comparability.py`.

## Verification & Delivery
1. Add unit tests in `tests/test_extract_salmon_infrv.py` (including synthetic `bootstraps.gz` binary double round-trip test, exact `InfRV` formula verification, `num_bootstraps` mismatch fail-fast, and real NCBI rice header parsing test).
2. Run full `pytest` and `scripts/sandbox/qc/preflight_selfaudit.py --report tasks/inbox/T26b_rice_orthologs_and_infrv/REPORT_T26b.md`.
3. Commit and push to `main`.
