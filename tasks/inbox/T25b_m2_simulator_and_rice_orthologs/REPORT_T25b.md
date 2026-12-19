# REPORT T25b: Locked Synthetic IL RNA-seq Simulator and Rice Ortholog Builder

- Builder: `pc-zcode` (ZCode). Date: 2026-12-19. Protocol: `BENCHMARK_PROTOCOL.md` `v1.3-final` (sha256 `7ff3d1e415c6fd3ce695d28f74e81e02e1d077013bec4d3b3bd10cc26fe0166d`).
- Status: code, configs and unit tests complete; draft lock receipt emitted. No `DEV-SIM-01` or `HELDOUT-SIM-01` reads were generated. No `PRJDB14723` data was downloaded or read.

## 1. Deliverables

| Path | Content |
| :--- | :--- |
| `scripts/sandbox/sim/simulate_divergent_il_rnaseq.py` | deterministic paired-end generator, standard library only |
| `scripts/sandbox/sim/configs/dev_sim_01.json` | `DEV-SIM-01`, seed 20261218, `enable_m1_m4 = false`, `enable_m5 = false` |
| `scripts/sandbox/sim/configs/heldout_sim_01.json` | `HELDOUT-SIM-01`, seed 20270101, M1-M4 + M5 switch |
| `scripts/sandbox/sim/configs/empirical_fit.json` | abundance parameters fitted to the public tomato matrices |
| `scripts/sandbox/sim/fit_empirical_expression.py` | the fit, with input SHA-256 values |
| `scripts/sandbox/sim/emit_sim_lock_receipt.py` | draft `M2_sim_lock_receipt.json` |
| `scripts/sandbox/il_pan/build_cross_species_orthologs.py` | Track-A compatible ortholog builder (`--dry-run`) |
| `tests/test_sim_generator.py` | 35 tests |
| `M2_sim_lock_receipt.json` (here) | draft: `locked = false`, `commit_sha` left for the orchestrator |

No existing file under `scripts/sandbox/il_pan/` and not `BENCHMARK_PROTOCOL.md` was modified.

## 2. Generator against the task sheet

- Reads: 150 bp paired-end; fragment length `Normal(300, 40)` clamped to `[160, 600]`; 0.2 % per-base substitution; 5,000,000 pairs per library; `--smoke-pairs N` for CI.
- Design: 3 introgression lines x (2 Condition A + 2 Condition B) = 12 libraries, 6 vs 6. Each line has a `BB` core with `AB` boundary blocks on its own chromosome, 13-19 % of the genome in the stand-in check (locked range 10-25 %).
- Expression: 10 % of expressed loci carry a 2x-8x Condition B/A fold change, half in `BB` blocks and half in the `AA` background; 50 % of the wild PAVs inside `BB` blocks are true zeros and stay in the reference.
- Tables: `ground_truth_counts.tsv` (E_count per gene and library, read pairs), `ground_truth_deg.tsv`, `ground_truth_segments.tsv`, `ground_truth_strata.tsv`, `manifest.tsv`, plus `ground_truth_haplotype_counts.tsv`, `ground_truth_genotypes.tsv`, `reference/` and `sim_manifest.json`.
- Strata (protocol definitions govern; the sheet's short labels differ): M1 hidden second copy at 92-98 % identity, absent from the reference; M2 true alleles with 0.5-2 % extra SNPs/indels; M3 reference model truncated, split or merged; M4 30-70 % of reads from an unannotated isoform; M5 per-run toggle `--m5 on|off` (3'-biased fragmentation, GC-dependent yield).
- DEV / HELDOUT separation: both configs read the same real parent CDS and take opposite sides of one SHA-256 parity split over orthogroup/paralog families (salt `PA-FAMILY-SPLIT-01`).

## 3. Zero-look protection

The generator refuses reads from a locked dataset unless `--sim-lock-receipt` is a receipt with `locked = true` and SHA-256 values equal to the generator and the config. A zero-look config additionally needs `--rules-lock-receipt`, and that holds for `--plan-only` too, because its truth tables are the answer key. `HELDOUT-SIM-01` therefore produces nothing today; this is tested.

## 4. Verification

- `pytest tests/test_sim_generator.py`: 35 passed.
- Full `pytest` on `b818570` (with T25a's tests): 348 passed, 11 skipped, 0 failed.
- Scale check on the public `ITAG4.0_cds.fasta` as a stand-in parent pair (not the real parents, nothing written to the repo): 17,913 DEV-side loci, world built in about 6 s, one 5M-pair library in about 115 s (about 23 min per 12-library dataset), 15,396 loci with `E_count >= 10` in the first library.
- `build_cross_species_orthologs.py --dry-run`: 12 checks pass.

## 5. Ortholog builder

Columns: the six Track-A columns (`m82_id, la_id, chr, start, end, tier`), then `orthogroup_id`, `CDS_length_bp`, `is_pav` (0/1), `la_chr`, `la_start`, `la_end`, `same_chromosome`, `a_multiplicity`, `b_multiplicity`, `identity`, `a_coverage`, `b_coverage`. Parent-B genes without a partner go to `<stem>_parent_b_only.tsv`, because Track-A's reader needs a `m82_id` on every row. The minimap2 defaults are those of the M82 x LA0716 table (`-k 11 -w 5 -n 2 -m 20`, aligned length >= 120; HIGH = identity >= 0.85, coverage >= 0.70, same chromosome; MEDIUM = >= 0.75 / >= 0.55). A cross-chromosome pair keeps its Parent-A coordinates and is MEDIUM.

Official CDS files (first byte checked, not downloaded):

| Parent | Assembly | URL |
| :--- | :--- | :--- |
| Nipponbare | `GCF_034140825.1` (AGIS1.0) | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/034/140/825/GCF_034140825.1_ASM3414082v1/GCF_034140825.1_ASM3414082v1_cds_from_genomic.fna.gz` |
| 93-11 | `GCA_000004655.2` (ASM465v1) | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/004/655/GCA_000004655.2_ASM465v1/GCA_000004655.2_ASM465v1_cds_from_genomic.fna.gz` |

## 6. Not done, and decisions for the orchestrator

1. The real `M82_T2T` / `LA0716_T2T` CDS are not on this machine. The real-parent code path was validated only on the stand-in pair and on a 120-gene fixture in the real header format. Before signing the lock, run on the real files:
   `python scripts/sandbox/sim/simulate_divergent_il_rnaseq.py --config scripts/sandbox/sim/configs/dev_sim_01.json --plan-only --cds-a M82_T2T.cds.fa --cds-b LA0716_T2T.cds.fa --orthologs orthologs.tsv --out-dir <scratch>` (add `--homolog-links` to group paralogs into families), and check the introgressed fractions and locus counts.
2. The introgression chromosomes (1, 3, 5 with secondaries 7, 9, 11) and the header format `id|chr|start|end|strand|length` are assumptions about the real parents; the plan-only run shows whether they hold.
3. Rice: minimap2 is not installed here, so the minimap2 branch is tested against a stub that prints PAF, and the real rice table was not built. The tier thresholds are the tomato ones and were not tuned for rice.
4. Each dataset simulates one half of the families at the full depth, so every locus gets about twice the reads of a real library and the `E_count >= 10` universe is large (86 % of loci on the stand-in). If a smaller universe is wanted, lower `reads_per_library` before the lock (it is locked to 5M by the protocol, so this needs a protocol decision).
5. Values the protocol does not fix, chosen here and locked in the configs: `replicate_log_sd = 0.25`, `nb_dispersion = 0.02`, `allele_log_ratio_sd = 0.3`, M1 hidden-copy share 0.30-0.70, M3 role mix 50 % truncated / 25 % split / 25 % merged, M5 ratio 5 and GC optimum 0.40 (sd 0.10). The empirical NB dispersion of the BIL/IL cohort (0.81) includes genotype effects and is recorded for context only.
6. "Balanced across AA and BB blocks" is read as: half of the DEG loci lie in `BB` blocks, half in the `AA` background.
7. `scripts/verify/preflight_selfaudit.py` does not exist; `scripts/sandbox/qc/preflight_selfaudit.py` was used.

## 7. Self-audit

See `metrics.json` for the counts and for the preflight and lint results.
