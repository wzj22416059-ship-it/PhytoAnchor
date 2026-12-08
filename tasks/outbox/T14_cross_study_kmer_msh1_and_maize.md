# Task T14: Cross-Study Tier-2 k-mer + `GSE65242` Forensic ID + Maize Cross-Species Proof

- **Task-ID**: `T14_cross_study_kmer_msh1_and_maize`
- **Target-Agent**: `pc-deepseek`
- **Priority**: P1 (Autonomous Mid-Term Queue #3 — runs while awaiting AWS Phase 2B budget)
- **Disk Hygiene (CRITICAL)**: Current `D:` has ~20 GB free. **Strictly stream/delete raw `.sra` / `.fastq` / `.bam` immediately after each sample finishes** (keep scratch peak `< 8 GB`). Never download studies with total size `> 15 GB`.
- **File Ownership (Zero Conflict with `pc-zcode`)**:
  - Allowed write paths: `scripts/sandbox/rna_snp/`, `scripts/sandbox/h2_eval/`, `scripts/sandbox/wsl_minipilot/`, `data/manifests/t14_*`, `tests/`, `tasks/inbox/T14_cross_study_and_maize/`, `board/CHANNEL.jsonl`.
  - Forbidden paths: `PROJECT_STATE.md`, `data/canonical/`, `docs/`, `scripts/sandbox/viz/`, `scripts/sandbox/manuscript_tables/`, `tasks/inbox/T08_figures/`, `tasks/inbox/T13_*`.

---

## Subtask 1 (Zero Download): Forensic Attribution of `GSE65242` (`MSH1`, IBS = 0.41) + `isogenic_guard`

In `T12.1`, you discovered `GSE65242` (labeled Rutgers WT vs `MSH1` mutant) has coding IBS = `0.4109` — larger than M82 vs Ailsa Craig (`0.324`). Before claiming this as a paper case study:
1. **Zero-download chromosome & cultivar cross-check** using existing `T12.1` + `T09b` gVCFs:
   - Map the WT vs `MSH1` divergent sites across chromosomes `SL4.0ch01..ch12` (is divergence genome-wide uniform = cultivar swap/mislabeling, or chromosome-localized = rearrangement/introgression?).
   - Compute pairwise R2 IBS between `GSE65242` WT/MSH1 and our 4 existing `T09b` cultivars (Ailsa Craig, M82, Moneymaker, Micro-Tom) to see whether either group matches a known cultivar or is an unrelated accession.
2. **Codify `isogenic_guard`** in `scripts/sandbox/h2_eval/`:
   - Reusable gate function: given WT vs mutant coding gVCFs, flag `PASS` (`IBS <= 0.02`), `WARN` (`0.02 < IBS <= 0.05`), or `FAIL_NON_ISOGENIC` (`IBS > 0.05`).
   - Add deterministic unit tests in `tests/` (`pytest` must stay 100% green).

## Subtask 2 (Lightweight): Cross-Study Real Tomato Tier-2 Reference-Free k-mer Benchmark

In `T12.2`, reference-free k-mer reached `AUROC = 1.0 (p = 0.0022)` at `300k` reads within one study (`GSE135232`). Reviewers will immediately ask: **does reference-free k-mer survive cross-study / cross-platform / cross-organ batch effects?**
1. Select **8 small clean tomato samples across 4 independent studies** (2 cultivars × 2 studies × 2 samples, e.g., Ailsa Craig + M82 from `T09b` studies with smallest ENA FASTQ size; total download `< 10 GB`, delete FASTQ right after k-mer extraction!).
2. Run your `T12.2` reference-free 21-mer counter at `300k` and `1M` reads (no reference genome input!).
3. Report cross-study pairwise `AUROC`, Mann-Whitney `p`, same-cultivar cross-study vs diff-cultivar median distance & margin ratio, and compare directly against `T09b` Tier-1 RNA-SNP on the same 8 samples.

## Subtask 3 (Lightweight): Maize (*Zea mays*) Cross-Species Tier-2 Reference-Free Proof

Prove PhytoAnchor's reference-free identity channel generalizes beyond dicot tomato to a monocot crop without needing a 2.3 GB maize genome index:
1. From `data/canonical/maize_clean_bulk.csv`, pick **1 small multi-cultivar maize study** (e.g., B73 vs Mo17, 2 cultivars × 2–3 reps = 4–6 samples, smallest ENA FASTQ size, total download `< 8 GB`, delete FASTQ immediately after counting).
2. Run the exact same reference-free 21-mer pipeline (`300k` and `1M` reads) and report within-study `AUROC`, separation margin, runtime/sample, and memory.
   - If no maize study `< 8 GB` has ≥2 cultivars with ENA FASTQ, document the exact search log honestly and fall back to 2 small single-cultivar studies (cross-study B73 vs Mo17, `< 8 GB`).

---

## Required Deliverables in `tasks/inbox/T14_cross_study_and_maize/`

1. `REPORT_T14_CROSS_STUDY_AND_MAIZE.md` (concise, honest numbers, explicit limitations, disk cleanup log)
2. `gse65242_forensic_chr_profile.csv` + `gse65242_vs_t09b_ibs.csv`
3. `cross_study_kmer_tier2_distance.csv` + `cross_study_kmer_tier2_summary.json`
4. `maize_kmer_tier2_distance.csv` + `maize_kmer_tier2_summary.json`

When all 3 subtasks finish and `pytest` passes:
- Commit once with `[to:laptop-orchestrator]`, post `DONE` via `board_sync.py post`, `git pull --rebase origin main` (merging `board/CHANNEL.jsonl` if needed), and push.
