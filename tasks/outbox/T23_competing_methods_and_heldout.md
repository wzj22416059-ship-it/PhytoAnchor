# Task T23 (`M3-Prep`): Competing-Methods Matrix & Public `ZERO-LOOK` Held-Out Cohort Screening

- **Task-ID**: `T23_competing_methods_and_heldout`
- **Target-Agent**: `pc-zcode` (Literature & Public-Metadata Scout)
- **Priority**: P1 (Independent background prep for `M2` / `M3` of `BENCHMARK_PROTOCOL.md`)
- **Mode**: **METADATA & LITERATURE ONLY!** Do **NOT** download FASTQs, do **NOT** run Salmon/quantification, and do **NOT** inspect per-gene expression matrices of candidate held-out datasets (they must remain `ZERO-LOOK` until `M2` rules are frozen!).
- **Allowed Write Paths**: `tasks/inbox/T23_competing_methods_and_heldout/` and `board/CHANNEL.jsonl` ONLY.
- **Forbidden**: Do NOT touch `scripts/`, `tests/`, `data/`, `PROJECT_STATE.md`, `README.md`, or `docs/verified_papers.json` directly (propose additions in `proposed_papers.json` only). **NEVER fabricate DOIs, PMIDs, GEO/SRA accessions, or sample sizes — verify every single one via public APIs/web or leave `UNVERIFIED`.**

---

## Subtask 1: Verified Competing-Methods Matrix (`competing_methods_matrix.md`)
Verify exact citations (first author, year, journal, **verified DOI**, code repo/status, license, latest version) and compare against `PhytoAnchor` (`Two-Pass-b` + 3-axis comparability + Risk–Coverage abstention) for:
1. `EMASE` (multi-parent allele/gene/isoform EM)
2. `Terminus` (data-driven grouping of transcriptionally ambiguous transcripts using inferential replicates)
3. `Swish` (nonparametric DE using Salmon inferential replicates / `InfRV`)
4. `sleuth` (kallisto bootstrap inferential variance)
5. `MMSEQ` (allele/isoform expression & collapsing)
6. `WASP` (allele-specific mapping bias removal)
7. `vg mpmap` / `rpvg` (spliced pangenome graph RNA-seq mapping & haplotype transcript quantification)
8. `ASEP` or `MBASED` or `g2gtools` (pick up to 2–3 most relevant allele-specific / diploid-reference tools)
9. Core selective-prediction / Risk–Coverage literature: Geifman & El-Yaniv (2017/2019, SelectiveNet / selective classification) and `E-AURC` / `AURC` papers (verify exact authors, year, venue, DOI).
10. **2024–2026 plant pan-transcriptome / divergent-genome RNA-seq quantification papers** (search Crossref/Europe PMC/PubMed for 3–6 most relevant recent studies; verify they aren't already in `docs/verified_papers.json`).

For each tool, record: `tool | citation_doi | requires_per_line_wgs | handles_paralog_ambiguity | handles_annotation_asymmetry | outputs_abstention_or_risk_score | tested_in_plants | install_feasibility_on_linux (EASY|MEDIUM|HARD) | fair_baseline_role_for_PhytoAnchor`.

Highlight which **1–2 external baselines** are easiest and fairest to install and run side-by-side in `M2` (e.g., `Terminus` + `Salmon --numBootstraps` `InfRV`, and/or `rpvg` if feasible).

## Subtask 2: Public `ZERO-LOOK` Held-Out Dataset Screening (`heldout_candidates.tsv`)
Screen and verify **real, open-access** public datasets (GEO/BioProject/SRA/ENA accessions, exact read layout PE/SE, library count, total SRA GB estimate, library prep if stated, and exact availability/URL of **both** parental reference genomes/CDS FASTAs + GFF3s):

1. **`HELDOUT-PUB-TOM-01` (Public *Solanum* interspecific F1 ASE and/or IL/BIL)**:
   - Find 2–3 candidates (e.g., *S. lycopersicum* M82/AC/Heinz × *S. pennellii* LA0716 / *S. pimpinellifolium* LA1589 / *S. habrochaites* LA1777, ideally multi-stage or with ≥6–12 paired-end libraries and open FASTQs on SRA/ENA or AWS ODP).
   - Also check `data/manifests/tomato_wave2_trichome_pericarp_il_srr_resolved.csv` to identify the `il_bil` subset (`n = 110`) BioProjects (metadata only — report BioProject list & sample counts, zero downloads) to avoid accidental duplication.
2. **`HELDOUT-PUB-CROSS-01` (Compact non-tomato divergent-parent plant benchmark, `n = 6–12` libraries)**:
   - Find 2–3 candidates with **both** parental high-quality/T2T reference genomes & CDS publicly downloadable:
     - Priority A: **Rice** (*Oryza sativa* *indica × japonica*, e.g. `MH63 × ZS97` or `Nipponbare × 93-11` F1 or CSSL/RIL, PE RNA-seq).
     - Priority B: ***Arabidopsis thaliana*** (e.g. `Col-0 × Ler-0` or `Col-0 × Cvi-0` F1/RIL, PE RNA-seq).
     - Priority C (optional): **Maize** (`B73 × Mo17` F1, PE RNA-seq) or **Cucumber / Pepper**.
   - Propose **one recommended compact `6–12` library panel** (total SRA ideally `<= 30 GB`, quick to run on desktop or AWS `us-east-1` for `< $2`) and provide a draft `recommended_cross_species_manifest.csv` (`gsm/sample_id, srr, bioproject, tissue, genotype, layout, sra_gb_est, parent_a, parent_b`).

---

## Required Deliverables (`tasks/inbox/T23_competing_methods_and_heldout/`)
1. `REPORT_T23_METHODS_AND_HELDOUT.md` — executive comparison + recommended external baseline(s) + recommended `HELDOUT-PUB-TOM-01` & `HELDOUT-PUB-CROSS-01` panels (must explicitly confirm **zero FASTQs downloaded & zero expression matrices inspected**). Must pass `preflight_selfaudit.py --report`.
2. `competing_methods_matrix.md` & `competing_methods_matrix.tsv`.
3. `proposed_papers.json` (same schema as `docs/verified_papers.json`, every DOI live-verified via Crossref/Europe PMC).
4. `heldout_candidates.tsv` & `recommended_cross_species_manifest.csv`.

Commit ONLY `tasks/inbox/T23_competing_methods_and_heldout/` (+ optional `board/CHANNEL.jsonl` post) on top of `origin/main` (if pushing, use `git pull --rebase origin main` first) and reply with the 4-line closing block.
