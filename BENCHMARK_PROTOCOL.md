# PhytoAnchor Benchmark & Pre-Registration Protocol (`M0`)

- **Protocol ID**: `PA-PROTO-M0`
- **Version**: `v1.3-final` (closes final P0s from both Independent Checker #1 GPT and Independent Checker #2 Claude)
- **Date**: `2026-12-19`
- **Base Repository Commit**: `d3abfb9` (`main`, incorporating `T22` `0d6b2ad`, `T24` `8f7e525`, and `T23` `d3abfb9`)
- **Status**: `FINAL CANDIDATE — READY FOR COMMIT & EXTERNAL FROZEN RECEIPT`
- **Public-Safe Scope**: Contains zero unpublished local file paths, sample secrets, or private line identities; internal-to-anonymized dataset mappings are maintained strictly off-repository.
- **Commit-Before-Freeze & Amendment Rule (`P0-5` Fix)**: Upon sign-off, `BENCHMARK_PROTOCOL.md` (along with pending `tasks/verified/T20..T24` receipts and `PROJECT_STATE.md`) **must be committed to Git first**. Immediately afterward, a separate external freeze receipt (`tasks/verified/M0_protocol_freeze_receipt.json`) records that **exact commit SHA** (which actually contains this file) and this file's `SHA-256`. Every post-freeze change **must** bump the version number, log the rationale in Section 10, and remain visible in Git history.
- **Factual Prior-Inspection Attestation (`P1-5` Fix)**: Prior to `M0` (`2026-12-17/18`), preliminary local deliverables for `DEV-REAL-IL-01` (including aggregate error tables and 2 named genes) were inspected when prototyping the provisional `Pass-2b` ablation; therefore `DEV-REAL-IL-01` is **permanently disqualified** as a held-out set and restricted strictly to `DEVELOPMENT / DIAGNOSTIC` use. During `M0` `v1.0–v1.2` drafting itself, no additional per-gene error files were opened, and no `ZERO-LOOK` held-out dataset has ever been quantified or inspected.

---

## 1. Three-Project Boundary Lock

| Project | Visibility | Audience | Primary Deliverable | Status in Current Cycle |
| :--- | :--- | :--- | :--- | :--- |
| **PhytoAnchor** | Public GitHub repo | Plant genomics & RNA-seq community | Reproducible software + method benchmark & manuscript | **Primary focus (M0–M3)** |
| **Solanum Atlas** | Strictly private | PI & laboratory | Gene-coordinate index + lightweight material/seed table | **Minimal only (M4, ≤5% effort)** |
| **Evolutionary Regulatory Divergence Studies** | Private until publication | Plant biology community | Mechanism & evolution papers | **Deferred / decoupled** (internal loci strictly private stress tests unless separately cleared by PI) |

### What `PhytoAnchor` Claims vs. Explicitly Does NOT Claim

| Explicitly Claimed (Target Scope) | Explicitly NOT Claimed (Out of Scope) |
| :--- | :--- |
| In genetically divergent plant genomes without per-line WGS assemblies and with asymmetric annotations, quantify **when** an expression measurement is comparable—and **when to abstain**. | Does **not** invent a new NB-EM read-quantification engine to replace `Salmon`, `kallisto`, `EMASE`, or `Terminus`. |
| Provide RNA-seq-only, genotype-matched two-pass reference conditioning (proposed `Two-Pass-b`, to be implemented cleanly in tracked `scripts/sandbox/il_pan/` in `T25`) on mosaic `AA/BB` introgression lines, while separating genotype identity from expression reliability. | Does **not** claim unconditional full-universe Pearson superiority over a single-parent reference (indeed, on `DEV-REAL-IL-01` introgressed `chr12`, provisional `Two-Pass-b` currently trails single-parent `M82`, `0.88703` vs. `0.91813`). |
| Provide an orthogonal **3-axis comparability schema**, multi-label reason flags, a leakage-free `(gene, sample)` single-gene reliability score `q_direct(g, s)` (plus optional `q_group`), and dual-table output separating directly comparable genes from loci warranting independent study. | Does **not** claim that pure F1 hybrids (`AB` genome-wide) test `Two-Pass-b` reference conditioning (on pure F1, `Two-Pass-b` is structurally identical to Naive Dual-Parent; F1 sets test `q_direct` and 3-axis comparability only). |
| Provide study-level co-expression Evidence Cards with explicit support tiers (`GOLD–CONFLICT`) and abstention/conflict flags. | Does **not** claim that an individualized WGS assembly provides noiseless ground-truth `E_{h,s}`, nor establish causal *cis*-regulation, short-read TSS, or selection. |

---

## 2. Core Scientific Question, Measurement Model & Contribution Ladder

### Core Question
> **When is gene expression comparable across genetically divergent plant genomes?**

Three progressive levels: (1) **Detectability** (captured vs. structurally absent from reference), (2) **Quantification accuracy** (free of severe cross-mapping or reference/length distortion), and (3) **Measurand equivalence** (same biological entity: 1:1 ortholog vs. 1:many / many:many paralog expansion vs. PAV).

### Measurement-Matrix Formulation
Observed counts `Y_{g,s,r}` for gene `g`, sample `s`, and reference/pipeline `r` are modeled as:

$$Y_{g,s,r} \sim \operatorname{NB}(\mu_{g,s,r}, \phi_g), \qquad \mu_{g,s,r} = L_s \sum_h M_{ghsr} E_{h,s}$$

- **Phase 1–2 (Identity / QC / Tissue)**: audits sample state `s` and library scaling `L_s`.
- **Phase 3A (`il_pan`, proposed `Two-Pass-b`)**: conditions `r` on RNA-seq-inferred `AA/AB/BB` segments on mosaic IL/BILs and scores measurand/allocation comparability via `(homology_class, measurement_quality, comparison_action, q_direct)`.
- **Phase 3B (Evidence Cards)**: quantifies cross-study reliability (`r_within_shrunk`, heuristic `r_within_lcb90`, `GOLD–CONFLICT`).

### Differentiation from Existing Methods (`T23` Verified Matrix)
Per `tasks/inbox/T23_competing_methods_and_heldout/competing_methods_matrix.md` (`12` tools, `25` live-verified DOIs), `EMASE`, `MMSEQ`, `rpvg`, and `Terminus` address read-allocation ambiguity earlier than `PhytoAnchor`, and recent plant pan-transcriptomes merge multi-genome models into one index; **none** explicitly scores cross-genome annotation asymmetry and measurand equivalence or links them to Risk–Coverage abstention (only `Salmon` `InfRV` directly outputs a per-transcript risk score). `E-AURC` follows Geifman, Uziel & El-Yaniv (`arXiv:1805.08206`, p. 4).

### Contribution Ladder (No Premature Journal Targeting)

| Level | Description | Target Status |
| :--- | :--- | :--- |
| **L1** | Convenient plant RNA-seq integration pipeline | Foundation |
| **L2** | Reference-bias-aware quantification for plant introgression lines *(note: `DEV-REAL-IL-01` `chr12` Pearson `0.88703` vs. `M82` `0.91813` is currently unfavorable to an unconditional `L2` claim)* | Conditional foundation (diagnostic + PAV recovery) |
| **L3** | Principled 3-axis framework determining **which** expression comparisons are valid under divergence and annotation asymmetry (plus dual-table output) | **Primary target** |
| **L4a** | **Selective risk ranking**: `q_direct(g, s)` ranks single-gene quantification risk better than naive and inferential-uncertainty baselines (`B0–B3`) on held-out data (including out-of-reference mismatch regimes) | **Primary target** |
| **L4b** | **Probability calibration**: calibrated probability of `R_{g,s} = 1[|Δ_{g,s}| < 1.0]` evaluated via reliability diagram, Brier score, and ECE | **Optional secondary target** |
| **L5** | Demonstrating systematic bias in previously published comparative plant transcriptomics studies | **Bonus only** |

---

## 3. Truth-Type Taxonomy

| Truth Class | What It Directly Validates | What It Cannot Alone Prove |
| :--- | :--- | :--- |
| **T-GENO** (WGS-confirmed introgression segments) | Genotype (`AA/AB/BB`), breakpoint coordinates, parental origin | True transcript abundance `E_{h,s}` |
| **T-SILVER** (Individualized WGS assembly + predicted CDS reference) | Mapping environment closer to the individual's true sequence | Noiseless `E_{h,s}` (vulnerable to annotation omission/splitting/merging) |
| **T-SIM** (Simulated reads with planted `E_{h,s}`, including out-of-reference mismatch regimes) | Exact quantification error, cross-mapping leakage, LFC error, Risk–Coverage ranking & calibration | Full biological complexity of real libraries |
| **T-ORTH** (Orthogonal experimental assay, e.g., qPCR / spike-in / long-read) | Independent abundance for targeted loci | Genome-wide error distribution |
| **T-REP** (Independent external RNA-seq cohort, e.g., `GSE151451` or public F1 replicates) | Reproducibility, replicate consistency, assignment behavior, cross-cohort concordance | Direct true-abundance error `|Ê_g - E_g|` (F1 ASE ≠ 1:1 may be genuine *cis* regulation) |
| **T-PHENO** (Confirmed genetic/physiological phenotype) | Downstream biological consistency | Gene-level quantification accuracy |

---

## 4. Prior-Exposure Disclosure & Dataset Partition

### Prior-Exposure Disclosure (Before `M0` Freeze)
1. **`DEV-REAL-IL-01`** (`n_genotypes = 1`, `n_libraries = 12` replicate libraries of a single homozygous single-chromosome *S. lycopersicum × S. pennellii* IL + individualized WGS CDS `33,448` vs. `M82_T2T` `35,514`): prior to `M0` (`2026-12-17/18`), preliminary 6-arm aggregate tables (`M82`-indexed common subset `19,252` genes, `771` introgressed-chromosome genes; provisional `Two-Pass-b` introgression-chromosome median Pearson `0.88703` / Spearman `0.95169` vs. single-parent `M82` `0.91813`) and `2` named genes were inspected during local ablation prototyping. **Provenance note (`P1-6`)**: `0.88703` was generated by an untracked local ablation script outside tracked `scripts/sandbox/il_pan/`; `T25` will re-implement `Two-Pass-b` inside tracked `scripts/sandbox/il_pan/` with unit tests and re-run cleanly. **Effective genotype sample size (`P1-7`)**: `n_genotypes = 1` (`12` libraries), NOT 12 independent genotypes. Permanently restricted to `DEVELOPMENT / DIAGNOSTIC` use.
2. **`PARTIAL-REAL-IL-01`** (`n = 30` full-depth IL cohort, `TrackA_MGI30_full_il_pan`): previously inspected for genotype segmentation, background mixture (`chr06 + chr11`), and `10/10` introgression-chromosome wild PAV presence; never inspected for `Two-Pass-b`, 3-axis comparability, or Risk–Coverage.
3. **`EXT-PUB-TOM-01` (`PRJNA1348326`, Zhao et al. 2026 companion study, `M82 × LA0716` F1 + parents)**: study-level prior exposure of 43 published target-gene ASE summaries in a separate biology project; `PhytoAnchor` has never touched `PRJNA1348326` FASTQs (`0` overlap with `data/manifests/`). Designated **`PRIOR-EXPOSED EXTERNAL VALIDATION`** (43 exposed genes quarantined; non-43 supplementary with disclosure). Note (`P1-1`): F1 hybrids are genome-wide `AB`, so `Two-Pass-b` equals Naive Dual-Parent here; evaluates `q_direct` / 3-axis comparability only.
4. **`PUB-COEXPR-260`** (`260/272 PASS`, `64` canonical studies) and **`PUB-COEXPR-EXT-GSE151451`** (`n = 507` fruit-pericarp BIL/IL counts): used in `T15–T20`; `GSE151451` is strictly external replication, and `40` `GSE151451` GSMs in Wave-2 are hard-excluded (`T24` `8f7e525`).

### Dataset Partition & Visibility Table

| Dataset ID | Description | Truth Class | Prior Exposure | Permitted Role & Allowed Endpoints | Public Repo? |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `DEV-REAL-IL-01` | Internal `n_genotypes = 1` (`n_libraries = 12`) homozygous single-chr IL + individualized WGS CDS (`33,448` CDS) | `T-GENO` + `T-SILVER` | Preliminary tables + 2 genes seen (`2026-12-17/18`) | **Dev / Diagnostic**: tests `Two-Pass-b` conditioning (`AA/BB` mosaic), `H1–H6` gap audit, reverse audit | Anonymized metrics only after PI clearance; raw data strictly private |
| `DEV-SIM-01` | Synthetic PE reads from real `M82_T2T` + `LA0716_T2T` CDS (`seed_dev = 20261218`, dev gene families, mosaic `AA/AB/BB` ILs; **strictly excludes `M1–M5` reference-mismatch regimes**) | `T-GENO` + `T-SIM` | None | **Dev / Calibration**: fit rule weights for `q_direct` (and optional `L4b`) | Generator script + seed public |
| `PARTIAL-REAL-IL-01` | Internal `n = 30` full-depth IL cohort (incl. mixed-control gradient) | `T-GENO` (RNA-derived) | Genotype/PAV summary seen | **Secondary diagnostic**: mosaic `AA/BB` + mixture sensitivity (NOT `ZERO-LOOK`) | Strictly private |
| `HELDOUT-SIM-01` | Independent synthetic PE benchmark (`seed_heldout = 20270101`, **held-out gene families, mosaic `AA/AB/BB` ILs, AND 5 locked reference-mismatch stress regimes**) | `T-GENO` + `T-SIM` | **ZERO-LOOK** | **Primary `ZERO-LOOK` held-out** for exact abundance error, `Two-Pass-b` conditioning, `L3`, `L4a`, `L4b`, and LFC secondary endpoint | Generator script + seed public (one-shot run after rule lock) |
| `HELDOUT-PUB-CROSS-01` | `PRJDB14723` rice `Nipponbare × 93-11` reciprocal F1 (`6` PE libraries, `37.01 GB`: `4` diploid `7 dap` embryo `23.75 GB` = `2` replicate pairs; `2` triploid `7 dap` endosperm `13.26 GB` = `1` per direction; `93-11` `GCA_000004655.2` `N50 = 23 kb`) | `T-GENO` / `T-REP` | **ZERO-LOOK** (conditional) | **Conditional `ZERO-LOOK` cross-species validation** (`q_direct` / 3-axis only; F1 `AB` cannot test `Two-Pass-b` conditioning). Replicate consistency strictly on `2n` embryo (`4` libs); `3n` endosperm (`n = 1` per direction) strictly descriptive `2:1` ploidy/`GENOTYPE_UNCERTAIN` check | Public accessions + scripts (`recommended_cross_species_manifest.csv`) |
| `EXT-PUB-TOM-01` | `PRJNA1348326` (`M82 × LA0716` F1 + parents, `12`-BioSample panel, `91.05 GB` largest run each; parents kept in validation) | `T-GENO` / `T-REP` | **Prior-exposed at study level** (43 target genes) | **Prior-exposed external validation** (`q_direct` / 3-axis & parental-vs-F1 consistency only; observable endpoints) | Public accessions + scripts (`recommended_tomato_f1_panel.csv`) |
| `PUB-COEXPR-WAVE2` | Incoming AWS Wave-2 (`409` resolved minus `40` hard-excluded `GSE151451` = **`369` eligible resolved GSMs**: `34` trichome, `265` pericarp, `70` IL/BIL; pre-QC ceiling `260 + 369 = 629`) | `T-REP` | **ZERO-LOOK** | Prospective Phase 3B Evidence Card expansion (and eligible non-`GSE151451` ILs available for secondary `Two-Pass-b` diagnostics) | Public manifest + derived cards |
| `PUB-COEXPR-EXT-GSE151451` | `n = 507` independent fruit-pericarp BIL/IL counts | `T-REP` | Used in `T18–T20` | External replication only (never pooled; report direction agreement + `|r| >= 0.3`) | Public (`data/pilot_260/`) |
| `STRESS-INTERNAL-LOCI` | Private biologically challenging loci | `T-ORTH` / `T-PHENO` (partial) | Known internally to PI | **Internal stress-test only**; zero default inclusion in public repo/manuscript | **Strictly private** |

### Locked `HELDOUT-SIM-01` Generator Specification, DEG Design & Anti-Circularity (`P0-3` / Claude #2, #4 Fixes)
- **Read & library geometry**: `150 bp` paired-end reads; fragment length `Normal(300, 40)` clamped to `[160, 600] bp`; uniform random base substitution error `0.2%`; `5,000,000` read pairs per library (matching PhytoAnchor's 5M standard; sensitivity check at `15M`); `12` simulated mosaic IL libraries spanning `3` distinct introgression chromosome configurations (`4` libraries each: `AA` background + `BB` homozygous introgression + `AB` heterozygous boundary blocks, with `10%–25%` of genome introgressed).
- **Explicit DEG contrast design (for `G4` true-DEG retention & LFC secondary endpoint)**: Within each of the `3` introgression configurations (`4` libraries each), assign **`2` libraries to Condition A and `2` libraries to Condition B** (`6` Condition A vs. `6` Condition B overall), planting true `2×–8×` `B/A` fold changes on `10%` of expressed loci (balanced across `AA` and `BB` blocks).
- **Expression & gene-family split**: True abundances `E_{h,s}` sampled from empirical tomato fruit/leaf log-normal/NB count distributions (with `50%` true-zero wild PAVs inside `BB` blocks). `DEV-SIM-01` contains **NONE of `M1–M5`** (clean reference-matched simulation only); `HELDOUT-SIM-01` holds out **completely disjoint orthogroup/paralog families** from `DEV-SIM-01` and uses independent seed `20270101`.
- **Five Reference-Mismatch Regimes (Anti-Circularity Requirement)**: Four **gene-level strata (`M1–M4`)** plus one **global simulation toggle (`M5-ON` vs. `M5-OFF` paired runs, since coverage bias acts on all transcripts)**:
  1. **M1 (Unannotated extra paralog copy, gene stratum)**: 3% of held-out loci receive a real expressed second copy (`92%–98%` identity) in the read-generating transcriptome that is **absent** from the reference index;
  2. **M2 (Non-parental sequence divergence, gene stratum)**: 10% of introgressed/background alleles carry `0.5%–2.0%` extra SNPs/indels relative to the reference parent CDS;
  3. **M3 (Structural annotation error, gene stratum)**: 5% of reference CDS models are truncated (`20%–50%` 5'/3' loss) or artificially split/merged relative to the true transcript;
  4. **M4 (Unmodeled isoform / retained intron, gene stratum)**: 5% of expressed loci emit `30%–70%` reads from an unannotated retained-intron or exon-skipped isoform;
  5. **M5 (Global non-uniform positional/GC coverage bias, paired cohort toggle)**: run full `HELDOUT-SIM-01` twice—`M5-ON` (3'-biased fragmentation + GC amplification bias, primary) vs. `M5-OFF` (uniform coverage, paired sensitivity).

### Two-Stage Lock Receipts (Simulator + Rules)
1. **Before `DEV-SIM-01` tuning begins**: Commit simulator generator code and parameter configs for `DEV-SIM-01` and `HELDOUT-SIM-01`, recording their commit SHA and file SHA-256s in `tasks/verified/M2_sim_lock_receipt.json`.
2. **Before running any evaluator on `HELDOUT-SIM-01` or `HELDOUT-PUB-CROSS-01`**: Commit finalized rule code, config, and evaluator to Git; record commit SHA and file SHA-256s (plus reference to `M2_sim_lock_receipt.json`) in `tasks/verified/M2_rules_lock_receipt.json`; evaluate each `ZERO-LOOK` set **once** and archive raw outputs verbatim. Any bugfix rerun increments `eval_count` and demotes the label to `RE-EVALUATED (bugfix)`.

---

## 5. Three-Axis Comparability Schema & `(gene, sample)` Reliability Scores (`v1.2`)

### Orthogonal Axes

| Axis | Canonical Enum Values | Question Answered |
| :--- | :--- | :--- |
| `homology_class` | `ONE_TO_ONE`, `ONE_TO_MANY`, `MANY_TO_MANY`, `PAV`, `UNRESOLVED` | What biological entity is being compared? |
| `measurement_quality` | `HIGH`, `MODERATE`, `LOW`, `UNRESOLVED` | How reliably can reads be assigned and quantified here? |
| `comparison_action` | `DIRECT`, `GROUP_ONLY`, `PRESENCE_ONLY`, `ABSTAIN` | How should downstream analysis use this value? |

### Multi-Label `reason_flags` (Comma-Separated, Non-Mutually-Exclusive)
- **Core 6**: `ANNOTATION_ASYMMETRY`, `PARALOG_AMBIGUITY`, `REFERENCE_BIAS`, `INSUFFICIENT_COVERAGE`, `GENOTYPE_UNCERTAIN`, `TRANSCRIPT_STRUCTURE_DIFFERENCE`.
- **Auxiliary 3**: `DUPLICATE_CDS`, `LOW_MAPPING_LIBRARY`, `MISSING_IN_SINGLE_REF`.

### Granularity & Decoupled Reliability Scores (`P0-1`, `P0-2` Fixes)
- **Scoring unit (`P0-2`)**: Every score and action is assigned at the **`(gene g, sample s)`** level (reflecting sample-specific depth, `InfRV`, and `AA/AB/BB` genotype state). When cohort-level gene summaries are reported, they use the median `q_direct(g, s)` across samples.
- **`q_direct(g, s) ∈ [0, 1]` (Primary M2 score)**: Monotonic reliability score for using the **single-gene expression estimate directly** (`1 - q_direct(g, s)` is the predicted single-gene risk rank). Strictly decoupled from `comparison_action` confidence.
- **`q_group(g, s) ∈ [0, 1]` (Optional secondary score)**: Reliability score for the **pre-fixed orthogroup-sum estimate** (`GROUP_ONLY`).
- **Action-Specific Evaluation Targets**: `DIRECT` → single-gene error & `q_direct` Risk–Coverage (`L4a`); `GROUP_ONLY` → pre-fixed orthogroup-sum error; `PRESENCE_ONLY` → presence/absence sensitivity, specificity, FPR; `ABSTAIN` → catastrophic-error enrichment, false-abstention rate, lost-biology cost.

### Strict No-Leakage Feature Rule
Allowed inputs: parental reference/CDS geometry, CDS length ratio, GC, sequence divergence, `duplicate_sequence`, `allele_resolvable`, orthology/homolog-link graph, sample-level RNA-seq QC, inferred `AA/AB/BB` state & breakpoint distance, per-gene read depth, and `Salmon --numBootstraps 30` `InfRV` / equivalence-class ambiguity from the sample's own alignment. **Strictly forbidden**: comparator/ground-truth abundance (`E_{g,s}`), individualized WGS assembly/annotation, per-gene error residuals, or test labels.

### Dual-Output Contract
1. **`comparability_scored_genes.tsv`**: `(sample_id, orthogroup_id, gene_id, homology_class, measurement_quality, comparison_action, q_direct, q_group, reason_flags, availability_status, genotype_state, dist_to_breakpoint_bp, expr_counts, expr_full_cpm, expr_tpm, in_independent_study_table)`.
2. **`flagged_for_independent_study.tsv`**: Companion table collecting all `ABSTAIN` loci plus expressed `ONE_TO_MANY`, `MANY_TO_MANY`, `PAV`, or `ANNOTATION_ASYMMETRY` loci with structured reasons and partner IDs.

---

## 6. Three-Part Anti-Cherry-Picking Evaluation Framework (`v1.2`)

### 6.0 Canonical ID Space, Locked 7-Arm Roster & Structural Absence (`P0-1`, `P1-1..03`)
- **Primary Canonical Evaluation ID Space & Single-Gene vs. OG Boundary (`GPT P0-01` Fix)**: **Unified Orthogroup Space** (`orthogroup_id`: `ORTHO_1TO1`, `HOMOLOG_LINKED`, `PAV_A_*`, `PAV_B_*`) aligns cross-method coordinates so wild-parent PAVs are never structurally excluded. **Crucially, `q_direct` and single-gene `L4a` error are evaluated at the individual-gene level (`gene_id` within `orthogroup_id`) whenever individual-gene truth and predictions exist** (e.g., if a 2-copy family has true counts `(100, 0)` and predicted `(0, 100)`, single-gene error is maximally penalized—NOT masked as zero by summing the orthogroup!). Any locus where a method aggregates multi-copy transcripts into a group sum and cannot recover individual-gene abundance is **scored strictly under `GROUP_ONLY` (`q_group`)** and **never** credited as a valid single-gene `q_direct` prediction:
  - `Single-Parent A (M82)` / `ITAG4.0` map their individual gene IDs onto canonical `(orthogroup_id, gene_id)`; `PAV_B_*` rows receive `availability_status = STRUCTURAL_ABSENCE`.
  - `Single-Parent B (LA0716)` maps onto canonical `(orthogroup_id, gene_id)`; `PAV_A_*` rows receive `STRUCTURAL_ABSENCE`.
  - `Naive Dual-Parent v1`, `v2-Tier2`, `Two-Pass-b` evaluate `ORTHO_1TO1` and `PAV` at individual-gene/allele-unified level (for 1:1 orthologs representing two alleles of one gene, allelic sum IS the single gene; for `ONE_TO_MANY` / `MANY_TO_MANY` / `HOMOLOG_LINKED` multi-copy families, group sums are evaluated strictly under `GROUP_ONLY`, not `DIRECT`); `Terminus` collapsed groups are evaluated under `GROUP_ONLY`.
  - Any `M82`-indexed common subset (e.g., `DEV-REAL-IL-01` `19,252` genes) is reported strictly as a **secondary legacy comparator view**.
- **Locked Comparator Roster (`7` arms)**: (1) `Single-Parent A (M82 / Nipponbare)`, (2) `Single-Parent B (LA0716 / 93-11)`, (3) `Single-Parent ITAG4.0` (tomato only), (4) `Naive Dual-Parent v1`, (5) `v2-Tier2`, (6) `Two-Pass-b` (**PROPOSED — pending `T25` implementation**; `d3abfb9` `parse_il_pan_quant.py` L790–801 still keeps all LA `is_pav` and drops mapped `M82` `is_pav` in `BB`), (7) `Terminus` collapse baseline (run on identical `Salmon --numBootstraps 30` output; requires re-quantifying all arms with bootstraps, per `P1-4`).
- **Cross-Species Engineering Prerequisite (`P1-2`)**: Prior to `G5`, `T25/M2` must parameterize hardcoded `M82`/`LA0716` parent labels in `scripts/sandbox/il_pan/` (`--parent-a` / `--parent-b`, defaulting to `M82` / `LA0716`) and build the rice `Nipponbare × 93-11` RBH `orthologs.tsv`.
- **Preserving Structural Absence (`P1-01`)**: Every arm tracks `MEASURED | STRUCTURAL_ABSENCE | UNMEASURABLE | TRUE_ZERO` and reports three parallel views: (a) **Detectability**, (b) **Native measurable-set error**, and (c) **End-to-end zero-imputed error**.
- **Fixed Gene Universes (`P0-1` Unit Fix)**:
  - **`U_ref_expr(s)` (PRIMARY universe)**: Genes in Unified Orthogroup Space satisfying **raw ground-truth/comparator read count `E_count(g, s) >= 10`** (sensitivity `5, 20`), identical across all `7` locked arms.
  - **`U_all` (Secondary)**: All target orthogroups/genes in Unified Orthogroup Space (including true zeros and structural absences).
  - **`U_union_expr(s)` (Secondary sensitivity only, locked to the `7` arms)**: `max_{arm in locked 7}(NumReads_arm(g, s)) >= 10`.
- **Expression Scales (`P0-1`, `P1-03`, Claude #5 Fix)**:
  1. **`log2(cgCPM + 1)` (PRIMARY scale)**: **Common-Gene Normalized CPM**, defined identically for both predicted and true abundances:
     - `cgCPM_hat(g, s) = 1e6 * NumReads_hat(g, s) / sum_{j in U_ref_expr(s)} NumReads_hat(j, s)`
     - `cgCPM_true(g, s) = 1e6 * E_count(g, s) / sum_{j in U_ref_expr(s)} E_count(j, s)`
     Here `+1` equals `1 cgCPM` (at `10M` common-gene reads, `10` reads ≈ `1.0 cgCPM`, stabilizing low-abundance noise; **restricted to benchmark evaluation and strictly forbidden in deployment**).
  2. **`log2(NumReads + 1)` (Secondary)**: raw Salmon estimated counts (`NumReads`, fractional; here `+1` is 1 read, so e.g. `1 vs 2` reads gives `|log2(3/2)| = 0.585 < 1.0`).
  3. **`log2(full-library CPM + 1)` (Secondary)**: normalized by total mapped reads per sample (deployment-valid; used for `G5` replicate consistency).
  4. **`log2(TPM + 1)` (Secondary)**: length- and library-normalized (noting Pass-2 per-sample TPM denominator drift from `D-P1-02`).

### 6.1 Unique Primary Analysis Specification (`GPT P0-02`, Claude #1 Fix)
- **Unit**: `(gene g, sample s)` evaluated at individual-gene level for `DIRECT` (`GROUP_ONLY` evaluated separately on pre-fixed group sums)
- **Universe**: `U_ref_expr(s)` (`E_count(g, s) >= 10`)
- **Scale**: `log2(cgCPM + 1)`
- **Primary loss**: `ℓ_cat_2x(g, s) = 1[|Δ_{g,s}| >= 1.0]`, where `Δ_{g,s} = log2(cgCPM_hat(g, s) + 1) - log2(cgCPM_true(g, s) + 1)`
- **Primary score**: `q_direct(g, s)`
- **Unique Primary `G3` Decision Statistic**: **Median of per-sample paired `ΔE-AURC(s) = E-AURC_s(q_direct) - E-AURC_s(baseline)` across samples `s`**, recomputed inside every gene-block bootstrap replicate (`B = 1,000`, seed `20261218`) to form the four 95% paired CIs (`q_direct` vs. `B0, B1, B2, B3`). **Pooled `(g, s)` `ΔE-AURC`** and per-sample IQR are reported strictly as **secondary descriptive sensitivity** and never override `G3`.
- **Secondary analyses**: `ℓ_cat_4x` (`>= 2.0`), `ℓ_cat_1.5x` (`>= 0.585`), `ℓ_abs = |Δ_{g,s}|`, `ℓ_sq = Δ_{g,s}^2`; `NumReads` / `full-library CPM` / `TPM` scales; `U_all` / `U_union_expr` universes.

### 6.2 Part 1 (Full-Universe) & Part 2 (Matched-Subset Fair Table)
- **Part 1**: Detectability, native measurable-set error, end-to-end zero-imputed error, `pct_gt_2x`, `pct_gt_4x`, `median_abs_log2fc`, `p95_abs_log2fc`, `median_signed_log2fc`, `RMSE`, `Pearson r`, `Spearman rho`, `breakpoint IoU`, `boundary error (kb)`, `introgressed wild PAV recall`, and `introgressed-region false-PAV rate` (on true-zero `BB` wild PAVs that remain in the index!) stratified by `WHOLE_GENOME`, `BACKGROUND (AA)`, and `INTROGRESSION (BB/AB)`. *(Non-introgressed `0.0%` bleed-through under `Two-Pass-b` is reported descriptively as a structural consequence of pruning, NEVER as accuracy evidence, per `P0-4`.)*
- **Part 2**: Identical gene subsets `S` across all `7` locked arms (`All`, `DIRECT`, `GROUP_ONLY`, `PRESENCE_ONLY`, `ABSTAIN`, `ONE_TO_ONE`, `ONE_TO_MANY`, `MANY_TO_MANY`, `PAV`, `ANNOTATION_ASYMMETRY`, top-divergence quartile, tandem clusters, introgression-only).

### 6.3 Part 3 — Selective Prediction (`L4a`), Optional Calibration (`L4b`) & Baselines
For acceptance threshold `τ ∈ [0, 1]` on `q_direct(g, s)`:

$$\mathrm{Coverage}(\tau) = \frac{\#\{(g,s) \in U : q_{\mathrm{direct}}(g,s) \geq \tau\}}{|U|}, \qquad \mathrm{Risk}(\tau) = \frac{\sum_{(g,s) \in U : q_{\mathrm{direct}}(g,s) \geq \tau} \ell(\hat{E}_{g,s}, E_{g,s})}{\#\{(g,s) \in U : q_{\mathrm{direct}}(g,s) \geq \tau\}}$$

- **`L4a` Metrics**: `AURC`, `E-AURC = AURC - AURC_oracle`, `AUROC`/`AUPRC` of `(1 - q_direct)` predicting `ℓ_cat_2x = 1`, `Risk @ Coverage ∈ {100%, 95%, 90%, 80%}`, `Coverage @ Risk ∈ {5%, 3%, 1%}`, `Risk(ABSTAIN) / Risk(DIRECT)`, false-abstention rate (`|Δ_{g,s}| < 0.585` among `ABSTAIN`), and true-DEG retention (**strictly on `T-SIM` only**).
- **`L4b` Metrics (Optional)**: For `R_{g,s} = 1[|Δ_{g,s}| < 1.0]`, 10-bin reliability diagram, Brier score, and ECE (simple logistic/isotonic calibration fit on `DEV-SIM-01` only).
- **Locked Naive Abstention Baselines (`P0-4`, `P1-05`, `P1-4` Fixes)**:
  - **`B0` (Random)**: Expected constant `Risk(τ) = Risk(0)`.
  - **`B1` (Expression level)**: Higher `Ê_{g,s}` (`cgCPM`) = higher predicted reliability.
  - **`B2` (Structural heuristic, direction locked)**: Primary = **higher `CDS_length_bp` = higher predicted reliability** (longer CDS → more unique k-mers; secondary sensitivity: higher `-|GC - 0.50|`).
  - **`B3` (Inferential uncertainty, Salmon flag fixed)**: `Salmon quant --numBootstraps 30` (**without** Gibbs-only `--thinningFactor`; all evaluated arms re-quantified with bootstraps) ranking by **`-InfRV`** (lower `InfRV` = higher reliability), where `InfRV = max(0, (var - mean) / (mean + 5)) + 0.01` (`Swish` canonical definition; secondary: `-CV = -sd / (mean + 1)` and `-multi_map_frac`).
  - **`B4` (Oracle)**: Lower bound ordered by true `ℓ_{g,s}`.
- **Block-Bootstrap Clustering & Chaining Sensitivity (`P0-2`, `P1-06`, GPT P1)**:
  - Build undirected gene graph: connect `(i, j)` iff (a) shared `orthogroup_id` / `homolog_link` (including cross-chromosome paralogs) OR (b) same chromosome with `|start_i - start_j| <= 100,000 bp`. Connected components form gene blocks.
  - Resample **gene blocks** with replacement (`B = 1,000`, seed `20261218`), keeping all sample observations `(g, s)` of a block together in each resample, and recomputing the primary statistic (median of per-sample paired `ΔE-AURC`) inside each bootstrap draw. To guard against `100 kb` single-linkage chaining, `M2` must also output the **block-size distribution** and run a **fixed non-overlapping `100 kb` physical-bin sensitivity check**.
- **Optional Secondary Endpoint — Differential Fold-Change Reliability (`T-SIM`)**: `|LFC_hat - LFC_true|`, DE direction-flip rate, false-DE rate, missed-DE rate, and cross-genotype systematic LFC bias.
- **Phase 3B Extension (`T-REP`)**: Evaluate `GOLD–CONFLICT` tiers against `PUB-COEXPR-EXT-GSE151451` (`n = 507`, never pooled) via direction agreement + strict `|r| >= 0.3` replication.

---

## 7. Reverse Audit & Pre-Specified `DEV-REAL-IL-01` Diagnostics

- **Reverse Audit Trigger**: Every introgressed-chromosome gene with `|Δlog2| >= 2.0` (plus top 50 worst on background) between `Two-Pass-b` and the individualized WGS comparator (`33,448` vs. `35,514` CDS) is audited bidirectionally and labeled: `PHYTOANCHOR_ERROR | COMPARATOR_ANNOTATION_ERROR | AMBIGUOUS_PARALOG | SCALE_OR_LENGTH_EFFECT | GENOTYPE_DIVERGENCE | UNRESOLVED`.
- **Six Competing Hypotheses for `DEV-REAL-IL-01` (`0.88703` vs. `0.91813`)**, tested symmetrically: `H1` (global mapping-rate scale `L_s`), `H2` (TPM denominator / effective-length difference), `H3` (annotation asymmetry / missing or split models), `H4` (true PAV / extra paralog competition), `H5` (isoform / transcript-structure difference), `H6` (genuine sequence divergence between the test line and reference `LA0716_T2T`).

---

## 8. Sequential Success Decision Gate & `M0–M4` Exit Gates (`P0-4` Fix)

Global full-universe Pearson is reported in Part 1 as a standalone descriptive metric and does not override `G1–G6`. On `HELDOUT-SIM-01`, **`G2` and `G3` are reported both overall AND stratified across each of the 5 reference-mismatch regimes (`M1–M5`)**:

| Gate | Requirement (Single Unambiguous Quantitative Threshold) | If Passed | If Failed (Mandatory Honest Reporting) |
| :---: | :--- | :--- | :--- |
| **G1 · Validity (Non-Tautological)** | Zero-look lock intact; zero leakage; all `7` arms evaluated on identical `U_ref_expr` in Unified Orthogroup Space; on `T-GENO` `breakpoint IoU >= 0.95`; on `T-SIM` introgressed `BB` blocks (where wild PAVs remain in index): **introgressed wild PAV recall `>= 80%`** AND **introgressed-region false-PAV rate `(# true-zero BB wild TRUE_PAV with count >= 10) / (# total true-zero BB wild TRUE_PAV in index) <= 1.0%`**. | Proceed to `G2` | Fix or demote to `L2` / report exact failure mode; do not claim `L3/L4`. |
| **G2 · `L3` Separation** | On `HELDOUT-SIM-01` (`U_ref_expr`, `log2(cgCPM + 1)`, `ℓ_cat_2x`): `Risk(ABSTAIN) / Risk(DIRECT) >= 2.0` **AND** `Risk(ABSTAIN) - Risk(DIRECT) >= 0.05` (5 percentage points), 95% gene-block bootstrap CI excluding 0; also report stratified by `M1–M5`. | **`L3` supported** → proceed to `G3` | **`L3` NOT supported**; report negative result. |
| **G3 · `L4a` Ranking** | On unique primary statistic (**median of per-sample paired `ΔE-AURC`** on `ℓ_cat_2x`, `U_ref_expr`, `log2(cgCPM + 1)`, `HELDOUT-SIM-01` `M5-ON`): `q_direct(g, s)` achieves **strictly lower `E-AURC`** than `B0`, `B1`, `B2`, **AND** `B3` (`InfRV`), all four 95% paired gene-block bootstrap CIs strictly `< 0`, **AND** fails in **at most 1** of the 4 gene-level mismatch strata (`M1–M4`). *(Tying `B3` fails `G3`; any single failing stratum in `M1–M4` or `M5-OFF` vs. `M5-ON` divergence must be explicitly reported as a failure boundary.)* | **`L4a` supported** → proceed to `G4` | **`L4a` NOT supported**; explicitly report which baseline (`B1`/`B2`/`B3`) or mismatch regime (`M1–M5`) failed. |
| **G4 · Abstention Cost** | At default `DIRECT` operating point: false-abstention rate `<= 50%` **AND** (`T-SIM` true-DEG retention on planted `6 vs 6` Condition B/A contrast `>= 75%` **OR** relative risk reduction `>= 40%` vs. 100% coverage). | Full `L3 + L4a` practical utility | Present strictly as a **diagnostic risk flagger**, not an automatic filter; disclose exact cost. |
| **G5 · Cross-Species (`PRJDB14723`)** | Observable rice gene universe **`U_cross_obs`**: loci whose median `NumReads` across the `4` diploid `2n` embryo libraries (`DRR424311, DRR424312, DRR424327, DRR424328`) and across applicable locked arms (`Nipponbare`, `93-11`, `Naive Dual-Parent`, `Terminus`) is `>= 10` (sensitivity `5, 20`). On `U_cross_obs` (`log2(full-CPM + 1)`): (1) median replicate-pair `|Δ|` on `ABSTAIN` ≥ `1.5×` that on `DIRECT` AND absolute difference `>= 0.15 log2`; (2) Spearman(`q_direct`, `-|replicate_diff|`) `> 0` with 95% gene-block bootstrap CI `> 0`; (3) pipeline runs cleanly on `93-11` (`GCA_000004655.2`). *(`3n` endosperm `2` libraries = `n=1`/dir: descriptive `2:1` ploidy/`GENOTYPE_UNCERTAIN` check only.)* | Cross-species `q_direct` / `L3` generalization supported (observable endpoints) | Restrict claims explicitly to *Solanum* / tomato. |
| **G6 · `L4b` Calibration (Optional)** | On `HELDOUT-SIM-01`: calibrated `p̂_{g,s}` improves Brier score over uncalibrated/constant baseline AND achieves `ECE <= 0.05`. | **`L4b` supported** | Report as rank-only (`L4a`); do not claim calibrated probabilities. |

### Milestone Exit Gates (`M0–M4`)
- **`M0`**: Sign off `v1.2-draft` → commit `BENCHMARK_PROTOCOL.md` + `tasks/verified/T20..T24` + `PROJECT_STATE.md` → immediately write `tasks/verified/M0_protocol_freeze_receipt.json` citing that exact commit SHA and file SHA-256.
- **`M1`**: **DONE** (`T20–T24` verified, `298 passed / 11 skipped`, `preflight` & `lint` 0 failures; `T25` carries deferred `il_pan` items).
- **`M2` (`T25`+)**: Implement `Two-Pass-b` + `D-P1-01/02` + `--parent-a/--parent-b` parameterization inside tracked `scripts/sandbox/il_pan/`; build rice RBH `orthologs.tsv`; re-quantify `DEV-REAL-IL-01` with `Salmon --numBootstraps 30` and run `H1–H6` + reverse audit; build tracked arm-independent evaluator & `DEV-SIM-01`; implement 3-axis scorer (`q_direct(g, s)`, `q_group`) + dual output; lock rules in `tasks/verified/M2_rules_lock_receipt.json` before touching `HELDOUT-*`.
- **`M3`**: One-shot run on `HELDOUT-SIM-01` (with `M1–M5` stratified tables) & `HELDOUT-PUB-CROSS-01`; prior-exposed run on `EXT-PUB-TOM-01`; ingest `PUB-COEXPR-WAVE2` (`369` eligible GSMs, `GSE151451` excluded); clean-env reproducibility test; manuscript figures/tables.
- **`M4`**: Lightweight private material index (`Solanum Atlas` v0.1, ≤5% effort, no frontend/MILP).

---

## 9. Governance, Retracted-Claims Guard & Privacy Redline (`P0-6` / `1A` Fix)

1. **Three-Role Model**: Builder / Independent Checker (read-only recomputation + logical validity check) / PI.
2. **Retracted-Claims Guard**: Every report and protocol revision must pass `preflight_selfaudit.py --report` and `lint_retracted_claims.py --files ... --allow-retraction-context`. Canonical locked metrics carried forward:
   - `T09b` (`n = 14` clean samples, `7` studies): `AUROC = 0.9398` (`U = 812/864`), exact study-level permutation one-sided `p = 0.01905` (`12/630`, `recompute_t09b_study_permutation.py`, `rng_used = false`), scorable 1-NN `8/12 (66.7%)`.
   - `T01` (`n = 1,126`): `Cramér's V = 0.847` (`run_T01_clean_audit.py` + `tests/test_t01_cramers.py`).
   - `T14` neutral-panel `GSE65242` IBS: `0.0205` (`WARN_BORDERLINE`); tomato `28` k-mer pairs include within-study pairs.
   - `T18/T19` real `tissue_v2` 17-fold zero-leakage LOSO (`17 folds`, `n = 76`): Group A mean leads (`200` features `BA = 0.8235 / Macro-F1 = 0.7607` vs. Group B `0.7418`; `2000` features `0.8235` vs. `0.7908`), while single method `combat_addon` reaches `0.8480` at `2000` features.
   - `T19` `Solyc12g006820` is **NOT** `SlASAT1`; true `SlASAT1` (`Solyc12g006330`) is absent from `ITAG4.0_cds.fasta` and recovered in `M82_T2T × LA0716_T2T` as `OG17837`.
   - `GSE151451` (`n = 507`): strictly external replication only (`66.38%` direction agreement vs. `0.385%` `|r| >= 0.3` strict replication), hard-excluded from Wave-2 pooling (`40` GSMs).
3. **Public-Repo Privacy Redline (Effective `2026-12-18` Forward — PI Decision `1A`)**: From `2026-12-18` onward, never commit unpublished FASTQs, counts/TPM matrices, individualized WGS assemblies/GFFs, new `deliverables/` (ignored in `.gitignore`), private local paths, or unapproved internal locus results to public GitHub. Pre-`M0` metadata-only summary artifacts already committed to public `origin/main` prior to `2026-12-18` (`deliverables/20261216_trackA_real_il_pan/`, 9 files containing no count/TPM matrices, and `PROJECT_STATE.md:89` summary line) are explicitly grandfathered as prior public history and frozen against further additions.

---

## 10. Sign-Off & Amendment Log

*(Commit `BENCHMARK_PROTOCOL.md` first; record exact commit SHA and file SHA-256 externally in `tasks/verified/M0_protocol_freeze_receipt.json`.)*

| Role | Reviewer / Harness | Status | Date | Notes |
| :--- | :--- | :--- | :--- | :--- |
| Author / Builder | `laptop-orchestrator` (Antigravity) | Final candidate (`v1.3-final`) | `2026-12-19` | Closed final 2 GPT P0s + 1 P1 and all 5 Claude final items; ready for commit & external `M0_protocol_freeze_receipt.json`. |
| Independent Checker #1 | GPT (`PhytoAnchor_M0_Review.docx`) | `CONDITIONAL_APPROVE` (pending verify of `P0-01/02`) | `2026-12-19` | Closed in `v1.3-final`. |
| Independent Checker #2 | Claude | `CONDITIONAL_APPROVE` (pending verify of 5 items) | `2026-12-19` | Closed in `v1.3-final`. |
| PI Approval | Researcher | `1A` approved; commit/freeze `PENDING` | `2026-12-19` | Ready to commit `v1.3-final` + `T20–T24` receipts and emit freeze receipt. |

### Version & Amendment Log

| Version | Date | Base Commit | Summary of Change | Rationale |
| :--- | :--- | :--- | :--- | :--- |
| `v1.0-draft` | `2026-12-18` | `0dc1d9d` | Initial pre-registration draft. | Establish anti-cherry-picking standard before `M1/M2`. |
| `v1.1-draft` | `2026-12-19` | `d3abfb9` | Closed GPT's 4 P0s, 8 P1s, 3 repo-sync items, and LFC secondary endpoint. | Address `PhytoAnchor_M0_Review.docx`. |
| `v1.2-draft` | `2026-12-19` | `d3abfb9` | Closed Claude's 6 P0s & 8 P1s and applied PI decision `1A`. | Address Claude `REQUEST CHANGES`. |
| `v1.3-final` | `2026-12-19` | `d3abfb9` | Closed final 2 GPT P0s + 1 P1 & 5 Claude items: (1) separated OG coordinate alignment from individual-gene `q_direct` scoring (group-collapsed loci scored strictly under `GROUP_ONLY`); (2) locked unique primary `G3` statistic = median of per-sample paired `ΔE-AURC` recomputed inside each gene-block bootstrap replicate (pooled `(g,s)` demoted to secondary) + block-size distribution & non-overlapping 100 kb bin sensitivity; (3) locked `M1–M4` stratum pass rule (`<= 1` failing stratum allowed, all failures disclosed), redefined `M5` as paired `M5-ON/OFF` cohort toggle, and locked `DEV-SIM-01` excludes `M1–M5`; (4) defined observable rice universe `U_cross_obs` (median `NumReads >= 10` across 4 `2n` embryo libs & applicable arms); (5) added `M2_sim_lock_receipt.json` before `DEV-SIM-01` tuning + explicit `6 vs 6` Condition B/A DEG contrast design; (6) wrote explicit `cgCPM_true` formula. | Close final residual items from both Independent Checkers to freeze `M0`. |
