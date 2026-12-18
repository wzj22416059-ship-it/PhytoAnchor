#!/usr/bin/env python3
"""T23 -- build the held-out candidate tables and the competing-methods matrix.

Everything below was checked live on 2026-12-19 (UTC 2026-12-18/19) through public metadata
registries only (ENA portal API, NCBI E-utilities, Zenodo API, ranged GET for first bytes).
No read data and no expression matrix was requested.  Evidence copies live in ../evidence/.

 usage: python -I -X utf8 build_t23_tables.py        (run from tools/, writes into the task directory)
"""
from __future__ import annotations

import csv
from pathlib import Path

TASK = Path(__file__).resolve().parents[1]
EV = TASK / "evidence"
CHECKED = "2026-12-19 (ENA portal API + NCBI E-utilities; UTC 2026-12-18)"
BTI = "https://ted.bti.cornell.edu/ftp/tomato_genome/"
ZEN = "https://zenodo.org/api/records/24970753/files/"
NCBI = "https://ftp.ncbi.nlm.nih.gov/genomes/all/"

# ------------------------------------------------------------------ recommended panels


def read_tsv(path: Path) -> list[dict]:
    return list(csv.DictReader(path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))


def largest_run(row: dict) -> tuple[str, float]:
    acc = row["run_accessions"].split(";")
    bases = [float(x) for x in row["run_base_gb"].split(";")]
    gb = [float(x) for x in row["run_fastq_gb"].split(";")]
    i = max(range(len(acc)), key=lambda k: bases[k])
    return acc[i], gb[i]


def tomato_panel() -> list[dict]:
    genotype = lambda r: r["genotype"].split("sequencing: ")[-1]
    rows = read_tsv(EV / "PRJNA1348326_samples.tsv")
    keep = [r for r in rows if genotype(r) in ("M82", "Pennellii", "M82_Pennellii")
            and ((r["tissue"] == "Pericarp" and r["dev_stage"] in ("Br", "MG", "Ripe"))
                 or (r["tissue"] == "Placenta" and r["dev_stage"] == "MG"))]
    name = {"M82": "M82", "Pennellii": "LA0716", "M82_Pennellii": "F1_M82xLA0716"}
    out = []
    for r in sorted(keep, key=lambda r: (r["tissue"], r["dev_stage"], genotype(r))):
        srr, gb = largest_run(r)
        out.append({"sample_id": f"TOM01-{name[genotype(r)]}-{r['tissue']}-{r['dev_stage']}",
                    "biosample": r["sample_accession"], "srr": srr, "all_runs": r["run_accessions"],
                    "bioproject": r["bioproject"], "tissue": r["tissue"], "stage": r["dev_stage"],
                    "genotype": name[genotype(r)], "layout": r["library_layout"],
                    "fastq_gb_est": f"{gb:.2f}", "parent_a": "M82", "parent_b": "LA0716"})
    return out


RICE_PANEL = [  # (sample, run, genotype token, tissue) from the ENA sample titles in evidence/PRJDB14723_sample_titles.tsv
    ("SAMD00493177", "DRR424311", "NIP-9311", "7dap embryo"),
    ("SAMD00493178", "DRR424312", "NIP-9311", "7dap embryo"),
    ("SAMD00493193", "DRR424327", "9311-NIP", "7dap embryo"),
    ("SAMD00493194", "DRR424328", "9311-NIP", "7dap embryo"),
    ("SAMD00493175", "DRR424309", "NIP-9311", "7dap endosperm"),
    ("SAMD00493191", "DRR424325", "9311-NIP", "7dap endosperm"),
]


def rice_panel() -> list[dict]:
    titles = {r["sample_accession"]: r for r in read_tsv(EV / "PRJDB14723_sample_titles.tsv")}
    rep = lambda t: "rep2" if "rep 2" in t or "replicate 2" in t else "rep1"
    out = []
    for sample, run, cross, tissue in RICE_PANEL:
        t = titles[sample]
        assert t["run_accession"] == run and t["ena_sample_title"].startswith(cross) and tissue in t["ena_sample_title"], (sample, run, t)
        out.append({"sample_id": f"CROSS01-rice-{cross}-{tissue.replace(' ', '')}-{rep(t['ena_sample_title'])}",
                    "biosample": sample, "srr": run, "bioproject": "PRJDB14723", "tissue": tissue,
                    "genotype": f"F1 reciprocal cross {cross} (Nipponbare x 93-11; direction by title convention, UNVERIFIED)",
                    "layout": "PAIRED", "sra_gb_est": t["fastq_gb"],
                    "parent_a": "Nipponbare GCF_034140825.1 (AGIS1.0, RefSeq annotated)",
                    "parent_b": "93-11 GCA_000004655.2 (ASM465v1, BIG annotated)"})
    return out


def write_csv(path: Path, rows: list[dict], cols: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(",".join(cols) + "\n")
        for r in rows:
            fh.write(",".join(str(r[c]).replace(",", ";").replace("\n", " ") for c in cols) + "\n")


# ------------------------------------------------------------------ candidates

CAND_COLS = ["candidate_id", "heldout_set", "species", "design", "bioproject", "study_or_series", "n_libraries",
             "layout", "platform", "tissue_stage", "fastq_gb_total", "panel_gb_est", "parent_a", "parent_b",
             "parent_a_reference", "parent_b_reference", "overlap_with_wave2_il_bil", "overlap_with_other_manifests",
             "status", "pros", "cons", "verification"]


def candidates() -> list[dict]:
    tom_rows = read_tsv(EV / "PRJNA1348326_samples.tsv")
    genotype = lambda r: r["genotype"].split("sequencing: ")[-1]
    trio = [r for r in tom_rows if genotype(r) in ("M82", "Pennellii", "M82_Pennellii")]
    trio_gb = sum(float(r["fastq_gb"]) for r in trio)
    tom_all_gb = sum(float(r["fastq_gb"]) for r in tom_rows)
    tom = [
        {"candidate_id": "TOM-01-A", "heldout_set": "HELDOUT-PUB-TOM-01", "species": "Solanum lycopersicum x S. pennellii (M82 x LA0716)",
         "design": "F1 + both parents; pericarp / placenta / jelly x Br / MG / Ripe (+7, 21 dpa); each BioSample has 3 runs labelled rep1-rep4",
         "bioproject": "PRJNA1348326 (SRP636963)", "study_or_series": "no GEO series; companion paper DOI 10.1186/s13059-026-04279-5",
         "n_libraries": f"trio {len(trio)} BioSamples / {sum(int(r['n_runs']) for r in trio)} runs; whole project 91 BioSamples / 273 runs",
         "layout": "PAIRED", "platform": "Illumina NovaSeq 6000",
         "tissue_stage": "fruit: pericarp, placenta, jelly; Br, MG, Ripe, 7 dpa, 21 dpa",
         "fastq_gb_total": f"trio {trio_gb:.1f} GB; whole project {tom_all_gb:.1f} GB (ENA fastq_bytes)",
         "panel_gb_est": "12-BioSample panel (pericarp Br/MG/Ripe + placenta MG, x3 genotypes), largest run each: 91.05 GB; all runs: 222.13 GB",
         "parent_a": "M82", "parent_b": "LA0716 (S. pennellii; accession named in the paper, not in BioSample attributes)",
         "parent_a_reference": f"{BTI}M82/ (M82.fa.gz, M82.cds.fa.gz, M82.gff3.gz; HTTP 206) ; {ZEN}M82.fa.gz/content + M82.gff3.gz/content (206) ; NCBI GCA_027704885.1",
         "parent_b_reference": f"{BTI}Pennellii_LA0716/ (genome.fa.gz, CDS.fa.gz, gff3.gz; 206) ; {ZEN}Pennellii.fa.gz/content + Pennellii.gff3.gz/content (206) ; NCBI GCA_056248605.1 (HiFi, no NCBI annotation)",
         "overlap_with_wave2_il_bil": "none (BioProject absent from data/manifests/*.csv and docs/)",
         "overlap_with_other_manifests": "none",
         "status": "RECOMMENDED (primary TOM-01)",
         "pros": "same reference pair as PhytoAnchor (M82 + LA0716); public F1 with both parents; PE NovaSeq; fruit tissues overlap the training tissue axis; parents' FASTA + CDS + GFF3 public (BTI, Zenodo, NCBI)",
         "cons": "one BioSample per tissue x stage (rep1-4 are runs of one BioSample: technical vs biological replicates UNVERIFIED); library is 6-11 GB per run for the F1; the companion paper's per-gene results must stay unopened (ZERO-LOOK)",
         "verification": CHECKED},
        {"candidate_id": "TOM-01-A2", "heldout_set": "HELDOUT-PUB-TOM-01", "species": "S. lycopersicum x S. neorickii (TA209 x LA2133) and NC EBR-1 x S. pimpinellifolium LA2093 (+ reciprocal)",
         "design": "F1 + parents in the same BioProject (8 / 8 / 8 and 8 / 8 / 9 / 9 BioSamples)",
         "bioproject": "PRJNA1348326", "study_or_series": "same as TOM-01-A",
         "n_libraries": "58 BioSamples / 174 runs", "layout": "PAIRED", "platform": "Illumina NovaSeq 6000",
         "tissue_stage": "fruit: pericarp, placenta, jelly; MG, Ripe, 7, 21 dpa",
         "fastq_gb_total": f"{tom_all_gb - trio_gb:.1f} GB", "panel_gb_est": "not selected",
         "parent_a": "TA209 / NC EBR-1 (cultivated)", "parent_b": "LA2133 (S. neorickii) / LA2093 (S. pimpinellifolium)",
         "parent_a_reference": f"{ZEN}TA209.fa.gz/content, NCEBR-1.fa.gz/content (+ gff3.gz; listed on Zenodo, not byte-checked)",
         "parent_b_reference": f"{ZEN}Neorickii.fa.gz/content, Pimpi.fa.gz/content (+ gff3.gz) ; NCBI GCA_056248525.1 (LA2133)",
         "overlap_with_wave2_il_bil": "none", "overlap_with_other_manifests": "none",
         "status": "OPTIONAL (second divergence tier within the same project)",
         "pros": "three evolutionary distances in one batch; pseudogenomes built with g2gtools (paper)",
         "cons": "cultivated parents are not M82 (pseudogenomes projected on Heinz 1706 v4.0); S. pimpinellifolium / neorickii annotations exist only on Zenodo",
         "verification": CHECKED},
        {"candidate_id": "TOM-01-B", "heldout_set": "HELDOUT-PUB-TOM-01", "species": "S. lycopersicum x S. pennellii",
         "design": "F1 (2) + F2 (3) young seedlings", "bioproject": "PRJNA131793", "study_or_series": "GSE23562",
         "n_libraries": "5", "layout": "SINGLE", "platform": "Illumina Genome Analyzer II",
         "tissue_stage": "young seedlings, aerial tissue", "fastq_gb_total": "3.3 Gb bases (DAT01 snapshot)",
         "panel_gb_est": "n/a", "parent_a": "M82", "parent_b": "LA0716",
         "parent_a_reference": "same as TOM-01-A", "parent_b_reference": "same as TOM-01-A",
         "overlap_with_wave2_il_bil": "YES: PRJNA131793 / GSE23562 is in the il_bil subset (9 runs, SINGLE)",
         "overlap_with_other_manifests": "n/a", "status": "REJECTED",
         "pros": "-", "cons": "single-end 2012 GAII; same BioProject as libraries already in the wave-2 manifest (leakage risk)",
         "verification": "local DAT01 snapshot 2026-12-10 + data/manifests tally; not re-queried live (rejected on overlap)"},
        {"candidate_id": "TOM-01-C", "heldout_set": "HELDOUT-PUB-TOM-01", "species": "S. lycopersicum x S. pennellii",
         "design": "F1 leaf / flower / pollen", "bioproject": "PRJNA381072", "study_or_series": "GSE97206",
         "n_libraries": "12 BioSamples / 28 runs", "layout": "SINGLE", "platform": "Illumina HiSeq 2000",
         "tissue_stage": "leaf, mature flower, pollen", "fastq_gb_total": "10.7 Gb bases (DAT01 snapshot)",
         "panel_gb_est": "n/a", "parent_a": "M82", "parent_b": "LA0716",
         "parent_a_reference": "same as TOM-01-A", "parent_b_reference": "same as TOM-01-A",
         "overlap_with_wave2_il_bil": "YES: PRJNA381072 / GSE97206 is in the il_bil subset (3 runs, SINGLE)",
         "overlap_with_other_manifests": "n/a", "status": "REJECTED",
         "pros": "-", "cons": "F1 libraries are sRNA-seq (experiment titles 'F1 ... sRNA-seq'); single-end; BioProject already in the wave-2 manifest",
         "verification": "local DAT01 snapshot 2026-12-10 + data/manifests tally; not re-queried live (rejected)"},
        {"candidate_id": "CROSS-01-A", "heldout_set": "HELDOUT-PUB-CROSS-01", "species": "Oryza sativa japonica (Nipponbare) x indica (93-11); also Nipponbare x aus (Kasalath)",
         "design": "reciprocal F1 crosses; 3, 5, 7 dap endosperm and 7 dap embryo; 2 libraries per cell; parents not in this project",
         "bioproject": "PRJDB14723 (DDBJ DRP011664)", "study_or_series": "no GEO series",
         "n_libraries": "32", "layout": "PAIRED", "platform": "Illumina HiSeq 4000",
         "tissue_stage": "endosperm 3 / 5 / 7 dap; embryo 7 dap",
         "fastq_gb_total": "286.8 GB (ENA fastq_bytes; ENA sra_bytes empty for these runs)",
         "panel_gb_est": "6 libraries (embryo x4 + endosperm x2): 37.01 GB; embryo-only x4: 23.75 GB; all NIP x 9311 x8: 49.38 GB",
         "parent_a": "Nipponbare", "parent_b": "93-11 (and Kasalath for the second cross)",
         "parent_a_reference": f"{NCBI}GCF/034/140/825/GCF_034140825.1_ASM3414082v1/ (AGIS1.0, contig N50 31.1 Mb; fna + cds_from_genomic + gff + protein; directory listing 200)",
         "parent_b_reference": f"{NCBI}GCA/000/004/655/GCA_000004655.2_ASM465v1/ (ASM465v1, contig N50 23 kb; fna + cds + gff + protein; listing 200); T2T-level GCA_052000235.1 has FASTA only; Kasalath GCA_055690895.1 FASTA only",
         "overlap_with_wave2_il_bil": "n/a (not tomato)", "overlap_with_other_manifests": "none",
         "status": "RECOMMENDED (primary CROSS-01)",
         "pros": "indica x japonica reciprocal F1, PE, both parents have public annotated assemblies (Nipponbare at T2T contiguity); compact embryo libraries",
         "cons": "no parental RNA-seq in the project; endosperm is 3n (2 maternal : 1 paternal) so allele ratio expectations differ from diploid tissue; cross direction inferred from the title convention (UNVERIFIED); all samples are registered as 'Oryza sativa Japonica Group'",
         "verification": CHECKED},
        {"candidate_id": "CROSS-01-B", "heldout_set": "HELDOUT-PUB-CROSS-01", "species": "Arabidopsis thaliana Col-0 x C24",
         "design": "parents (3 + 3) + F1 (6), seedlings", "bioproject": "PRJNA914316", "study_or_series": "GSE221446",
         "n_libraries": "12", "layout": "PAIRED", "platform": "Illumina NovaSeq 6000",
         "tissue_stage": "seedlings", "fastq_gb_total": "30.9 GB (ENA fastq_bytes)", "panel_gb_est": "30.9 GB (whole project)",
         "parent_a": "Col-0", "parent_b": "C24",
         "parent_a_reference": f"{NCBI}GCF/000/001/735/GCF_000001735.4_TAIR10.1/ (TAIR10.1; fna + cds + gff + protein; listing 200)",
         "parent_b_reference": f"{NCBI}GCA/990/133/676/GCA_990133676.1_C24.scaffold.Chronly.fasta/ (FASTA only, no annotation); Ler-0 GCA_965638225.1 and Cvi-0 GCA_965638165.1 also FASTA only",
         "overlap_with_wave2_il_bil": "n/a", "overlap_with_other_manifests": "none",
         "status": "BACKUP",
         "pros": "complete F1 + parents design in 12 PE libraries at 30.9 GB; Col-0 reference annotated",
         "cons": "no public CDS / GFF for C24 at NCBI (fails the 'both parents annotated' criterion unless annotation is lifted over); parents are less divergent than indica x japonica; F1 direction not stated in metadata read so far (UNVERIFIED)",
         "verification": CHECKED},
        {"candidate_id": "CROSS-01-C", "heldout_set": "HELDOUT-PUB-CROSS-01", "species": "Zea mays B73 x Mo17",
         "design": "F1 hybrids and IBM-RIL backcross hybrids, seedling root", "bioproject": "PRJNA923128", "study_or_series": "SRP417116 (no GEO series checked)",
         "n_libraries": "1152", "layout": "PAIRED", "platform": "Illumina NovaSeq 6000",
         "tissue_stage": "lower primary root without lateral root primordia, seedling",
         "fastq_gb_total": "3366.4 GB (ENA fastq_bytes)", "panel_gb_est": "not selected (sample codes AA1_3 etc. need the paper's table to locate the B73 / Mo17 / F1 controls)",
         "parent_a": "B73", "parent_b": "Mo17",
         "parent_a_reference": f"{NCBI}GCF/902/167/145/GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0/ (NAM-5.0; fna + cds + gff + protein; listing 200)",
         "parent_b_reference": f"{NCBI}GCA/003/185/045/GCA_003185045.1_Zm-Mo17-REFERENCE-CAU-1.0/ (CAU-1.0; fna + cds + gff + protein; listing 200)",
         "overlap_with_wave2_il_bil": "n/a", "overlap_with_other_manifests": "none by BioProject; note T14 already uses B73 and Mo17 parents from GSE39232 (data/manifests/t14_maize_4.csv)",
         "status": "OPTIONAL (most divergent parents; decoding cost)",
         "pros": "both parents have public annotated assemblies; T14 already profiled the same two parents",
         "cons": "1152 libraries with coded names; B73 / Mo17 / F1 controls must be identified from the paper's sample table before any use",
         "verification": CHECKED},
        {"candidate_id": "CROSS-01-D", "heldout_set": "HELDOUT-PUB-CROSS-01", "species": "Zea mays B73 x Mo17",
         "design": "hybrid embryo only (14 DAP), bulk RNA-seq + Kinnex / nanopore DRS", "bioproject": "PRJNA1297979", "study_or_series": "SRP636993",
         "n_libraries": "4 RNA-seq runs", "layout": "PAIRED", "platform": "Illumina NovaSeq 6000",
         "tissue_stage": "embryo 14 days after pollination", "fastq_gb_total": "28.9 Gb bases (SRA esummary); bytes UNVERIFIED", "panel_gb_est": "28.9 Gb bases",
         "parent_a": "B73", "parent_b": "Mo17", "parent_a_reference": "as CROSS-01-C", "parent_b_reference": "as CROSS-01-C",
         "overlap_with_wave2_il_bil": "n/a", "overlap_with_other_manifests": "none",
         "status": "OPTIONAL (hybrid only)",
         "pros": "small, recent, PE", "cons": "no parents in the project; mix of Kinnex and DRS data must be filtered by library strategy",
         "verification": CHECKED},
        {"candidate_id": "CROSS-01-E", "heldout_set": "HELDOUT-PUB-CROSS-01", "species": "Oryza sativa indica (93-11) x japonica (Nipponbare)",
         "design": "reciprocal hybrids + parents, leaf", "bioproject": "PRJNA168014", "study_or_series": "GSE38480",
         "n_libraries": "8 RNA-seq runs (+ BS-seq, sRNA-seq)", "layout": "SINGLE", "platform": "Illumina Genome Analyzer II",
         "tissue_stage": "leaf", "fastq_gb_total": "85.4 GB (all strategies; ENA fastq_bytes)", "panel_gb_est": "n/a",
         "parent_a": "Nipponbare", "parent_b": "93-11", "parent_a_reference": "as CROSS-01-A", "parent_b_reference": "as CROSS-01-A",
         "overlap_with_wave2_il_bil": "n/a", "overlap_with_other_manifests": "none", "status": "REJECTED",
         "pros": "includes both parents", "cons": "single-end 2012 GAII", "verification": CHECKED},
        {"candidate_id": "CROSS-01-F", "heldout_set": "HELDOUT-PUB-CROSS-01", "species": "Zea mays (cis / trans study)",
         "design": "F1 and parents, seedling, mostly DAP-seq", "bioproject": "PRJNA930042", "study_or_series": "GSE224196",
         "n_libraries": "46 BioSamples / 133 runs (9 RNA-seq)", "layout": "SINGLE", "platform": "Illumina HiSeq 4000, NextSeq 500",
         "tissue_stage": "2-week seedling", "fastq_gb_total": "159.5 GB (all strategies)", "panel_gb_est": "n/a",
         "parent_a": "n/a", "parent_b": "n/a", "parent_a_reference": "n/a", "parent_b_reference": "n/a",
         "overlap_with_wave2_il_bil": "n/a", "overlap_with_other_manifests": "none", "status": "REJECTED",
         "pros": "-", "cons": "single-end; 33 of 33 non-RNA runs are DAP-seq", "verification": CHECKED},
    ]
    return tom


# ------------------------------------------------------------------ methods matrix

M_COLS = ["tool", "first_author_year", "venue", "citation_doi", "code_repository", "license", "latest_version",
          "last_push", "requires_per_line_wgs", "handles_paralog_ambiguity", "handles_annotation_asymmetry",
          "outputs_abstention_or_risk_score", "tested_in_plants", "install_feasibility_on_linux",
          "fair_baseline_role_for_PhytoAnchor", "evidence_note"]
PLANT_UNV = "UNVERIFIED (paper not on plants; plant use not checked)"

MATRIX = [
    ["EMASE", "Raghupathy 2018", "Bioinformatics", "10.1093/bioinformatics/bty078", "github.com/churchill-lab/emase", "GPL-3.0",
     "v0.10.16 (2017-02-14; PyPI 0.10.16)", "2023-05-09",
     "YES: needs strain / parental variants to build the diploid transcriptome",
     "YES: hierarchical EM re-allocation of multi-mapping reads (genes, then isoforms, then alleles)",
     "PARTIAL: strain-specific transcripts enter the diploid transcriptome; annotation asymmetry not stated in the abstract (UNVERIFIED)",
     "NO", PLANT_UNV, "MEDIUM (pip package from 2017; diploid transcriptome needs g2gtools)",
     "ASE baseline with the same two-parent information as PhytoAnchor (M2 information-matched control)", "abstract (Europe PMC PMID 29444201) + GitHub API + PyPI"],
    ["Terminus", "Sarkar 2020", "Bioinformatics", "10.1093/bioinformatics/btaa448", "github.com/COMBINE-lab/terminus", "BSD-3-Clause",
     "v0.1.0 (2020-04-08)", "2022-08-11", "NO",
     "YES: groups transcripts whose abundances cannot be separated (bootstrap equivalence classes)",
     "NO: operates inside one index; does not compare two annotations",
     "INDIRECT: merging into a group abandons transcript-level claims; no per-gene risk score",
     PLANT_UNV, "MEDIUM (Rust source build; single GitHub release v0.1.0; no conda / CRAN package)",
     "RECOMMENDED baseline 2: 'merge instead of abstain' ablation on the same Salmon output", "abstract (PMID 32657377) + GitHub API + CRAN / conda / PyPI checks"],
    ["Swish (fishpond)", "Zhu 2019", "Nucleic Acids Research", "10.1093/nar/gkz622", "github.com/thelovelab/fishpond", "GPL-2 (Bioconductor)",
     "Bioconductor 2.20.0; bioconda 2.16.0", "2026-11-30", "NO (the ASE mode of fishpond needs heterozygous sites)",
     "PARTIAL: uses inferential replicates; does not re-allocate reads",
     "NO", "NO: outputs p-values with better FDR control for uncertain transcripts", PLANT_UNV, "EASY (Bioconductor / bioconda)",
     "Statistical testing baseline downstream of quantification (not a quantifier)", "abstract (PMID 31372651) + GitHub API + Bioconductor + conda"],
    ["sleuth", "Pimentel 2017", "Nature Methods", "10.1038/nmeth.4324", "github.com/pachterlab/sleuth", "GPL-3.0",
     "v0.30.2 (2025-05-28; bioconda 0.30.2)", "2025-05-28", "NO",
     "NO: relies on kallisto's EM assignment", "NO", "NO", PLANT_UNV, "EASY (bioconda r-sleuth)",
     "Downstream DE control only; not a quantification competitor", "abstract (PMID 28581496) + GitHub API + conda"],
    ["MMSEQ", "Turro 2011", "Genome Biology", "10.1186/gb-2011-12-2-r13", "github.com/eturro/mmseq", "GPL-2.0",
     "no formal release (tag 'latest')", "2024-03-14",
     "NO: parental isoform sequences can be reconstructed from RNA-seq",
     "YES: deconvolves reads mapping to several isoforms or haplotype-specific isoforms",
     "PARTIAL: models haplotype-specific isoforms; annotation asymmetry not stated in the abstract", "NO", PLANT_UNV,
     "HARD (C++ source; no conda / PyPI)", "Historical predecessor; cite, do not run in M2", "abstract (PMID 21310039) + GitHub API"],
    ["WASP", "van de Geijn 2015", "Nature Methods", "10.1038/nmeth.3582", "github.com/bmvdgeijn/WASP", "Apache-2.0",
     "v0.3.4 (2019-04-30)", "2021-04-23", "YES: needs heterozygous sites per sample",
     "NO: addresses allele-level mapping bias, not paralog ambiguity", "NO",
     "INDIRECT: drops reads with allelic mapping bias (hard filter, no score)", PLANT_UNV,
     "MEDIUM (Python scripts plus STAR / bwa; untouched since 2021)",
     "ASE-side bias-control comparison on the F1 held-out set", "abstract (PMID 26366987) + GitHub API + conda check"],
    ["vg (mpmap)", "Garrison 2018", "Nature Biotechnology", "10.1038/nbt.4227", "github.com/vgteam/vg",
     "MIT (conda metadata; GitHub reports NOASSERTION)", "v1.79.0 (2026-12-01); bioconda 1.76.1", "2026-12-17",
     "NO: needs a population variant set to build the graph",
     "PARTIAL: multi-path alignments; paralogs are not separated explicitly",
     "PARTIAL: several annotations can be encoded in the graph; not stated in the abstract", "NO", PLANT_UNV,
     "MEDIUM (conda install; plant-scale graph construction is the cost)",
     "Upper-bound reference if compute allows; not planned for M2", "abstract (PMID 30125266) + GitHub API + conda"],
    ["rpvg", "Sibbesen 2023", "Nature Methods", "10.1038/s41592-022-01731-9", "github.com/jonassibbesen/rpvg", "MIT",
     "v1.0 (2023-03-24)", "2025-09-06", "NO: quantifies without knowing the sample's haplotypes",
     "YES: haplotype-aware quantification on a spliced pangenome graph",
     "PARTIAL: pantranscriptome must contain several annotations; not stated in the abstract",
     "SOFT: path posterior probabilities can serve as a confidence", PLANT_UNV, "HARD (C++ source; no conda)",
     "Closest published competitor; literature comparison rather than an M2 run", "abstract (PMID 36646895) + GitHub API + conda check"],
    ["ASEP", "Fan 2020", "PLOS Genetics", "10.1371/journal.pgen.1008786", "github.com/Jiaxin-Fan/ASEP", "none declared",
     "no release", "2023-09-12", "NO: RNA-seq only (needs shared heterozygous sites across individuals)",
     "NO", "NO", "NO", PLANT_UNV, "MEDIUM (GitHub only; no licence)",
     "Population-level ASE test baseline for the IL scenario", "abstract (PMID 32392242) + full-text data statement + GitHub API"],
    ["MBASED", "Mayba 2014", "Genome Biology", "10.1186/s13059-014-0405-3", "bioconductor.org/packages/MBASED", "Artistic-2.0",
     "Bioconductor 1.48.0; bioconda 1.44.0", "UNVERIFIED (Bioconductor git)", "NO: per-site allele counts; phasing optional",
     "NO", "NO", "NO", PLANT_UNV, "EASY (Bioconductor / bioconda)",
     "Optional ASE test baseline on the F1 held-out set", "abstract (PMID 25315065) + Bioconductor + conda"],
    ["g2gtools", "no peer-reviewed method paper found (UNVERIFIED); applied in Zhao 2026", "application: Genome Biology",
     "10.1186/s13059-026-04279-5 (application paper)", "github.com/churchill-lab/g2gtools", "none on GitHub; PyPI says MIT",
     "PyPI 0.2.7", "2025-04-01", "YES: needs a VCF to build the personal diploid genome",
     "NO: builds personal genomes and converts coordinates", "PARTIAL: projects one annotation onto the personal genome", "NO",
     "YES: used for the tomato F1 pseudogenomes (paper full text)", "EASY-MEDIUM (pip 0.2.7)",
     "Reference-building helper compatible with Two-Pass-b, not a competitor", "GitHub API + PyPI + NCBI PMC full text (PMC13832059)"],
    ["Salmon (--numBootstraps -> InfRV)", "Patro 2017", "Nature Methods", "10.1038/nmeth.4197", "github.com/COMBINE-lab/salmon", "BSD-3-Clause",
     "v2.13.0 (2026-12-09); bioconda 2.13.0", "2026-12-14", "NO",
     "PARTIAL: selective alignment + EM; paralog reads are still split by EM",
     "depends on the index (a two-parent pantranscriptome index can be used)", "YES: InfRV per transcript is a usable risk score",
     "YES: PhytoAnchor's own quantification backbone (tomato)", "EASY (bioconda)",
     "RECOMMENDED baseline 1: zero-install Risk-Coverage abstention from InfRV on the same index", "Crossref + GitHub API + conda + project scripts"],
]


def main() -> None:
    write_csv(TASK / "recommended_cross_species_manifest.csv", rice_panel(),
              ["sample_id", "srr", "bioproject", "tissue", "genotype", "layout", "sra_gb_est", "parent_a", "parent_b"])
    write_csv(TASK / "recommended_tomato_f1_panel.csv", tomato_panel(),
              ["sample_id", "srr", "all_runs", "bioproject", "biosample", "tissue", "stage", "genotype", "layout", "fastq_gb_est", "parent_a", "parent_b"])
    cand = candidates()
    for c in cand:
        c.setdefault("panel_gb_est", "n/a")
    with (TASK / "heldout_candidates.tsv").open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(CAND_COLS) + "\n")
        for c in cand:
            fh.write("\t".join(str(c.get(k, "n/a")).replace("\t", " ").replace("\n", " ") for k in CAND_COLS) + "\n")
    with (TASK / "competing_methods_matrix.tsv").open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(M_COLS) + "\n")
        for m in MATRIX:
            assert len(m) == len(M_COLS), m[0]
            fh.write("\t".join(x.replace("\t", " ") for x in m) + "\n")
    print("panels:", len(rice_panel()), len(tomato_panel()), "| candidates:", len(cand), "| matrix rows:", len(MATRIX))


if __name__ == "__main__":
    main()
