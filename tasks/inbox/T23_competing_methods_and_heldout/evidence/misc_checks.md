# T23 misc registry checks (live, 2026-12-19)

One line per check: what was requested, what came back. No read data and no expression matrix was requested.

## Venue evidence for the selective-prediction papers

- `https://jmlr.org/papers/v11/` -> HTTP 200. Entry: "On the Foundations of Noise-free Selective Classification", Ran El-Yaniv, Yair Wiener; (53):1605-1641, 2010; abstract page `/papers/v11/el-yaniv10a.html`. No DOI is registered for JMLR articles.
- arXiv API `id_list=1705.08500,1901.09192,1805.08206,2211.15259` -> HTTP 200.
  - 1705.08500v2 published 2017-05-23, comment none, journal_ref none
  - 1901.09192v4 published 2019-01-26, comment "Accepted to ICML 2019"
  - 1805.08206v4 published 2018-05-21, comment "Accepted to ICLR 2019"
  - 2211.15259v2 published 2022-11-28, journal_ref "ICLR 2023 (oral)"
- `https://papers.nips.cc/paper_files/paper/2017` -> HTTP 200; "Selective Classification for Deep Neural Networks" is listed (hash `4a8423d5e91fda00bb7e46540e2b0cf1`).
- `https://proceedings.mlr.press/v97/` -> HTTP 200; "SelectiveNet: A Deep Neural Network with an Integrated Reject Option" is listed.
- OpenReview API (v1 and v2) -> HTTP 403 at check time; OpenAlex -> HTTP 429 at check time. The two ICLR venues therefore rest on the arXiv author fields only.
- arXiv:1805.08206 PDF, page 4: "we define the Excess-AURC (E-AURC) as E-AURC(k,f|Vn) = AURC(k,f|Vn) - AURC(k*,f|Vn). E-AURC is a unitless measure in [0, 1]".
- arXiv:1901.09192 PDF: the string "AURC" does not occur. arXiv:2211.15259 PDF: AURC is proposed as the primary metric, "E-AURC" does not occur.

## Tomato F1 paper and its data (TOM-01-A)

- NCBI PMC full text of PMC13832059 (DOI 10.1186/s13059-026-04279-5), data availability statement only: RNA-seq under PRJNA1348326; HiFi reads and genome assemblies under PRJNA807529; assemblies and annotations at `http://ted.bti.cornell.edu/ftp/tomato_genome/` and Zenodo DOI 10.5281/zenodo.22143443. Crosses named in the Methods: NC EBR-1 x S. pimpinellifolium LA2093 (reciprocal hybrids generated), TA209 x S. neorickii LA2133, M82 x S. pennellii LA0716; pseudogenomes of NC EBR-1 and TA209 built with g2gtools on Heinz 1706 v4.0. No results table or supplementary file was opened.
- ENA filereport PRJNA1348326: 273 runs, study SRP636963, first public 2026-06-06, all PAIRED / RNA-Seq / Illumina NovaSeq 6000, fastq_bytes 1500.5 GB, sra_bytes empty. 91 BioSamples (NCBI efetch); genotype is in the SRA experiment title (`M82_Pericarp_MG_rep2`), each BioSample has three runs labelled rep1-rep4. Table: `PRJNA1348326_samples.tsv`.
- Zenodo API record 22143443 -> concept DOI resolves to record 24970753 "Genome assemblies and annotations" (creators Zhao Jiantao, Nicolas Philippe, Xu Yimin, Vrebalov Julia, ...). Files: M82.fa.gz 225.4 MB, M82.gff3.gz 4.4 MB, Pennellii.fa.gz 276.4 MB, Pennellii.gff3.gz 4.2 MB, TA209, NCEBR-1, Neorickii, Pimpi (fa + gff3 each).
- Ranged GET (first byte): `zenodo.org/api/records/24970753/files/M82.fa.gz/content` 206 / 225374610 bytes; `M82.gff3.gz` 206 / 4425036; `Pennellii.fa.gz` 206 / 276414150; `Pennellii.gff3.gz` 206 / 4204724.
- `https://ted.bti.cornell.edu/ftp/tomato_genome/` -> HTTP 200; sub-directories `M82/`, `Neorickii_LA2133/`, `Pennellii_LA0716/`, `genome_reseq/`.
  - `M82/`: M82.cds.fa.gz, M82.fa.gz, M82.gff3.gz, M82.pep.fa.gz. Ranged GET: M82.fa.gz 206 / 225374610; M82.cds.fa.gz 206 / 12269827; M82.gff3.gz 206 / 4425036.
  - `Pennellii_LA0716/`: Pennellii_LA0716.gff3.gz, _CDS.fa.gz, _genome.fa.gz, _pep.fa.gz. Ranged GET: genome.fa.gz 206 / 270592277; CDS.fa.gz 206 / 12436251; gff3.gz 206 / 4141893.
- NCBI Assembly (E-utilities + Datasets report):
  - GCA_056248605.1 ASM5624860v1, Solanum pennellii, isolate LA0716 (BioSample SAMN25893761), Cornell University, contig N50 11.5 Mb, no NCBI annotation; directory `GCA/056/248/605/` listing HTTP 200.
  - GCA_056248525.1 ASM5624852v1, S. neorickii, isolate LA2133 (SAMN25893760), Cornell.
  - GCA_027704885.1 ASM2770488v1, S. lycopersicum, Cornell (M82 hit), scaffold level; directory listing HTTP 200.
  - GCA_057925745.1, S. pennellii LA0716, Institute of Advanced Agricultural Sciences, "Complete Genome", contig N50 91.5 Mb, no NCBI annotation.
  - GCF_001406875.1 SPENNV200, S. pennellii, RefSeq annotation release 101 (2019-01-18), contig N50 60 kb.

## Cross-species references (NCBI Assembly directory listings, all HTTP 200)

- GCF_034140825.1_ASM3414082v1 (AGIS1.0, cultivar Nipponbare, BioSample SAMN36344332; RefSeq annotation GCF_034140825.1-RS_2024_06; contig N50 31.1 Mb): genomic.fna.gz, cds_from_genomic.fna.gz, genomic.gff.gz, protein.faa.gz, rna_from_genomic.fna.gz.
- GCA_000004655.2_ASM465v1 (93-11, BIG annotation 2015-03-23; contig N50 23 kb): genomic.fna.gz, cds_from_genomic.fna.gz, genomic.gff.gz, protein.faa.gz, rna_from_genomic.fna.gz.
- GCA_052000235.1_ASM5200023v1 (isolate 9311, Zhejiang University, 2025-08-13; contig N50 31.6 Mb): genomic.fna.gz only.
- GCA_055690895.1_NARO_Osaus_Kasalath_r1.0 (cultivar Kasalath; contig N50 18.5 Mb): genomic.fna.gz only.
- GCF_000001735.4_TAIR10.1 (Col-0, reference genome): fna, cds, gff, protein, rna present.
- GCA_990133676.1 (C24), GCA_965638225.1 (Ler-0), GCA_965638165.1 (Cvi-0): genomic.fna.gz only.
- GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0 (reference genome): fna, cds, gff, gbff, protein, rna present.
- GCA_003185045.1_Zm-Mo17-REFERENCE-CAU-1.0: fna, cds, gff, gbff, protein, rna present.

Individual files inside NCBI directories were not byte-checked; only the directory listings were read.

## Candidate project metadata (ENA + NCBI)

- PRJDB14723 (DRP011664): 32 runs / 32 BioSamples, PAIRED, RNA-Seq, Illumina HiSeq 4000, fastq_bytes 286.8 GB, sra_bytes empty. Sample titles from the ENA sample XML (`NIP-9311, 7dap embryo, rep 1`). Tables: `PRJDB14723_samples.tsv`, `PRJDB14723_sample_titles.tsv`.
- PRJNA914316 (GSE221446): 12 runs / 12 BioSamples, PAIRED, NovaSeq 6000, 30.9 GB; experiment titles C24 (3), Col (3), hybrid (6), seedlings.
- PRJNA871886 (GSE211714): 74 BioSamples, PAIRED, DNBSEQ-G400, 135.3 GB; genotype codes (102F, 102R, ...) not decoded.
- PRJNA923128 (SRP417116): 1152 runs, PAIRED, NovaSeq 6000, 3366.4 GB; sample names coded (AA1_3, ...), not decoded.
- PRJNA1297979 (SRP636993): 4 PAIRED RNA-seq runs, 28.9 Gb bases (SRA esummary).
- PRJNA168014 (GSE38480): SINGLE, Genome Analyzer II, 2012. PRJNA930042 (GSE224196): SINGLE, 9 RNA-seq runs of 133.
- Overlap check: `grep -rl "PRJNA1348326\|PRJDB14723\|PRJNA914316" data/ docs/` -> no file; `t14_maize_4.csv` already uses GSE39232 (B73 x2, Mo17 x2).
