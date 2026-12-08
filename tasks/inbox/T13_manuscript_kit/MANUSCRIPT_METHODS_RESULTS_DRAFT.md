# PhytoAnchor: manuscript skeleton (Methods and preliminary Results)

> Status: **draft skeleton**, generated automatically by
> `scripts/sandbox/manuscript_tables/build_paper_tables.py`. Every number below is read
> from the result files at build time and cross-checked against Tables 1-3 and
> `figure_numbers.json` by `lint_retracted_claims.py`. Every DOI comes from
> `docs/verified_papers.json`. Cohorts that are still too small are marked with
> `[PLACEHOLDER: AWS_272_PILOT]` and must not be quoted as results.

## Title (working)

Cross-study transcriptome anchoring in crops: what survives leave-one-study-out
evaluation, and why coding-region RNA-SNPs are needed for sample identity

## Abstract (skeleton)

Public crop RNA-seq studies are dominated by genotype-by-study confounding, so random
splits overstate cross-study performance. We curate 3,261 tomato, 11,730
rice and 7,589 maize samples with a deterministic rule audit (Table 1), benchmark
normalisation methods under leave-one-study-out (LOSO) cross-validation (Table 2), and test
coding-region RNA-SNP fingerprints on real tomato libraries (Table 3).
[PLACEHOLDER: one quantitative sentence per result after the full-size cloud pilot.]

## Introduction (skeleton)

- Public expression archives are confounded: genotype and study co-vary, and removing batch
  effects can remove the biological signal [@confounding; @tomato].
- Cross-study normalisation methods differ in what they need (paired samples, shared
  genotypes) [@combat; @combatseq; @addon; @limma; @sva; @fsva; @ruv; @prps; @qn; @fsqn; @tdm; @yugene; @upc; @rankin; @xpn; @pxn].
- Genotype can be read from RNA-seq itself [@ngscHECKMATE; @mbv; @cellline; @g2p].
- Sequencing depth and library preparation bias constrain what a fingerprint can see
  [@depth; @seqc; @hexamer].
- [PLACEHOLDER: contribution paragraph after the full-size cloud pilot.]

## Methods

### Data curation

Bulk RNA-seq samples of tomato (3,261 samples from 208 studies),
rice (11,730 samples from 536 studies) and maize (7,589
samples from 321 studies) were audited with deterministic rules
(Table 1). Samples were kept as clean bulk (PASS), kept with a warning (WARN) or removed
(EXCLUDE): tomato 1.7%, rice 16.4% and maize 10.5%
were removed, mainly for non-bulk library strategies and non-target organisms
(Table 1). The maize pilot manifest (291
rows) lost 8 rows to non-target organism and
small-RNA contamination. Tomato organ labels were re-derived with extended rules: fruit went
from 0 to 549 samples and `other/unknown` from 677 to 47
(Table 1). Cultivar and study are strongly confounded in tomato (Cramer's V 0.847 over
1,126 wild-type bulk samples; 0.848 over all natural-cultivar samples), as reported for
other crops [@tomato; @plantpred].

### Evaluation protocol

Methods are evaluated with random 5-fold
stratified splits ("random split") and with leave-one-study-out (LOSO) cross-validation,
reporting Macro-F1. Because a held-out study often contains a single class, a guard marks
test folds with fewer than two classes as unscorable; such folds are reported, not scored.
Rank-invariant single-sample transforms and cross-study transforms are compared under
three classifiers (logistic regression, linear SVM, nearest centroid) on a synthetic cohort
whose genotype-by-study collinearity matches the real data.

### Normalisation methods under test

9 methods were run on the synthetic cohort with 10 random seeds, and 20
methods are catalogued with their applicability in the verified literature survey (Table 2):
ComBat [@combat], ComBat-seq [@combatseq], addon normalisation [@addon],
limma [@limma], SVA and frozen SVA [@sva; @fsva], RUV and RUV-III-PRPS
[@ruv; @prps], quantile and QN-target [@qn], FSQN [@fsqn], TDM
[@tdm], YuGene [@yugene], UPC [@upc], Rank-In [@rankin], XPN
[@xpn] and PXN [@pxn]. PXN needs paired samples or a connected bridge; with
shuffled or absent pairing it still returns a model and its hold-out error rises from
0.16224 to
0.31612 (shuffled pairing) and
0.35652 (disjoint blocks)
(Table 2), so it was not applicable to cohorts without shared samples.

### Neural prototypes

Two pathway-sparse networks and rank-based domain-adversarial prototypes were trained on a
synthetic cohort (2,000 genes, 6 studies, LOSO by study) with 8
seeds (Table 2). The promotion gate is a paired Wilcoxon test against the rank-invariant
baseline `tsp_rank` at p < 0.05.

### Subsampling ablation

One real tomato library (SRR1706546) was quantified twice: from the first 5M reads and
from a random sample of 5M reads drawn with seqtk. Transcripts were compared on log1p TPM
(Pearson, Spearman), per-transcript log2 fold changes and top-100 / top-1000 overlap
(Table 3, Fig. 4).

### Coding-region RNA-SNP fingerprints

Candidate SNPs were called in coding regions from RNA-seq reads with a two-pass gVCF
procedure so that homozygous-reference calls are retained; genotypes were kept as
homozygous only, and pairwise identity-by-state (IBS) distances were computed between
samples [@ngscHECKMATE; @g2p]. Samples whose mapped fraction fell below the Task 1
quality threshold were removed before any cross-study comparison. Separation was tested
with a two-sided Mann-Whitney U test on cross-study pairs, and AUROC is U divided by the
number of same-cultivar times different-cultivar pairs.

### Statistics

Paired Wilcoxon signed-rank tests compare each method with the un-normalised baseline
across seeds. Cramer's V measures cultivar-by-study collinearity. All numbers are produced
by the build script and checked by a linter; no value is typed by hand.

## Results (preliminary)

### Random-split accuracy does not transfer across studies

On the synthetic cohort, FSQN and ComBat-addon collapse under LOSO in all three
classifiers (logistic regression LOSO Macro-F1 0.261 ± 0.011 and 0.267 ± 0.012 versus
0.802 ± 0.105 for the un-normalised baseline; paired Wilcoxon p = 0.0020 and
0.0020). QN-target (0.858 ± 0.059) scores significantly above the baseline under
logistic regression and linear SVM; TDM (0.855 ± 0.051) under logistic regression and linear SVM; `tsp_rank` (0.859 ± 0.068) under none of the three classifiers
(Table 2, Fig. 2). The neural prototypes are significantly worse than `tsp_rank`
(PathwaySparseNet, probe mode: 0.232 versus 0.419; p = 0.0078) (Table 2).

### Real tomato data: little is directly usable

Of the tomato GEO series in our manifests, few yield a gene-level matrix that matches
labelled samples, and the usable matrices mix counts and FPKM (Fig. 1A; the audit snapshot
is stamped on the figure). The usable cohort therefore has to come from re-quantifying raw
reads. [PLACEHOLDER: AWS_272_PILOT]

### Real LOSO cohorts: proof of phenomenon, not method ranking

Cultivar cohort (23 samples, 5 studies, 23,009 genes):
random-split Macro-F1 is 0.947 to 1.000, and LOSO Macro-F1 ranges from
`yugene` (0.092) to `qn_target`, `ruvg_seg`, `upc_approx` (0.400) (Table 3, Fig. 1B). Every
held-out study is a single cultivar and one cultivar occurs in a single study, so each fold
is all-or-nothing and the mean is a count of whole-study hits. Tissue cohort
(76 samples, 6 studies, 18,662 genes): after the
single-class guard only 1 fold is scorable and 5 are not
(Table 3, Fig. 1C); `combat_addon` scores 0.000 on that fold. Neither
cohort supports a ranking among the remaining methods. [PLACEHOLDER: AWS_272_PILOT]

### How reads are subsampled changes which transcripts survive

The two 5M subsets of library SRR1706546 correlate strongly (Pearson 0.977,
Spearman 0.947) yet differ per transcript: the median absolute log2 fold
change is 0.170, the p95 is 3.549 log2 units (about 11.7
fold) and 11.3% of the 19,864 transcripts differ by more than
two-fold (Table 3, Fig. 4). Taking the head of a FASTQ file is therefore not a neutral
subsampling step [@depth; @hexamer].

### Coding-region RNA-SNPs identify cultivars across studies, platforms and organs

On 14 clean real tomato samples from 7 studies, the R2 panel
(29,310 sites, 0.0% heterozygous calls) separates same-cultivar
cross-study pairs (n = 12, median IBS 0.00077) from
different-cultivar pairs (n = 72, median IBS 0.02934):
U = 812/864, AUROC = 0.9398, p = 1.23e-06
(Table 3, Fig. 5). The separation only appears after two calling bugs were fixed and two
libraries with a mapped fraction below the quality threshold were removed (Fig. 5A).
Ailsa Craig pairs across nine years, single-end and paired-end platforms, and M82 pairs
across root and leaf (Fig. 5B). [PLACEHOLDER: AWS_272_PILOT]

### Reference-free k-mer fallback (simulation only)

In simulation, the allele-ratio distance between replicates of the same cultivar is
0.0016 and between different cultivars 1.4215
(Fig. 3). No real FASTQ has been processed with this tier.

## Limitations

- The cultivar cohort (23 samples) has single-cultivar folds and one cultivar
  absent from training when its study is held out. [PLACEHOLDER: AWS_272_PILOT]
- The tissue cohort (76 samples) has 1 scorable fold. [PLACEHOLDER: AWS_272_PILOT]
- The RNA-SNP proof uses 14 samples from 7 studies. [PLACEHOLDER: AWS_272_PILOT]
- The subsampling ablation uses one library. [PLACEHOLDER: AWS_272_PILOT]
- The neural prototypes were trained on 2,000 genes of a synthetic cohort. [PLACEHOLDER: AWS_272_PILOT]
- Counts and FPKM matrices were combined without gene-length correction.

## References

All DOIs are taken from `docs/verified_papers.json`.

1. *Anonymous (2014). A comprehensive assessment of RNA-seq accuracy, reproducibility and information content by the Sequencing Quality Control Consortium. *Nature Biotechnology*. https://doi.org/10.1038/nbt.2957
2. *Bolstad B.M. (2003). A comparison of normalization methods for high density oligonucleotide array data based on variance and bias. *Bioinformatics*. https://doi.org/10.1093/bioinformatics/19.2.185
3. *Ellis Shannon E (2018). Improving the value of public RNA-seq expression data by phenotype prediction. *Nucleic Acids Research*. https://doi.org/10.1093/nar/gky102
4. *Fort A (2017). MBV: a method to solve sample mislabeling and detect technical bias in large combined genotype and sequencing assay datasets. *Bioinformatics (Oxford, England)*. https://doi.org/10.1093/bioinformatics/btx074
5. *Franks Jennifer M (2018). Feature specific quantile normalization enables cross-platform classification of molecular subtypes using gene expression data. *Bioinformatics*. https://doi.org/10.1093/bioinformatics/bty026
6. *Hansen (2010). Biases in Illumina transcriptome sequencing caused by random hexamer priming. *Nucleic Acids Research*. https://doi.org/10.1093/nar/gkq224
7. *Hornung Roman (2017). Improving cross-study prediction through addon batch effect adjustment or addon normalization. *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btw650
8. *Johnson W. Evan (2007). Adjusting batch effects in microarray expression data using empirical Bayes methods. *Biostatistics*. https://doi.org/10.1093/biostatistics/kxj037
9. *Koenig Daniel (2013). Comparative transcriptomics reveals patterns of selection in domesticated and wild tomato. *Proceedings of the National Academy of Sciences*. https://doi.org/10.1073/pnas.1309606110
10. *Lee S (2017). NGSCheckMate: software for validating sample identity in next-generation sequencing studies within and across data types. *Nucleic acids research*. https://doi.org/10.1093/nar/gkx193
11. *Leek Jeffrey T (2007). Capturing Heterogeneity in Gene Expression Studies by Surrogate Variable Analysis. *PLoS Genetics*. https://doi.org/10.1371/journal.pgen.0030161
12. *Lê Cao Kim-Anh (2014). YuGene: A simple approach to scale gene expression data derived from different platforms for integrated analyses. *Genomics*. https://doi.org/10.1016/j.ygeno.2014.03.001
13. *Molania Ramyar (2023). Removing unwanted variation from large-scale RNA sequencing data with PRPS. *Nature Biotechnology*. https://doi.org/10.1038/s41587-022-01440-w
14. *Müller L (2025). RNA-seq-derived sequence variations are excellent features for cell line identification. *Computational and structural biotechnology journal*. https://doi.org/10.1016/j.csbj.2025.10.039
15. *Nygaard Vegard (2016). Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses. *Biostatistics*. https://doi.org/10.1093/biostatistics/kxv027
16. *Parker Hilary S. (2014). Removing batch effects for prediction problems with frozen surrogate variable analysis. *PeerJ*. https://doi.org/10.7717/peerj.561
17. *Piccolo Stephen R. (2013). Multiplatform single-sample estimates of transcriptional activation. *Proceedings of the National Academy of Sciences*. https://doi.org/10.1073/pnas.1305823110
18. *Risso Davide (2014). Normalization of RNA-seq data using factor analysis of control genes or samples. *Nature Biotechnology*. https://doi.org/10.1038/nbt.2931
19. *Ritchie Matthew E. (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research*. https://doi.org/10.1093/nar/gkv007
20. *Schadt EE (2012). Bayesian method to predict individual SNP genotypes from gene expression data. *Nature genetics*. https://doi.org/10.1038/ng.2248
21. *Shabalin Andrey A. (2008). Merging two gene-expression studies via cross-platform normalization. *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btn083
22. *Sui (2026). PXN Unlocks the Power of Public Gene Expression Data Through Cross-Technology Integration. *preprint*. https://doi.org/10.64898/2026.05.11.724309
23. *Tang Kailin (2021). Rank-in: enabling integrative analysis across microarray and RNA-seq for cancer. *Nucleic Acids Research*. https://doi.org/10.1093/nar/gkab554
24. *Tarazona S (2011). Differential expression in RNA-seq: a matter of depth. *Genome research*. https://doi.org/10.1101/gr.124321.111
25. *Thompson Jeffrey A. (2016). Cross-platform normalization of microarray and RNA-seq data for machine learning applications. *PeerJ*. https://doi.org/10.7717/peerj.1621
26. *Wu Zefeng (2024). Phenotype prediction in plants is improved by integrating large-scale transcriptomic datasets. *NAR Genomics and Bioinformatics*. https://doi.org/10.1093/nargab/lqae184
27. *Zhang Yuqing (2020). ComBat-seq: batch effect adjustment for RNA-seq count data. *NAR Genomics and Bioinformatics*. https://doi.org/10.1093/nargab/lqaa078
