# REPORT T26b: Real Rice Ortholog Table and Salmon InfRV Extractor

- Builder: `pc-zcode` (ZCode). Date: 2026-12-19. Protocol: `BENCHMARK_PROTOCOL.md` `v1.3-final`.
- Redlines held: no `PRJDB14723` FASTQ or SRA was downloaded or read; no Salmon was run; no raw CDS file was committed; `BENCHMARK_PROTOCOL.md`, `scripts/sandbox/sim/`, `score_comparability.py` and `tasks/verified/` were not touched.

## 1. Real `Nipponbare x 93-11` ortholog table

Inputs (downloaded to a scratch directory outside git; SHA-256 recorded in `rice_ortholog_summary.json`):

| Parent | Assembly | Records | Genes after isoform collapse |
| :--- | :--- | ---: | ---: |
| Nipponbare | `GCF_034140825.1` (AGIS1.0) | 42,933 | 29,416 (4 dropped, shorter than 90 bp) |
| 93-11 | `GCA_000004655.2` (ASM465v1) | 37,358 | 37,358 |

What the real NCBI headers needed, and what changed in `build_cross_species_orthologs.py`:

- One record per isoform: 6,566 Nipponbare genes have several (up to 50). The builder now keeps the longest CDS per gene (`--no-collapse` keeps all).
- Gene id: Nipponbare has `[gene=LOC...]`, 93-11 `[locus_tag=OsI_...]`; the fallback order is `gene`, `locus_tag`, `protein_id`.
- No `[chromosome=]` in `cds_from_genomic` headers. The chromosome comes from an accession map: Nipponbare's assembly report (`--accession-map-a`, RefSeq accession column) and, for 93-11 (NCBI serves no assembly report), `93-11_accession_map.tsv` resolved through NCBI E-utilities on 2026-12-19 (`CM000126`-`CM000137` = chromosomes 1-12). Coordinates are the genomic span of `[location=join(...)]`.
- Track A refused four chloroplast CDS shorter than its 90 bp floor, so the builder drops them before pairing (`--min-cds-bp`, default 90).
- The collapsed CDS are written next to the table (`*_parent_a.cds.fa`, `*_parent_b.cds.fa`, plain `>gene_id` headers) so Track A reads both parents with one id regex.

Result (`rice_nipponbare_9311_orthologs.tsv.gz`, 0.95 MB, committed; SHA-256 in the summary):

| Pairs 1:1 | HIGH | MEDIUM | Cross-chromosome | Nipponbare-only | 93-11-only |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 22,880 | 20,202 | 2,678 | 656 | 6,532 | 14,478 |

- minimap2 2.28 (`-k 11 -w 5 -n 2 -m 20`, aligned length >= 120), run under WSL; about 40 s.
- Track-A smoke: `build_dual_parent_pantranscriptome.py --parent-a Nipponbare --parent-b 93-11` consumed the table with exit 0: 66,770 transcripts, 22,880 pairs, every pair with coordinates, zero FASTQ.
- Reproducible command:
  `python build_cross_species_orthologs.py --cds-a <Nipponbare cds.fna.gz> --cds-b <93-11 cds.fna.gz> --parent-a Nipponbare --parent-b 93-11 --minimap2 minimap2 --accession-map-a <GCF_034140825.1 assembly report> --accession-map-b 93-11_accession_map.tsv --out rice_nipponbare_9311_orthologs.tsv`

## 2. `extract_salmon_infrv.py`

Reads `quant.sf`, `aux_info/meta_info.json` and `aux_info/bootstrap/bootstraps.gz` and writes `sample_id, gene_id, NumReads, TPM, InfRV_mean, InfRV_var, InfRV, boot_cv`, the columns `evaluate_comparability_benchmark.py` keeps. `InfRV = max(0, (var - mean) / (mean + 5)) + 0.01` with mean and population variance over the bootstraps; `boot_cv = sd / (mean + 1)`. `--tx-map` sums transcripts per gene in every bootstrap before anything is computed. `num_bootstraps = 0`, a missing file, a transcript missing from the map and a bootstrap file whose size fits neither float32 nor float64 stop the run.

## 3. Verification

- `tests/test_extract_salmon_infrv.py`: 16 tests, including the binary `bootstraps.gz` round trip in both widths, the exact InfRV formula and the real rice headers.
- Full `pytest`: 364 passed, 11 skipped.
- One existing test in `tests/test_sim_generator.py` was adjusted: a repeated gene id is now an isoform, not an error.

## 4. Not verified, and points for the reviewer

1. The bootstrap layout (one bootstrap after another, each over the targets in `quant.sf` order) is Salmon's documented layout, but no Salmon run exists on this machine and the extractor has only seen files written by its own writer. Check one real `bootstraps.gz` before relying on it.
2. 93-11 has 14,478 genes without a Nipponbare hit against 6,532 the other way, and 6,818 transcripts in the pantranscriptome share an exact CDS sequence. Both come from the annotations, not from the builder, but they will inflate `PAV` and `duplicate_sequence` counts in `G5`.
3. The 656 cross-chromosome pairs are kept as MEDIUM with their Parent-A coordinates, as T25a requires. The tier thresholds are the tomato ones.
4. The tier and coverage columns of the committed table were produced with a bioconda minimap2 build downloaded for this task; a different minimap2 version may change a few borderline pairs.
