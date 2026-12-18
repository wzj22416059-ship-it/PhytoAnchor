# M82 × LA0716 dual-parent pan-transcriptome

Quantify M82, LA0716 and their introgression lines against one reference that holds
both parents, so that LA0716 genes absent from M82 are still measured.  Python
standard library only, plus `salmon` for quantification; the runner is bash and
optionally uses `seqtk`.

> **T21 v2 (commit `0dc1d9d`) changes.** The v1 1:1-pair/PAV model is extended with
> three-tier homology groups, native Salmon count matrices, uniform read
> subsampling and an optional per-sample two-pass reference crop.  The exact
> limitations of this commit are listed at the bottom of this file; read them
> before interpreting `AA/AB/BB`, `true PAV` or two-pass TPM.

## Use

```bash
# 1. merged CDS fasta + transcript map.  Strict 1:1 pairs are ORTHO_1TO1.
#    Optional --homolog-links TSV has la_id, m82_id (ident, cov columns are
#    retained if present; this script does not threshold them) and makes
#    HOMOLOG_LINKED groups.  True unpaired genes are TRUE_PAV.
python build_dual_parent_pantranscriptome.py \
    --m82-cds M82_T2T.cds.fa --la-cds LA0716_T2T.cds.fa \
    --ortho orthologs.tsv --homolog-links homolog_links.tsv \
    --sly-map m82_to_solyc.tsv \
    --out-dir pan

# 2. every sample named explicitly: sample_id,r1,r2,group,replicate
#    Optional T21 flags: uniform subsampling (N reads per sample; default 0 =
#    full depth), seed, two-pass, and forced index rebuild.
bash run_il_pan_salmon.sh \
    --samplesheet samplesheet.csv \
    --pantranscriptome pan/m82_la0716_pantranscriptome.fa \
    --map pan/pantranscriptome_index_map.tsv \
    --out-dir il_pan_out --threads 8 \
    --subsample-reads 2000000 --subsample-seed 42 --two-pass
# add --rebuild-index to delete/recreate <out-dir>/salmon_index; it cannot be
# combined with SALMON_INDEX, which reuses an existing index.
```

Salmon output that already exists can be summarised without the runner:

```bash
python parse_il_pan_quant.py --samplesheet quant_samplesheet.csv \
    --map pan/pantranscriptome_index_map.tsv --out-dir il_pan_out
# quant_samplesheet.csv: sample_id,quant_sf_path,group,replicate
# --allow-missing-transcripts is required for a two-pass crop output.
```

## Inputs

`orthologs.tsv`: `m82_id`, `la_id`, `chr`, `start`, `end`, `tier` (HIGH or MEDIUM),
with the M82 coordinates of each pair.  An M82-only row with empty `la_id` supplies
coordinates for a true M82 PAV.  `m82_to_solyc.tsv` (optional): `m82_id`, `sly_id`.
`homolog_links.tsv` (optional T21): `la_id`, `m82_id` plus optional `ident`, `cov`;
each LA id may link to only one M82 orthogroup and links must not conflict with a
strict 1:1 pair.

The samplesheet lists one library per sample.  Pooled or barcode-labelled
libraries must be demultiplexed first.

Environment overrides for the runner: `SALMON_BIN`, `SEQTK_BIN` (set empty to
force the Python Algorithm-R fallback), `IL_PAN_PYTHON`, `SALMON_INDEX` (reuse an
index; cannot be combined with `--rebuild-index`), `SALMON_QUANT_FLAGS`.

## Outputs (`il_pan_out`)

### v1 core outputs

| file | content |
|---|---|
| `il_unified_gene_tpm.tsv` | genes × samples TPM; both alleles of an ortholog summed, parent-specific genes kept; every column sums to 1e6 |
| `il_unified_gene_tpm_sly_indexed.tsv` | the same values keyed by Solyc gene id, the shape `coexpr_engine.load_expression` reads |
| `il_allelic_ratio_by_gene.tsv` | `la_frac` = LA0716 reads / (M82 + LA0716 reads) per ortholog with at least 10 reads |
| `il_breakpoints.bed`, `il_segments.tsv` | AA / AB / BB segments per sample and chromosome |
| `il_introgression_summary.json` | per-sample introgression summary and the parameters used |
| `strandedness_check.jsonl` | the library type salmon detected for each sample |

### T21 outputs and parameters

| item | content |
|---|---|
| `pantranscriptome_index_map.tsv` | adds `homology_tier` ∈ `ORTHO_1TO1` / `HOMOLOG_LINKED` / `TRUE_PAV`; `tier` may be `HOMOLOG_LINKED`; mixed groups are not allele-resolvable |
| `pantranscriptome_build_summary.json` | adds three-tier counts and homolog-group counts; `homolog_links` rows with `ident`/`cov` are not thresholded here |
| `il_unified_gene_counts.tsv` | **Salmon estimated counts (`NumReads`, fractional)** summed per orthogroup; same row/sample order as the TPM matrix. This is not an integer raw-read count and needs a DE-appropriate rounding/offset model |
| `il_unified_gene_counts_sly_indexed.tsv` | Solyc-keyed estimated counts (present when a Solyc bridge exists; shared Solyc ids are summed) |
| `il_unified_gene_counts_m82_indexed.tsv` | M82-keyed estimated counts; LA-only PAVs without an M82 gene use the orthogroup id as deterministic fallback |
| `subsample/N<N>_s<SEED>/` | uniform subsampled FASTQ (seqtk sample if available; otherwise Python Algorithm R with the same selected record indices for R1/R2; never `head`) |
| `two_pass/refs/<sample>.fa`, `.map.tsv` | per-sample cropped reference and map for `--two-pass` |
| `two_pass/index/<sample>/`, `two_pass/quant/<sample>/` | per-sample Salmon index and Pass-2 quant output |
| `two_pass/il_unified_gene_counts*.tsv`, `two_pass/il_unified_gene_tpm*.tsv` | Pass-2 counts/TPM in base, Solyc-indexed and M82-indexed views |

`--homolog-links` groups are summed by `orthogroup_id`; `la_frac` rows for
homolog-linked groups have `segment_callable=0` and are excluded from breakpoint
calling.  The `--subsample-reads N` value is reads (or read pairs for paired-end
samples) retained per sample; `--subsample-seed` defaults to 42.  `--two-pass`
first quantifies every sample against the full dual-parent pan-transcriptome,
calls AA/AB/BB per sample, crops each sample's reference and re-quantifies it.

## Before trusting a run

- Read `pantranscriptome_build_summary.json`: pairs without coordinates,
  homologous groups without coordinates and orthologs whose alleles have identical
  CDS are reported there.  Alleles that are not resolvable are never used for
  segments.
- `la_frac` is only interpretable where reads cover sites that differ between the
  parents.  A gene called AB has to be seen together with its neighbours, which is
  why segments need `--min-genes` genes.
- The segment caller expects reads from one library per sample.  Pooled or
  barcode-labelled libraries have to be demultiplexed first.

## Known limitations at `0dc1d9d` (read before using two-pass)

1. **LA0716 `is_pav` is always kept.** `select_transcripts_for_two_pass()` adds
   every `parent=LA0716, is_pav=1` transcript before the AA/AB/BB state check,
   including PAVs with a known interval in AA/AB.  The headline “AA keeps only
   M82” therefore does not hold for true LA0716 PAVs; only strict 1:1/PAV with
   coordinates follow the AA/AB/BB rules.
2. **M82-only PAV handling is asymmetric.** A `parent=M82, is_pav=1` row whose
   M82 interval falls in BB is dropped, even when no LA homolog exists; an
   M82 PAV with no coordinates is retained (state is unsegmented).  Review this
   asymmetry before treating Pass-2 as a matched reference: the report's
   “true PAV retained” statement is not symmetric between parents.
3. **Pass-2 TPM denominators drift by sample.** Each sample is quantified
   against its own cropped reference and its TPM column is normalized to sum
   to 1e6 after different alleles/PAVs were removed.  `max_abs_column_sum_deviation_from_1e6`
   only checks that each column sums to 1e6; it does not make the columns
   comparable.  Use counts with a common normalization, or recompute a common
   feature-set denominator, before comparing Pass-2 TPM across samples.
4. **No real IL12-2 validation.** The T21 tests use synthetic M82/LA0716 toy
   data; the repository has no real IL12-2 12-library Pass-2 output.  Treat
   T21 as a synthetic code path, not a validated biological result.
5. **Pass-1 → Pass-2 circularity.** AA/AB/BB calls come from the same reads used
   for Pass 2; a misclassified segment can remove the other-parent reference and
   reinforce itself.  No independent genotype validation is included here.
