# M82 × LA0716 dual-parent pan-transcriptome

Quantify M82, LA0716 and their introgression lines against one reference that holds
both parents, so that neither parent is favoured and LA0716 genes absent from M82 are
still measured.  Python standard library only, plus `salmon` for the quantification.

## Use

```bash
# 1. merged CDS fasta + transcript map (one orthogroup id per 1:1 pair, PAV ids for the rest)
python build_dual_parent_pantranscriptome.py \
    --m82-cds M82_T2T.cds.fa --la-cds LA0716_T2T.cds.fa \
    --ortho orthologs.tsv --sly-map m82_to_solyc.tsv \
    --out-dir pan

# 2. every sample named explicitly: sample_id,r1,r2,group,replicate
bash run_il_pan_salmon.sh \
    --samplesheet samplesheet.csv \
    --pantranscriptome pan/m82_la0716_pantranscriptome.fa \
    --map pan/pantranscriptome_index_map.tsv \
    --out-dir il_pan_out --threads 8
```

Salmon output that already exists can be summarised without the runner:

```bash
python parse_il_pan_quant.py --samplesheet quant_samplesheet.csv \
    --map pan/pantranscriptome_index_map.tsv --out-dir il_pan_out
# quant_samplesheet.csv: sample_id,quant_sf_path,group,replicate
```

## Inputs

`orthologs.tsv`: `m82_id`, `la_id`, `chr`, `start`, `end`, `tier` (HIGH or MEDIUM), with
the M82 coordinates of each pair. `m82_to_solyc.tsv` (optional): `m82_id`, `sly_id`.

## Outputs (`il_pan_out`)

| file | content |
|---|---|
| `il_unified_gene_tpm.tsv` | genes × samples TPM; both alleles of an ortholog summed, parent-specific genes kept; every column sums to 1e6 |
| `il_unified_gene_tpm_sly_indexed.tsv` | the same values keyed by Solyc gene id, the shape `coexpr_engine.load_expression` reads |
| `il_allelic_ratio_by_gene.tsv` | `la_frac` = LA0716 reads / (M82 + LA0716 reads) per ortholog with at least 10 reads |
| `il_breakpoints.bed`, `il_segments.tsv` | AA / AB / BB segments per sample and chromosome |
| `il_introgression_summary.json` | per-sample introgression summary and the parameters used |
| `strandedness_check.jsonl` | the library type salmon detected for each sample |

## Before trusting a run

- Read `pantranscriptome_build_summary.json`: pairs without coordinates and orthologs
  whose alleles have identical CDS are reported there.  The latter are never used for
  segments, because salmon cannot tell the alleles apart.
- `la_frac` is only interpretable where reads cover sites that differ between the
  parents.  A gene called AB has to be seen together with its neighbours, which is why
  segments need `--min-genes` genes.
- The segment caller expects reads from one library per sample.  Pooled or
  barcode-labelled libraries have to be demultiplexed first.
