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

> **T25a (Two-Pass-b, 2026-12-19).** The two-pass default is now
> `--two-pass-mode two_pass_b`: Parent-A PAV rows are retained in Parent-A BB
> blocks (anti-zeroing), while `--two-pass-mode strict_pass2` (or
> `--strict-pass2`) is the explicit strict-drop ablation.  Segment state is
> looked up only through the orthogroup's Parent-A (`m82_chr/start/end`)
> interval, not through Parent-B gene-id prefixes.  `--parent-a/--parent-b`
> labels the two parents everywhere (`M82`/`LA0716` defaults; e.g.
> `Nipponbare`/`93-11`).  `two_pass/pass2_denominators.tsv` and each
> `two_pass/logs/crop_<sample>.json` record `n_kept_transcripts`,
> `n_removed_transcripts` and `ref_length_bp`, with an explicit warning that
> per-sample Pass-2 TPM denominators differ.  Use `NumReads` or common-gene
> cgCPM for cross-sample comparison.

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

## T25a evaluator (M2 comparability benchmark)

`evaluate_comparability_benchmark.py` is the arm-independent M2 evaluator for
`BENCHMARK_PROTOCOL.md` v1.3-final §6–§8.  It consumes a tidy `truth` TSV
(`sample_id, gene_id, E_count, CDS_length_bp, chrom, start, end` plus optional
`orthogroup_id, homology_class, genotype_state, mismatch_stratum, is_true_deg,
is_true_zero, pav_parent, homolog_link`) and a long `arms` TSV (`arm, sample_id,
gene_id, NumReads, TPM` plus optional `InfRV_mean, InfRV_var, q_direct, q_group,
p_hat, prediction_scope, availability_status`).  Inputs are read only; the
evaluator never reads held-out FASTQs.

Primary outputs: `benchmark_gates.json` (G1–G6, M1–M4 strata, M5-ON/OFF when
`--m5-off-arms` is supplied) and `summary_table.tsv`.  Additional audit tables
are `arm_metrics.tsv`, `structural_absence_views.tsv`, `per_sample_eaurc.tsv`,
`g3_point_delta_eaurc.tsv`, `block_sizes.json`, `group_only_metrics.json` and
`evaluator_metadata.json`.

Implementation notes: `q_direct` is scored only on individual-gene error;
orthogroup sums are handled separately by `prediction_scope=GROUP_ONLY` /
`q_group`.  The primary universe is `E_count >= 10`; `cgCPM_true` and
`cgCPM_hat` use that same sample-specific universe.  B0 is constant risk, B1 is
higher predicted cgCPM, B2 is longer CDS, B3 is `-InfRV` with the Swish formula,
B4 is the true-loss oracle.  G3 is the median across samples of paired
ΔE-AURC, recomputed in 100 kb/shared-orthogroup gene-block bootstrap
replicates (`B=1000`, seed `20261218`), with block-size distribution and fixed
non-overlapping 100 kb bin sensitivity.  G5 is explicitly `NOT_EVALUABLE` until
cross-species PRJDB14723 inputs exist (zero-look policy); optional G6 is
evaluated only when `p_hat` is supplied.

## Known limitations (read before interpreting outputs)

1. **No real IL12-2 validation.** T21/T25a tests use synthetic M82/LA0716 toy
   data; the repository has no real IL12-2 12-library Pass-2 output.  Treat
   the code path as synthetic, not as a validated biological result.
2. **Pass-1 → Pass-2 circularity.** AA/AB/BB calls come from the same reads used
   for Pass 2; a misclassified segment can remove the other-parent reference and
   reinforce itself.  No independent genotype validation is included here.
3. **Pass-2 TPM denominators still differ by sample** even in `two_pass_b`.
   `two_pass/pass2_denominators.tsv` records kept/removed transcript counts and
   reference length; do not compare Pass-2 TPM across samples without common
   feature-set handling.  Prefer `NumReads` or cgCPM.
4. **PAV state without coordinates.** A PAV with no Parent-A interval remains
   unsegmented and is retained in both modes; two-pass block rules can only act
   on rows that have `m82_chr/start/end`.  The T25a unit tests cover mapped PAVs
   and cross-chromosome orthogroups, not unannotated coordinate-less PAVs in a
   real genome.
5. **G5/G6 are not validated here.** G5 requires the cross-species PRJDB14723
   bundle and G6 requires calibrated `p_hat`; absent inputs are reported
   `NOT_EVALUABLE` rather than promoted to pass.  The evaluator's G1 breakpoint
   and PAV subchecks also require explicit evidence arguments.
