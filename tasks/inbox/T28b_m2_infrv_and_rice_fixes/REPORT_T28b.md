# REPORT T28b: InfRV Sample Variance and Rice Ortholog Builder Fixes

- Builder: `pc-zcode` (ZCode). Date: 2026-12-19. Scope: `P0-05`, `P1-07`, `P1-06` and the two P2 hygiene items of the dual-checker audit.
- Redlines held: no `PRJDB14723` data touched; no raw CDS committed; `score_comparability.py`, `evaluate_comparability_benchmark.py`, `scripts/sandbox/sim/`, `BENCHMARK_PROTOCOL.md` and `tasks/verified/` unchanged.

## 1. `P0-05`: InfRV variance (`extract_salmon_infrv.py`)

- Bootstrap variance is now the unbiased sample variance (`ddof=1`), as in `fishpond::computeInfRV`; `boot_cv` uses the same variance. `num_bootstraps < 2` stops the run.
- `--tx-map`: an identical `(tx_id, gene_id)` row repeated is one row; one transcript mapped to two genes is refused.
- Tests assert the exact `ddof=1` variance against a hand formula and that it differs from the population variance.

## 2. `P1-07`: whole-PAF-record best hit (`build_cross_species_orthologs.py`)

`reciprocal_best` now ranks whole PAF records by `(aligned_len, identity, min_coverage)` and returns the winning record itself, so identity and coverage always come from one alignment. A regression test feeds `(hit1, hit2)` and `(hit2, hit1)` and gets the same winner, including the audit's case of a longer alignment at equal identity.

## 3. `P1-06`: both parent CDS lengths, and the rebuilt rice table

- New columns `cds_length_a_bp` and `cds_length_b_bp`; `CDS_length_bp` stays as the Parent-A alias. `cds_length_b_bp` is empty only for Parent-A-only genes.
- The filtered CDS files are written next to the table in every build, not only when isoforms were collapsed.
- The table was rebuilt from the cached official CDS with the same minimap2 2.28 call and inputs as T26b (input SHA-256 unchanged).

| | T26b table | T28b table |
| :--- | ---: | ---: |
| Pairs 1:1 | 22,880 | 22,176 |
| HIGH / MEDIUM | 20,202 / 2,678 | 19,743 / 2,433 |
| Nipponbare-only / 93-11-only | 6,532 / 14,478 | 7,236 / 15,182 |

Pair-by-pair change under the whole-record rule: 813 pairs lost (all now Nipponbare-only), 109 gained, 156 kept with another partner; among the 22,067 common pairs 164 changed at least one of identity, coverage or tier.

- `|log2(len_b / len_a)| >= 0.5`: 725 of 22,176 pairs (3.3 %); `>= 1`: 2 pairs; median 0.003.
- Organelle or unplaced: 6 pairs and 138 Nipponbare-only genes on the chloroplast; none on mitochondrion.
- Track A consumes the new table with `--parent-a Nipponbare --parent-b 93-11`, exit 0, 66,770 transcripts, zero FASTQ.
- New SHA-256 values and the full change record are in `tasks/inbox/T26b_rice_orthologs_and_infrv/rice_ortholog_summary.json` under `revision` and `t28b`.

## 4. Verification

- `tests/test_extract_salmon_infrv.py`: 21 passed. Full `pytest`: 380 passed, 11 skipped.

## 5. Points for the reviewer

1. The ranking key changed from the Track-A score (`matching bases x min coverage`) to the audit's `(aligned_len, identity, min_coverage)`. The 704 fewer pairs are a consequence of that key, not of the field-mixing bug alone: a long low-coverage alignment can now beat a shorter high-identity one and then fail the MEDIUM coverage floor. If the tomato table keeps its old key, the two tables are no longer ranked by the same rule.
2. Only a multiple-record tie that is exact on all three key members depends on input order; such records carry identical identity and coverage, so the written fields are the same.
3. As in T26b, the bootstrap file layout has only been exercised on files written by the extractor's own writer.
