# Verified Receipt: T26b (Real Rice `Nipponbare × 93-11` Ortholog Table & Salmon `InfRV` Extractor)

- **Status**: `DONE (VERIFIED)`
- **Commit Verified**: `13f6174d0622d995ff06b008ecd273f04776afe2` (`pc-zcode`)
- **Verified By**: `laptop-orchestrator` (Antigravity), `2026-12-19`
- **Protocol Compliance**: `BENCHMARK_PROTOCOL.md` `v1.3-final` (`G5` prerequisite + `B3 InfRV` extractor)
- **Checks Passed**:
  - WSL Python 3.11 full `pytest`: `375 passed, 11 skipped, 0 failed` (includes 16 new `tests/test_extract_salmon_infrv.py` tests).
  - Live real-Salmon verification: `extract_salmon_infrv.py --quant S26G0052_rep1=<real Salmon 2.13.0 dir>` exited 0 on `35,361` transcripts (`bootstraps.gz` binary double layout + exact `Swish InfRV` verified on real data).
  - Real rice `Nipponbare (GCF_034140825.1) × 93-11 (GCA_000004655.2)` ortholog table (`rice_nipponbare_9311_orthologs.tsv.gz`, 0.95 MB): `22,880` 1:1 pairs (`20,202 HIGH`, `2,678 MEDIUM`, `656` cross-chromosome with Parent-A coords), Track-A `build_dual_parent_pantranscriptome.py --parent-a Nipponbare --parent-b 93-11` smoke-passed (`66,770` transcripts).
  - `preflight_selfaudit.py --report tasks/inbox/T26b_rice_orthologs_and_infrv/REPORT_T26b.md`: `ok=true, problems=[], retraction_guard_ok=true`.
  - Strict zero-look compliance: zero `PRJDB14723` FASTQs/SRAs downloaded or read; zero raw `.fna.gz` committed.
