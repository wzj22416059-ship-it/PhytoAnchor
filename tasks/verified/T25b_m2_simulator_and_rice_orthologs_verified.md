# Verified Receipt: T25b (Locked Synthetic IL RNA-seq Simulator & Rice Ortholog Builder)

- **Status**: `DONE (VERIFIED — LOCKED IN M2_sim_lock_receipt.json)`
- **Commits Verified**: `42356c089a5fa800daef719c77aa1bd91c712fa4` (`pc-zcode`) + pre-lock hotfix `37b844d84fb665fbd77664933c598572f71ae598` (`laptop-orchestrator`)
- **Verified By**: `laptop-orchestrator` (Antigravity), `2026-12-19`
- **Protocol Compliance**: `BENCHMARK_PROTOCOL.md` `v1.3-final` (`SHA-256: 7ff3d1e415c6fd3ce695d28f74e81e02e1d077013bec4d3b3bd10cc26fe0166d`)
- **Pre-Lock Fixes Applied Before Sealing**:
  1. Added Python 3.11 deterministic `_draw_binomial()` fallback (resolving 13 `AttributeError: binomialvariate` test failures under Python 3.11).
  2. Fixed `parent_cds_loci()` `elif m82_id:` → independent `if m82_id:` so 1:1 ortholog coordinates are populated from Track-A `orthologs.tsv`.
  3. Added optional `--meta-a` / `--meta-b` (`gene_meta.tsv`) support for pure-ID parent CDS FASTAs.
- **Checks Passed**:
  - `pytest` (WSL Python 3.11): `348 passed, 11 skipped, 0 failed` (`tests/test_sim_generator.py`: `35 passed`).
  - Real parent `M82 × LA0716` `DEV-SIM-01 --plan-only`: PASS (`28,874` loci, `26,009` families, `1,223/2,446` = `50.0%` BB wild PAV true-zero, `1,383` BB / `1,382` AA DEGs, `M1–M4 = 0`, `M5 = OFF`, introgressed `13.8%–18.9%`).
  - `preflight_selfaudit.py --report tasks/inbox/T25b_m2_simulator_and_rice_orthologs/REPORT_T25b.md`: `ok=true, problems=[], retraction_guard_ok=true`.
  - Sealed pre-tuning lock receipt at `tasks/verified/M2_sim_lock_receipt.json` (`locked: true`, `commit_sha: 37b844d84fb665fbd77664933c598572f71ae598`). Zero held-out FASTQs generated or accessed.
