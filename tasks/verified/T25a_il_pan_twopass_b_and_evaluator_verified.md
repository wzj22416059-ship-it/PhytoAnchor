# Verified Receipt: T25a (`il_pan` Two-Pass-b Integration & M2 Comparability Evaluator)

- **Status**: `DONE (VERIFIED)`
- **Commit Verified**: `b8185701c590485a10d2858505979f80b37ed83d` (`pc-deepseek`)
- **Verified By**: `laptop-orchestrator` (Antigravity), `2026-12-19`
- **Protocol Compliance**: `BENCHMARK_PROTOCOL.md` `v1.3-final` (`SHA-256: 7ff3d1e415c6fd3ce695d28f74e81e02e1d077013bec4d3b3bd10cc26fe0166d`)
- **Checks Passed**:
  - `pytest` (WSL Python 3.11): `313 passed, 11 skipped, 0 failed` on `b818570` (`348 passed, 11 skipped, 0 failed` combined with `T25b`).
  - `preflight_selfaudit.py --report tasks/inbox/T25a_il_pan_twopass_b_and_evaluator/REPORT_T25a.md`: `ok=true, problems=[], retraction_guard_ok=true`.
  - Write-scope & zero-look audit: zero touches to `BENCHMARK_PROTOCOL.md`, `scripts/sandbox/sim/`, `tasks/verified/`, or any held-out dataset.
  - Verified `Two-Pass-b` default + `--strict-pass2` ablation, orthogroup/Parent-A cross-chromosome block pruning, `D-P1-02`/`D-P3-02`/`D-P3-03`, `--parent-a/--parent-b` cross-species parameterization, `--num-bootstraps` `--thinningFactor` stripping, individual-gene `q_direct` vs `GROUP_ONLY` separation, exact `cgCPM_true` formula, and unique primary `G3` gene-block bootstrap statistic.
