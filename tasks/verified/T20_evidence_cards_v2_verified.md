# T20 验收单：证据卡 v2（支持感知排序 + GO + GSE151451 外部复现 + Wave-2 一键合库）（VERIFIED + HARDENED IN T24）

- **Target-Agent**: `pc-deepseek`（功能提交 `b7f05ae`、调度 `0ffbed1`；经 `T22` 双独立审计并在 `T24` `8f7e525` 完成安全加固）
- **验收结论**：**PASS / VERIFIED（核心功能与合成合库全部通过；真实 Wave-2 TPM/QC 待 AWS 回传后入池）**
- **本地独立核验**：WSL `starling` 全库 `298 passed / 11 skipped / 0 failed`（含 `tests/test_wave2_merge.py` 6 项 + `tests/test_evidence_cards.py`）；`Codex 19045` 独立复算全部 300 行 `r_within_shrunk` 与 `r_within_lcb90` 最大误差分别为 `0` 与 `1.11e-16`。
- **核验要点与 T24 加固**：
  1. **支持感知排序与分级**：`r_within_shrunk`（默认 `k = 5.0`）、`r_within_lcb90`（文档明确为启发式保守下界，非覆盖校准 DL 90% CI）、`GOLD/SILVER/BRONZE/LOW_SUPPORT/CONFLICT` 分级（`117/77/30/76/0`）与 PI 高亮 40 行（30 replicated + 10 conflict）全部复现；`T24` 修复 `n_drop == 0` 误判稳定为 `NaN`。
  2. **`GSE151451` 严格隔离与防泄漏**：确认 `evidence_cards.py` 从未将 `GSE151451`（`n = 507`）混入 M2/M3；`T24` 在 `merge_wave2_and_run_cards.py` 补齐 `--exclude-studies GSE151451` 硬排除（拦截 Wave-2 清单中 40 个 `GSE151451` GSM，可入池上限由 `409` 下修为 `369`）、先 QC 后去重、原始重复表头拦截与 QC 冲突报错。
  3. **撤回守卫**：`Solyc12g006820 != SlASAT1` 守卫已接入 `preflight_selfaudit.py` 并经 `T24` 修复反引号误报与 `PROJECT_STATE.md:85` 旧行，现 `README.md` / `PROJECT_STATE.md` 均 `ok = true`。
