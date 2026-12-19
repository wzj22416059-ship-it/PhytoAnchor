# T24 验收单：`M1-Fix` 合并双份 `T22` 审计 P0/P1 修复（VERIFIED）

- **Target-Agent**: `pc-deepseek`（commit `8f7e525`）
- **验收结论**：**PASS / VERIFIED（本机 WSL `starling` 独立复跑全库 `298 passed / 11 skipped / 0 failed`，退出码 `0`；`README.md`、`PROJECT_STATE.md`、`REPORT_T24_M1_FIXES.md` 全部 `preflight ok = true, retraction_guard_ok = true`）**
- **独立复核清单**：
  1. **双 P0 关闭**：`merge_wave2_and_run_cards.py` 新增 `--exclude-studies GSE151451` 硬排除（Wave-2 `40` 个 `GSE151451` GSM 被拦截，可入池上限更新为 `369`，导出 `excluded_studies_ledger.tsv`）；`PROJECT_STATE.md:85` 过期 `Solyc12g006820` 候选已加撤销限定。
  2. **Wave-2 合并与统计边界修复**：先 QC 后去重（pilot 失败时保留合格 wave2）、原始首行重复表头拦截（防 pandas 静默改名）、重复 QC 行映射率冲突报错、空/非 `SRR` 行过滤；`evidence_cards.py:369` 修复 `n_drop == 0` 返回 `NaN`；`study_dedup.py` 增加 `bridge_gsm_count` 与 `UNASSIGNED` 告警。
  3. **可复现统计回执补齐**：`scripts/verify/recompute_t09b_study_permutation.py` 无 RNG 穷举 630 种研究级分派，复现 `U = 812/864 (AUROC = 0.939815)` 与 `12/630 (p = 0.019048)`（含 `tests/test_t09b_permutation.py`）；`run_T01_clean_audit.py` 修复 Cramér's V 为 `0.847` 并重生成 `T01` 报告（含 `tests/test_t01_cramers.py`）。
  4. **工具链、隐私与诚实文案**：`preflight_selfaudit.py` 补全 `failed/errors/returncode` 与中文/反引号识别；`lint_retracted_claims.py` 增 `--files` 与 `--allow-retraction-context`；`tests/test_il_pan.py` 规避 Windows WSL `bash.exe`；`.gitignore` 忽略 `deliverables/` 与 `PRIVATE_DATASET_KEY.md`；可执行 `scripts/` 绝对路径归零；`README.md` / `PROJECT_STATE.md` / `scripts/sandbox/il_pan/README.md` 全面收窄口径。
  5. **严格遵守冻结边界**：`parse_il_pan_quant.py`、`build_dual_parent_pantranscriptome.py`、历史 `tasks/inbox/T01–T23` 与已跟踪 `deliverables/20261216_trackA_real_il_pan/` 均未改动。
