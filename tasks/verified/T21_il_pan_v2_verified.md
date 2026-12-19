# T21 验收单：IL/BIL 双亲泛转录组 v2（三层同源 + 原生估计计数 + 均匀抽稀 + Two-Pass 骨架）（VERIFIED · SYNTHETIC-ONLY）

- **Target-Agent**: `pc-deepseek`（commit `0dc1d9d`；文档与限制口径已在 `T24` `8f7e525` 补齐）
- **验收结论**：**PASS / VERIFIED（严格限定为合成夹具代码路径验证；Two-Pass 语义修正与真实数据评测留待 `M0` 冻结后的 `T25`）**
- **本地独立核验**：`0dc1d9d` 在 Git Bash 前置与 WSL Linux 均复现 `273 passed / 11 skipped`（`tests/test_il_pan.py` 30 项全过）；`d3abfb9` 合并 `T24` 后本机 WSL 复现 `298 passed / 11 skipped / 0 failed`。
- **已验证能力（合成夹具）**：
  1. `build_dual_parent_pantranscriptome.py`：`--homolog-links` 三层同源分组（`ORTHO_1TO1` / `HOMOLOG_LINKED` / `TRUE_PAV`），`HOMOLOG_LINKED` 读段按 OG 合并且不污染断点。
  2. `parse_il_pan_quant.py`：原生导出三视图 **Salmon estimated counts (`NumReads`, fractional)**（`il_unified_gene_counts*.tsv`）与 Algorithm-R 双端同步均匀抽稀。
  3. `run_il_pan_salmon.sh`：`bash -n` 退出码 0；支持 `--subsample-reads/--subsample-seed`、`--two-pass`、`--rebuild-index`。
- **明确已知限制（已记入 `scripts/sandbox/il_pan/README.md`，留待 `T25`）**：
  1. `0dc1d9d` 的 `select_transcripts_for_two_pass()` 对全部 LA0716 `is_pav` 无条件保留（含 `AA/AB` 区），且删除 `BB` 区无 LA 同源的有坐标 M82 `is_pav`（`D-P1-01` / `T22-03`）。
  2. Pass-2 逐样本裁剪参考导致 TPM 分母随样本漂移，跨样本比较必须使用 `NumReads` 统一归一化或共同特征集分母（`D-P1-02`）。
  3. 尚无公开真实渐渗系 Pass-2 回执，且 Pass-1→Pass-2 自举循环性需在 `M2` 评估（`D-P2-09`）。
