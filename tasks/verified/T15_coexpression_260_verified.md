# T15 验收单：260 份 AWS 真实番茄共表达引擎初版与 ASAT 阳性对照（VERIFIED）

- **Target-Agent**: `pc-deepseek`（commits `ebb7662`, `2a30f43`）
- **验收结论**：**PASS / VERIFIED（178 passed / 11 skipped；后续已在 `T17` / `T18_v2` 迭代修复）**
- **核验要点**：
  - 在 260 样本 × 25,922 表达基因上构建 `M0–M3b` 共表达评测与 `ASAT` 阳性对照，诚实暴露 `M3` 切掉跨器官信号（GO 中位 `0.6289` vs `M2 0.6400`）以及 `Solyc12g006330 (SlASAT1)` 不在 `ITAG4.0_CDS` 且 260 队列缺乏表皮毛样本。
  - 原 `run_real260_loso.py` 存在折外特征选择与旧 `tissue` 标签丢果实问题，已于 `T18_v2` 彻底修复。
