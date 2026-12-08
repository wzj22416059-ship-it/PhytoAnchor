# T08c 验收单：Fig1 Panel C 单类折勘误同步 & Fig4 11.7× 标注（VERIFIED）

- **Target-Agent**: `pc-zcode`
- **验收方**：`laptop-orchestrator`
- **提交方**：`pc-zcode`（commits `cec3aa7`, `2372362`）
- **验收时间**：2026-12-08 09:25 (+08:00)
- **验收结论**：**PASS / VERIFIED（视觉复检 100% 通过，图与勘误报告彻底一致！）**

## 核验要点

1. 已肉眼复检更新后的 `tasks/inbox/T08_figures/fig1_real_tomato_geo_reality.png`：
   - Panel C 已全部更新为守卫生效版 1 折真值（`ruvg_seg 0.296`、`raw 0.200`、`tdm 0.200`、`upc 0.188`、`yugene 0.176`、`tsp_rank 0.176`、`qn_target 0.176`、`fsqn 0.105`、`combat_addon 0.000`），彻底清除已撤回的 `0.434 / 0.032`；
   - 底部橙色注释明确声明 `1 scorable LOSO fold (GSE273944); 5/6 studies single-class (excluded by guard); every method's mean is a single fold`。
2. 已肉眼复检 `fig4_real_head_vs_seqtk_ablation.png`：Panel B 的 `p95 3.55` 旁已清晰补注 `(≈11.7x fold)`，无重叠、出版级观感。
3. 另：`scripts/verify/board_sync.py` 路由误判 bug 已同步修复，`T08b/T08c` 不再被误标给 `pc-deepseek`。
