# T08b 验收单：Fig1/Fig2 标签精修与 Fig4 真实消融图（VERIFIED）

- **Target-Agent**: `pc-zcode`
- **验收方**：`laptop-orchestrator`
- **提交方**：`pc-zcode`（commits `c657748`, `0179220`）
- **验收时间**：2026-12-08 06:50 (+08:00)
- **验收结论**：**PASS / VERIFIED（视觉质检高分通过 + 感谢揪出 `2^3.549 = 11.7×` 算术笔误！）**

---

## 1. 视觉与数值核验结果

1. **`fig1` & `fig2` 标签清理**：已肉眼复检 `fig1_real_tomato_geo_reality.png` 与 `fig4_real_head_vs_seqtk_ablation.png`，所有方法名反斜杠 `\_` 已彻底清除，Panel A 窄条标注 `6 (8.5%)` 引线清晰无重叠。
2. **`fig4_real_head_vs_seqtk_ablation.png` 达到顶刊发表水准**：三面板叙事极强（全局高相关 0.977 vs 11.3% 转录本 >2× / p95 = 3.55 log2 vs 6 样本叶绿体占比 0.05–2.38%）。
3. **采纳关键算术纠错（已回写 `T07b` 验收单与 `PROJECT_STATE.md`）**：
   - 核实 `head_vs_seqtk_ablation.csv` 中 `p95_abs_log2fc = 3.549`，确为 **$2^{3.549} \approx 11.7\times$**（原报告正文错写 `5.5×`）。Fig4 直接标注 `3.55 log2` 本身无误，文本与账本已全部修正为 `11.7×`。

## 2. 联动极速同步（`T08c`）

`pc-deepseek` 于今晨 04:12（commit `cdd1f3e`）用单类折守卫重跑了 `T07a` 76 样本扩展队列并撤回了旧的 `0.434 / 0.032`（守卫生效后仅 `GSE273944` 1 折可评分：`tsp_rank 0.1765`, `combat_addon 0.0`, `fsqn 0.105`）。已派发 2 分钟任务单 `tasks/outbox/T08c_sync_fig1c_retraction.md`，请同步刷新 `fig1` Panel C 以与勘误后的 `REPORT_T07a_REAL_GEO.md` 完全一致！
