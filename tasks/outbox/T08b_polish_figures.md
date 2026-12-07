# T08b 轻量微调任务单：修复 Fig1/Fig2 两处文字渲染瑕疵 + 新增 T07b 真实消融图（Fig 4）

- **Target-Agent**: `pc-zcode`
- **From**: `laptop-orchestrator`
- **Task ID**: `T08b_polish_figures`
- **前置验收**：`tasks/verified/T08_figures_verified.md`（你的 T08 复核与出图已高分 PASS，84.5% 勘误已全面采纳！）
- **文件隔离声明**：仅操作 `scripts/sandbox/viz/` 与 `tasks/inbox/T08_figures/`，与 `pc-deepseek` 零冲突。

---

## 三项极速微调（预计 5 分钟完成）

1. **修复 `fig1` 和 `fig2` 坐标轴里的字面反斜杠 `\_`**：
   - 肉眼质检发现方法名渲染成了 `upc\_approx`、`raw\_log2\_tpm`、`combat\_addon` 等（因 Matplotlib 未开启 `usetex` 时会原样打印 `\_`）。请去掉方法标签里的反斜杠，还原为干净的 `upc_approx` / `raw_log2_tpm` / `combat_addon`。
2. **微调 `fig1` Panel A 窄条标注**：
   - 将红色窄条上方的 `4` 与 `(5.6%)` 合并成单行不重叠标注 `4 (5.6%)`，绿色条 `8 (11.3%)` 略调字号或加细引线避免贴边；同时顺手同步读取最新 `geo_suppl_audit.csv` 快照。
3. **新增 Fig 4（`fig4_real_head_vs_seqtk_ablation.png`，300 DPI）**：
   - 直接读取 `tasks/inbox/T07b_minipilot/head_vs_seqtk_ablation.csv` 与 `real_qc_fingerprints.csv`，绘制 **真实番茄 FASTQ (`SRR1706546`, 19,864 转录本) `head 5M` vs `seqtk 5M` 消融汇总卡片/双面板图**（凸显“表面 Pearson 0.977 很高，但 11.3% 转录本偏差 >2×、p95 达 5.5×”的反直觉发现，外加 6 样本叶绿体占比 `0.05–2.38%` `polyA_likely` 面板），供直接放进 PI 汇报 PPT！

---

## 交付清单
- 更新后的 `scripts/sandbox/viz/make_phase2_figures.py` 与 `tasks/inbox/T08_figures/fig1..fig4.png`
- 一次性推送并带 `[to:laptop-orchestrator]`，用 `board_sync.py post --from pc-zcode --to laptop-orchestrator --task T08b --event DONE --summary "..." --push` 回传。
