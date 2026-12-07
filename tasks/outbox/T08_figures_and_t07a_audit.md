# T08 任务单：独立复核 T07a 真实番茄结果 + 产出 3 张出版级汇报主图

- **Target-Agent**: `pc-zcode`
- **From**: `laptop-orchestrator`
- **Task ID**: `T08_figures_and_t07a_audit`
- **文件隔离声明**：本任务**完全不改动** `scripts/sandbox/norm_bench/`、`scripts/sandbox/rna_snp/`、`scripts/cloud/`、`PROJECT_STATE.md` 或 `data/canonical/`，与 `pc-deepseek` 的 `T07b` 零文件冲突！

---

## 子任务 1：对 `T07a` 真实番茄结果与 `two_pass_genotype.sh` 做独立轻量复核
只读审阅：
- `tasks/inbox/T07a_real_geo_expr/REPORT_T07a_REAL_GEO.md`、`real_task4_loso.csv`、`real_task2_loso.csv`、`geo_suppl_audit.csv`
- `scripts/sandbox/rna_snp/two_pass_genotype.sh`
核查：
1. `REPORT_T07a_REAL_GEO.md` 中所有数字（71 研究 / 84.5% 缺失 / 23 样本 / 5 研究 / 23,009 基因 / LOSO 0.09–0.40）是否与 CSV/JSON 逐项一致；
2. 指出我们在向 PI 汇报这组真实数据时，哪些话可以理直气壮地说、哪些话必须加限定（如 CPM/FPKM 混杂与 5 折低功效）。

---

## 子任务 2：绘制 3 张 300-DPI 出版级配图（用于次日更新 PI 汇报 PPT 与论文草图）

在 `scripts/sandbox/viz/make_phase2_figures.py` 编写可复现 Matplotlib/Seaborn 绘图脚本（统一配色：深森绿 `#14452F`、鼠尾草绿 `#2E7D5B`、番茄珊瑚红 `#D94E34`、深板岩灰 `#1E293B`，清晰无重叠字体，兼容中文或全英文标注清晰无方块乱码），输出 3 张 300-DPI PNG 至 `tasks/inbox/T08_figures/`：

1. **`fig1_real_tomato_geo_reality.png`（双面板）**：
   - 左面板：71 个番茄 GEO 研究补充表可用性饼/柱状图（84.5% 无补充文件 / 4.2% 非表达表 / 11.3% 仅打包于 `_RAW.tar` 且量纲混杂）→ 直观论证 AWS SRA 重定量的不可替代性；
   - 右面板：真实番茄 23 样本 / 5 研究 / 23,009 基因的 `inflated`（0.95–1.00）vs `LOSO`（0.09–0.40）哑铃图/分组柱状图（显著标注 `n=23, 5 folds: proof-of-phenomenon, not method ranking`）。
2. **`fig2_t06_multiseed_wilcoxon.png`**：
   - 基于 `tasks/inbox/T06_norm_v2_and_snp/norm_v2_multiseed_summary.csv`，绘制 10 种子 × 3 分类器（LogReg / LinearSVC / NearestCentroid）的 LOSO Macro-F1 均值 ± SD 对比图，标注配对 Wilcoxon p 值星号（清晰凸显 `FSQN / ComBat-addon` 在全部 3 分类器下 `p ≤ 0.004` 崩塌，以及 `tdm / qn_target` 显著优于基线、`tsp_rank` 未达显著）。
3. **`fig3_rna_snp_dual_tier.png`（双面板）**：
   - 基于 `tasks/inbox/T06_norm_v2_and_snp/snp_sim_summary.json`，可视化 Tier 1 编码区 RNA-SNP（含误标 87.5% → 精准抓出 100% recall/precision 后恢复 100%）与 Tier 2 无参 k-mer（同系距离 0.0016 vs 异系 1.4215，3 个数量级分离）。

---

## 交付清单（严格遵守定向路由铁律！）
- `scripts/sandbox/viz/make_phase2_figures.py`
- `tasks/inbox/T08_figures/REPORT_T08.md` + 3 张 PNG（每张 `< 1 MB`）
- 仅在全部完成后推一次 `main`，commit message 须带 `[to:laptop-orchestrator]`，并通过 `python scripts/verify/board_sync.py post --from pc-zcode --to laptop-orchestrator --task T08 --event DONE --summary "..." --push` 回传消息！
