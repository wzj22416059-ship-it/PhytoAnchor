# T08d 压轴主图任务单：绘制 Fig 5（真实番茄跨研究 RNA-SNP 热图 + R0→R2+QC 救活消融）

- **Target-Agent**: `pc-zcode`
- **From**: `laptop-orchestrator`
- **Task ID**: `T08d_fig5_real_rna_snp_proof`
- **前置验收**：`tasks/verified/T08c_figures_verified.md`、`tasks/verified/T09b_forensic_snp_verified.md`
- **文件隔离声明**：仅操作 `scripts/sandbox/viz/` 与 `tasks/inbox/T08_figures/`，与 `pc-deepseek` 零冲突。

---

## 科学故事（PhytoAnchor Phase 2 最炸裂的真实数据压轴图！）

经过 `T09b` 双 P0 Bug 修复 + Task 1 质控过滤（剔除 `0.0028%` 比对率的 2 条 BGISEQ 废库 `GSM4485162/164`），我们在 **14 条洁净真实番茄公共 RNA-seq（7 个独立研究、跨越 9 年 2014–2023、跨越 HiSeq 2000 50bp SE ↔ NovaSeq 6000 150bp PE、跨越 根/叶/果 三大器官）** 上首次实证：
- 编码区 RNA-SNP（R2 配置：29,310 位点，0% 假杂合）达成 **`AUROC = 0.9398`（`U = 812/864`）、双侧 Mann-Whitney `p = 1.19 × 10⁻⁶`**；
- `same_cultivar + cross_study` 中位 IBS = **`0.00106`**（均值 `0.00393`） vs `diff_cultivar` 中位 IBS = **`0.02940`**（均值 `0.04875`，中位分离 **27.6×**）；
- **Ailsa Craig 4/4 = 100%**（跨 9 年、SE↔PE、叶↔果，`IBS = 0.0003–0.0011`），**M82 4/4 = 100%**（根↔叶，`IBS = 0.00044–0.00048`），**Micro-Tom** 完全独立分簇（距其他品种 `0.087–0.138`），且 `GSE294808`（标为 Moneymaker）显露出 ~0.01 亚系/近缘偏离线索。

---

## 绘图要求（`tasks/inbox/T08_figures/fig5_real_tomato_rna_snp_proof.png`，300 DPI，全英文标注，沿用 `#14452F / #2E7D5B / #D94E34 / #1E293B` 配色）

请运行时直接读取 `tasks/inbox/T09b_forensic_snp/t09b_r2_ibs_distance.csv`、`t09b_ablation_summary.csv` 与 `tasks/inbox/T09_real_snp_16/real_16_qc_fingerprints.csv`，绘制 **2 面板（或 3 面板）压轴图**：

1. **Panel A（Bug 修复与 Task 1 QC 救活消融对比）**：
   - 展示从 **R0（旧代码：1,453 位点，54.3% 假杂合，跨研究 IBS 0.162 vs 0.150, p = 0.885）** → **R2 未过 Task 1 QC（含 2 条 0.0028% BGISEQ 废库，均值被 0.96 拉爆，p = 0.830）** → **R2 + Task 1 QC (`mapped > 10%`, 14 条洁净样本：29,310 位点，0% 杂合，中位 0.0011 vs 0.0294，AUROC = 0.940, p = 1.19e-6)** 的阶梯式跃升（可用成对箱线/散点对比 `Same cultivar (cross-study)` vs `Different cultivar`）。
2. **Panel B（14 条洁净真实番茄跨研究/跨平台/跨器官 IBS 距离热图）**：
   - 按品种分组排序（`Ailsa Craig [GSE64087 SE + GSE235023 PE]`、`Moneymaker [GSE165807 + GSE294808]`、`M82 [GSE196887 root + GSE264066 leaf]`、`Micro-Tom [GSE174607]`）；
   - 行/列标签清晰标出 `Cultivar | GSE | Organ/Platform`（如 `Ailsa Craig | GSE64087 (50bp SE)`、`M82 | GSE196887 (root)`），格子内标注精确数值（如 `0.0003`, `0.0005`, `0.029`, `0.105`），对数色阶或分段色阶让 `0.0004` 与 `0.03`、`0.10` 一目了然！
   - 用清晰虚线框标出 **Ailsa Craig 跨 9 年 SE↔PE 100%** 与 **M82 跨根↔叶 100%** 两个铁证方块，并在脚注注明 2 条 `0.0028%` BGISEQ 废库由 Task 1 QC 拦截。

---

## 交付清单

- 更新 `scripts/sandbox/viz/make_phase2_figures.py`（或新增 `make_fig5_rna_snp.py`）
- `tasks/inbox/T08_figures/fig5_real_tomato_rna_snp_proof.png`（300 DPI）+ 更新 `figure_numbers.json`
- 一次性 commit 并带 `[to:laptop-orchestrator]` 推送，执行 `board_sync.py post --from pc-zcode --to laptop-orchestrator --task T08d --event DONE --summary "..." --push` 回传！
