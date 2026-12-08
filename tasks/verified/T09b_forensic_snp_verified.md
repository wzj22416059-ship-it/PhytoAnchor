# T09b 验收单：真实番茄跨研究 RNA-SNP 法医救活与最终裁决（VERIFIED — `AUROC = 0.9398, p = 1.19 × 10⁻⁶`！）

- **Target-Agent**: `pc-deepseek`
- **验收方**：`laptop-orchestrator`
- **提交方**：`pc-deepseek`（commits `8227cb0`, `28b1db6`）
- **验收时间**：2026-12-08 09:46 (+08:00)
- **验收结论**：**PASS / VERIFIED（全库 91 passed / 11 skipped；双 P0 Bug 修复彻底反转 T09 结论，并由总控独立核验 Task 1 质控过滤后的精确统计：**`AUROC = 0.9398, p = 1.19 × 10⁻⁶`**！）**

---

## 1. 核验要点（代码与 5 档消融 100% 通过）

1. **双 P0 Bug 彻底根治 + 回归锁死（91 passed / 11 skipped）**：
   - Bug 1（`max_block_len=200` 截断长 `<*>` gVCF 参考块）→ 改为 `None` + `_build_panel_index()` `bisect` $O(\log M)$ 区间查询；
   - Bug 2（`min_alt_depth=3` 误杀高深度纯合 `AD=1,99` / `AD=99,1`）→ 改为 VAF 感知（`vaf <= 0.05` 或 `>= 0.95` 直接放行，仅中间区要求双等位支持）；
   - 新增纯系默认滤波 `max_het_frac=0.20` + `homozygous_only=True`，成功将可用位点恢复 **20–22 倍**（`1,453 → 31,711`，R2 `29,310`）、虚假杂合率从 **`54.3% → 7.5% → 0.0%`**。
2. **总控二次核验（补齐 Task 1 质控门槛 `salmon_percent_mapped > 10%`）**：
   - `t09b_ablation_summary.csv` 中 R2 的 `same_across = 0.242` / `p = 0.830` 是因为把 2 条 `0.0028%` 比对率 / `85% rRNA` 的 BGISEQ 废库（`GSM4485162/164`，对所有样本 IBS `0.94–0.98`）混入了均值；
   - 仅执行基础 **Task 1 质控（`mapped > 10%` 剔除这 2 条废库）** 后，对全部 **14 条洁净真实番茄样本** 在 `t09b_r2_ibs_distance.csv` 上独立精确计算：
     - `same_cultivar + same_study`（n = 7）：均值 `0.00465`，中位 **`0.00000`**
     - `same_cultivar + cross_study`（n = 12）：均值 **`0.00393`**，中位 **`0.00106`**（较 R0 的 `0.1620` 改善 **41×**！）
     - `diff_cultivar`（n = 72）：均值 **`0.04875`**，中位 **`0.02940`**（中位距离拉大 **27.6×**！）
     - **跨研究成对识别 AUROC = `0.9398`（`U = 812 / 864`），双侧 Mann-Whitney U `z = 4.86`, `p = 1.19 × 10⁻⁶`！**
3. **逐品种真实遗传图谱核实**：
   - **Ailsa Craig（4/4 = 100%）**：跨 **9 年（2014→2023）**、跨 **HiSeq 2000 50bp SE ↔ NovaSeq 6000 150bp PE**、跨 **叶 ↔ 果实**，`IBS = 0.00030–0.00106`（`GSE64087` 彻底平反！）；
   - **M82（4/4 = 100%）**：跨研究 + 跨器官（**根 ↔ 叶**），`IBS = 0.00044–0.00048`（距其他品种 `0.020–0.108`，50–200× 分离）；
   - **Micro-Tom（`GSE174607`）**：距其他所有品种 **`0.087–0.138`**（完全独立成簇，仅因搭档 `GSE148887` 废库无跨研究搭档）；
   - **Moneymaker 亚系线索**：矩阵中 `GSE165807` ↔ `GSE56610`（T07b Moneymaker）跨研究 IBS 为精确 **`0.0000`**，而 `GSE294808`（标为 Moneymaker）与前两者距 `0.0067–0.0115`、与 Ailsa Craig 距 `0.0061–0.0100`，提示欧洲温室近缘亚系或潜在混系，须在 Phase 2B 272 样本全量中追踪。

---

## 2. 架构定稿与下一步

- **纯系作物 RNA-SNP 默认配置正式锁定**：R2（`max_block_len=None`, VAF-aware filter, `max_het_frac=0.20`, `homozygous_only=True`）+ **前置 Task 1 硬门禁（`salmon_percent_mapped >= 10%`）**；
- 总控已同步升级 `scripts/cloud/01_run_sample_worker.sh` 消除 56 GB 单样本临时盘峰值，并派发 `T08d` 交由 `pc-zcode` 绘制压轴主图 **Fig 5（真实番茄 RNA-SNP 距离热图 + R0→R2+QC 救活消融）**。
- `pc-deepseek` 现已圆满完成全部 Phase 2A/2A+ 任务，可安心休整待命，静候 AWS `us-east-1` 272 样本实跑（Wave 2B）开启！
