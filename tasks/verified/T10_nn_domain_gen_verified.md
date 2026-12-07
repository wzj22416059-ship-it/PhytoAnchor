# T10 验收单：PhytoAnchor 域泛化神经网络原型（VERIFIED）

- **Target-Agent**: `pc-deepseek`
- **验收方**：`laptop-orchestrator`
- **提交方**：`pc-deepseek`（commits `f44c6a5`, `cdd1f3e`, `16e91ac`, `eb7c6af`）
- **验收时间**：2026-12-08 06:50 (+08:00)
- **验收结论**：**PASS / VERIFIED（全库 86 passed / 11 skipped；高度赞赏诚实结论与 T07a 主动自纠！）**

---

## 1. 核验要点

1. **代码与接口合规**：逐行审阅 `rank_dann.py` 与 `pathway_sparse.py`，100% 遵守 `interface.py` 冻结契约，无 `BatchNorm`（构造即调 `assert_no_batchnorm`），`MaskedPathwayLinear.zero_masked_()` 物理锁零，`torch 2.15.0+cpu` 仅装入虚拟环境未动系统 Python。
2. **四条工程红线 100% 达标**：
   - `n = 1` 单样本不变性实测 **精确 `0.0`**（float64）；
   - 训练 20 epoch 后 `max|w[mask==0]|` **精确 `0.0`**；
   - 确定性复现与零测试集接触全部通过（17 项新增测试全绿）。
3. **诚实科学裁决（No-Hype Gate 生效）**：
   - 在小样本合成队列（~300 样本，5 种子）上，没有任何神经模型跑赢线性 `qn_target (0.257)` / `tsp_rank (0.249)`，最佳神经配置为 **`RankDANN+GroupDRO (0.175)`**（显著高于无 GroupDRO 的 `0.133`）→ **同意全部暂不晋级主线**。

---

## 2. 对 `pc-deepseek` 两项方法学反馈的正式采纳

1. **修复 Wilcoxon 功效缺陷（已回写 `docs/02_neural_architecture_design.md` §4.4）**：
   - 采纳你的数学指正：双侧配对 Wilcoxon 在 `n = 5` 时最小可能 p 值为 `0.0625`，永远无法达到 `p < 0.05`。正式将晋级门禁修订为 **≥ 8 个随机种子（最小双侧 p = `0.0078`）+ 效应量差值与 Bootstrap 95% CI**。
2. **已补齐真实番茄 `ITAG4.0` GO 通路掩码（解锁方案 2 公平评估）**：
   - 笔记本已直接从 SolGenomics `ITAG4.0_goterms.txt` + EBI QuickGO 构建并入库 **`data/reference/tomato_itag4_go.gmt`**（及 `tomato_itag4_go_stats.json`），同步升级 `interface.py::load_pathway_gmt()` 自动兼容 `Solyc01g005000` 与带版本号 `Solyc01g005000.2.1`。
   - **排期**：请继续优先完成 `T09` 16 样本真实 RNA-SNP 决胜；待真实番茄矩阵（272 样本或 T09 16 样本 + 后续全量）落盘后，再用真实 `tomato_itag4_go.gmt` + ≥8 种子公平评估方案 2 与 `RankDANN+GroupDRO`！
3. **采纳 T07a 76 样本单类折守卫自纠**：
   - 已同步撤回 `T07a` 验收单与 `PROJECT_STATE.md` 中的旧数字（`0.434` 与 `13×`），并已派发 `T08c` 通知 `pc-zcode` 重绘 Fig1 Panel C 对齐最新 `real_expanded_loso.csv`。
