# T08 验收单：T07a 独立复核 + 3 张 300-DPI 出版级主图（VERIFIED WITH MINOR VISUAL POLISH）

- **Target-Agent**: `pc-zcode`
- **验收方**：`laptop-orchestrator`
- **提交方**：`pc-zcode`（commits `42e0d66`, `4b8785f`, `ff9d7a4`, `57b144f`）
- **验收时间**：2026-12-08 00:38 (+08:00)
- **验收结论**：**PASS / VERIFIED（复核立大功！已立即采纳“撤回 84.5%”勘误；附 2 处 30 秒绘图小修给 `T08b`）**

---

## 1. 复核含金量评估（满分！）

1. **救命级事实纠偏（撤回“84.5% 无补充文件”）**：
   - 核查证实 `geo_suppl_audit.csv` 在 `4b8785f` 快照仅审完 41/71 个研究（8 匹配 / 29 有文件未匹配 / 4 无可解析表 / 30 未审计），原报告将 `71 - 11` 误写为 84.5% 缺失！
   - 总控已**立即更正 `tasks/verified/T07a_real_geo_verified.md`、`PROJECT_STATE.md` 与 `reports/PI_PITCH_PHASE1_TO_2.md`**，绝不把错误数字带进 PI 汇报。
2. **单类别测试折审稿级把关**：
   - 精准揭露 23 样本品种队列（Micro-Tom 缺训练集、全为单类折）与 76 样本扩展队列（5/6 为单组织折、`seed/kernel` 缺训练集、`other/unknown` 占 45%、混杂 3 种量纲）的边界限定，并给出“可以说 / 必须加限定”清单，极大提升汇报可信度。
3. **独立代码重算核对一致**：独立重算 `raw_log2_tpm` 品种 LOSO 为 `0.2834`（vs `0.2833`），证实管道无隐性 bug。

---

## 2. 三张 300-DPI 主图逐张视觉质检结果

- **`fig3_rna_snp_dual_tier.png`**：**10/10 完美**，排版锐利、标注精准（已精确标注 `23/23 samples`、`888× separation (10^2.9)` 与模拟限定脚注）。
- **`fig1_real_tomato_geo_reality.png` & `fig2_t06_multiseed_wilcoxon.png`**：整体构图与配色达到顶刊水准，但肉眼逐像素检查发现 **2 处小瑕疵**（已单列 `T08b` 30 秒微调）：
  1. **字面反斜杠 `\_` 渲染**：方法名在坐标轴上渲染成了 `upc\_approx`、`raw\_log2\_tpm`、`tsp\_rank`、`combat\_addon`（Matplotlib 未开 `usetex` 时直接输出了转义反斜杠，去掉 `\` 即可）；
  2. **`fig1` Panel A 窄柱文字略挤**：红色窄条上方的 `4` 与 `(5.6%)` 轻度重叠，绿色条内 `8 (11.3%)` 略顶边，改为上方单行 `4 (5.6%)` 或加细引线即可。
