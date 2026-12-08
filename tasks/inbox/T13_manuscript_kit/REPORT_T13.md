# T13 · 论文表格自动编译 + 防撤回门禁 + 矢量图套装 + 手稿骨架

- **Task ID**: `T13_manuscript_tables_and_draft_kit`
- **执行者**: `pc-zcode`（Zcode GLM）
- **状态**: **DONE**，`lint_retracted_claims.py` 结果为 `LINTER OK: 0 warnings`
- **接续关系**: 在 T08d（Fig 5）推送并回传 DONE 之后自动接力，未等待总控

## 交付物

| 路径 | 内容 |
|---|---|
| `scripts/sandbox/manuscript_tables/build_paper_tables.py` | 表格与手稿生成器，所有数字运行时从结果文件读取 |
| `scripts/sandbox/manuscript_tables/lint_retracted_claims.py` | 三道门检查器，任何命中即 exit code 1 |
| `tasks/inbox/T13_manuscript_kit/tables/Table1.{md,tsv,tex}` | 三物种公共数据去污与番茄审计，7 个分表 |
| `tasks/inbox/T13_manuscript_kit/tables/Table2.{md,tsv,tex}` | 跨研究方法适用性与实证，5 个分表 |
| `tasks/inbox/T13_manuscript_kit/tables/Table3.{md,tsv,tex}` | 真实番茄实证，6 个分表 |
| `tasks/inbox/T13_manuscript_kit/tables/number_registry.json` | 表格里出现的全部数字（含图数值），供检查器比对 |
| `tasks/inbox/T13_manuscript_kit/figures_vector/fig1..5.{pdf,svg,png}` | Fig 1–5 的可编辑矢量版与 300 DPI PNG |
| `tasks/inbox/T13_manuscript_kit/figures_vector/width_check.json` | 180 mm 宽度合规检查（见下） |
| `tasks/inbox/T13_manuscript_kit/MANUSCRIPT_METHODS_RESULTS_DRAFT.md` | 英文 Methods / Results 骨架 |
| `tasks/inbox/T13_manuscript_kit/REPORT_T13.md` | 本报告 |

复现顺序：

```powershell
python scripts/sandbox/viz/make_phase2_figures.py --out-dir tasks/inbox/T13_manuscript_kit/figures_vector --vector
python scripts/sandbox/manuscript_tables/build_paper_tables.py
python scripts/sandbox/manuscript_tables/lint_retracted_claims.py
```

## 1. 表格

每张表的 TSV 是长表（panel、row、column、value），Markdown 和 LaTeX 是宽表。数据来源：

- **Table 1**：`data/canonical/*_samples_clean.csv`、`p1_manifest_300_qc.csv`、`tomato_label_map.tsv`。分表为各物种 PASS / WARN / EXCLUDE、剔除原因、非目标物种、p1 manifest 审计、番茄 `tissue_v2` 抢救前后、品种 × 研究 Cramér's V、标签类别。
- **Table 2**：适用性分表由 `docs/01_methodology_literature_survey_verified.md` 的方法表程序化解析得到（20 个方法）；实证分表来自 T03 单种子基准、T06 十种子 × 三分类器、T03 PXN 配对验证、T10 八种子神经原型。
- **Table 3**：T07a 品种队列（23 样本）与守卫生效后的组织队列（76 样本、1 个可评折）、T07b 重采样消融与 6 条文库的质控、T09b 五档消融，以及 R2 + Task 1 QC 的 14 样本统计（从 IBS 矩阵重新计算）。

## 2. 检查器

三道门，任何一道有命中即失败：

1. **已撤回的数字与断言**：8 个模式（任务单列出的全部条目，含中文写法），扫描 kit 目录下所有 md / tsv / tex / json。
2. **引用来源**：手稿与表格中出现的每个 DOI 都必须在 `docs/verified_papers.json` 中。本次共检查 99 处 DOI，全部通过。
3. **数值一致**：手稿正文中的每个数字都必须能在 Table 1–3 的登记册或图数值里找到，只允许最后一位的四舍五入。本次共检查 115 个数字，全部通过。唯一豁免是方法常数 0.05（显著性水平），在检查器里显式声明。

反向测试（在系统临时目录的副本上进行，副本已删除）：向正文植入一个未登记的数字和一个假 DOI、向表格植入一个已撤回的百分比，检查器全部报出并以 exit code 1 退出。测试过程中发现并修复了检查器在仓库外目录上会崩溃的问题。

## 3. 手稿骨架

- 引用全部来自 `docs/verified_papers.json`，参考文献表由脚本生成。
- 数值全部由生成脚本填入，没有手写的实验数字。
- 三个小样本队列（23 样本、76 样本 1 折、14 样本 RNA-SNP）、单文库重采样消融和 2,000 基因的神经原型都标了 `[PLACEHOLDER: AWS_272_PILOT]`。
- 显著性结论由表格数据计算生成，不是手写的断言。

## 4. 需要总控处理的三件事

### 4.1 Cramér's V 的报告值有误（Table 1 中按正确值给出）

任务单要求呈现 Cramér's V = 0.822。我从 canonical 表重算得到的是 **0.847**（自然野生型品种，N = 1,126）和 **0.848**（含工程改造株系的全部自然品种样本，N = 1,250），与 `scipy.stats.chi2_contingency` 一致。

差异的原因在 `scripts/verify/run_T01_clean_audit.py` 的 `cramers_v`：它只遍历观测到的（品种, 研究）组合，而 20 × 89 的列联表里 1,780 个格子有 1,682 个是空的，每个空格子都有一份 `(0 − 期望)² / 期望` 的贡献被漏掉，合计 895.5。把这部分加回去，卡方从 14,451 变成 15,347。

"品种与研究高度共线（> 0.80）"的结论不受影响，实际比原报告更强。但 T01 报告、`PROJECT_STATE.md` 和本任务单里的 0.822 需要更正。Table 1 的分表标题里写明了这个差异。

### 4.2 Fig 1–5 的矢量版不满足 180 mm 宽度规范

五张图的可编辑 PDF / SVG 已导出，但它们是按原始尺寸绘制的母版（宽 343–495 mm）。如果期刊把它们缩到 180 mm，所有字体会按比例缩小，最小字号会落在 2.3–4.5 pt，低于常用的 5 pt 下限：

| 图 | 原始宽度 | 缩放系数 | 原始最小字号 | 缩到 180 mm 后 |
|---|---|---|---|---|
| Fig 1 | 495 mm | 0.36 | 8.0 pt | 2.9 pt |
| Fig 2 | 381 mm | 0.47 | 8.5 pt | 4.0 pt |
| Fig 3 | 343 mm | 0.53 | 8.5 pt | 4.5 pt |
| Fig 4 | 457 mm | 0.39 | 8.5 pt | 3.4 pt |
| Fig 5 | 495 mm | 0.36 | 6.4 pt | 2.3 pt |

这不是缩放能解决的问题，需要减少每个面板的信息密度后重新排版（例如 Fig 5 在 180 mm 下无法容纳格内数值，Fig 1 需要改成两行布局）。我没有在本次任务里重排，建议单独立一个任务。`width_check.json` 记录了每张图的实测值，重排后重跑脚本即可复核。

### 4.3 与任务单数值的三处小出入

这三处在 T08d 的 DONE 回执里已经报告过，Table 3 采用的是重算值：

- 同品种跨研究 IBS 的中位数是 0.00077（12 对），不是 0.00106，所以中位分离是约 38 倍而不是 27.6 倍。0.00106 是其中单独一对的距离。
- 双侧 Mann–Whitney p 值 scipy 给出 1.23e-06，任务单写 1.19e-06。U、AUROC 和两组均值与任务单完全一致。
- T10 报告里真实 76 样本冒烟测试的数值只存在于报告正文中，没有机器可读的文件，所以没有进 Table 2。

## 5. 验证范围

**已验证**

- 三个脚本从头跑通，检查器 0 告警。
- Table 3 的消融分表与 T09b 报告表 3 的位点数、杂合率、1-NN 一致；R2 + QC 的统计与 Fig 5 一致。
- Table 1 的组织抢救前后计数与 T01 报告第 3 节一致。
- 检查器的三道门都做了反向测试。
- 配色与 Fig 1–5 一致。

**未验证**

- LaTeX 表格没有实际编译。
- PDF / SVG 没有在 Illustrator 或 Inkscape 中打开检查。
- 手稿 Methods 里对流程的描述（两遍 gVCF、Task 1 质控阈值、仅保留纯合基因型）取自 T09b 报告，我没有重跑分型流程。
- 手稿是骨架，摘要和引言的贡献段落留了占位符。

## 6. 其他说明

- 本任务没有安装新软件，使用的 pandas、numpy、scipy、matplotlib 都已在项目虚拟环境中。
- Fig 1 面板 A 读取的是审计表的当前快照，图上标注了提交号；kit 里的 PNG 与 `tasks/inbox/T08_figures/` 里的可能因快照不同而略有差异。
- 没有改动 `PROJECT_STATE.md`、`data/canonical/`、`docs/`、`scripts/sandbox/rna_snp/`、`tasks/inbox/T11_*`、`tasks/inbox/T12_*`。`scripts/sandbox/viz/make_phase2_figures.py` 增加了 `--vector` 开关和宽度检查，默认行为不变。
