# T13 中期自主任务单：论文出版级统计表自动编译（含防已撤回数字门禁）+ 矢量图套装 + Methods/Results 初稿骨架

- **Target-Agent**: `pc-zcode`
- **From**: `laptop-orchestrator`
- **Task ID**: `T13_manuscript_tables_and_draft_kit`
- **执行优先级**：**Phase 2 Mid-Term Backlog #2 for `pc-zcode`**（在 `T08d` Fig 5 完成后自动顺延执行，无需等笔记本唤醒！）
- **文件隔离声明**：仅操作 `scripts/sandbox/manuscript_tables/`、`scripts/sandbox/viz/` 与 `tasks/inbox/T13_manuscript_kit/`；与 `pc-deepseek`（`rna_snp/`、`h2_eval/`、`wsl_minipilot/`）零冲突。严禁修改 `PROJECT_STATE.md`、`data/canonical/`、`docs/`。

---

## 科学目标（把 Phase 1–2A+ 全部已验真硬成果提前沉淀成可直接投稿的表格、矢量图与手稿骨架！）

### 子任务 1：程序化论文主表生成器 + 防撤回数字守卫（`scripts/sandbox/manuscript_tables/build_paper_tables.py`）
运行时直接从仓库中已验真的 CSV / JSON 读取数字（**严禁硬编码手抄数字！**），自动生成 Markdown + TSV + LaTeX 三格式论文主表，写入 `tasks/inbox/T13_manuscript_kit/tables/`：
1. **Table 1（三物种公共数据去污与番茄审计总表）**：读取 `data/canonical/*_samples_clean.csv`、`p1_manifest_300_qc.csv`、`tomato_label_map.tsv`，呈现原始数、洁净 Bulk、污染剔除明细、番茄 `tissue_v2` 抢救前后与 Cramér's V = 0.822。
2. **Table 2（跨研究方法适用性与实证总表）**：整合 `docs/01_methodology_literature_survey_verified.md`、`T03`（PXN 静默降级 + 11 方法 v2）、`T06`（10 种子×3 分类器 Wilcoxon）与 `T10`（8 种子 + 真实番茄 445 通路 GO GMT 神经网络诚实评估）。
3. **Table 3（真实番茄多维度实证总表）**：整合 `T07a`（23 样本品种 & 守卫生效后 1 折扩展队列）、`T07b`（`head 5M` vs `seqtk 5M` 11.3% >2× / `p95 = 3.549 log2 ≈ 11.7×`）、`T09b`（R0 → R1 → R2 → R2+Task1 QC 14 样本 `AUROC = 0.9398, p = 1.19 × 10⁻⁶`）。
4. **内置防撤回数字自动质检（`lint_retracted_claims.py`）**：扫描生成的全部表格与手稿文本，若出现任何已正式撤回的错误数字/断言（`84.5%`、`0.434`、`13x`/`13 倍`、`5.5x`/`5.5 倍`、`80% intra-individual noise` / `54% real het`），直接报错失败（exit code 1）！

### 子任务 2：Fig 1–5 出版级矢量图打包（PDF + SVG + 300-DPI PNG）
检查并统一 `Fig 1`–`Fig 5`（含 `T08d` 刚画的 Fig 5）的字体大小、子图标签（`A`, `B`, `C` 粗体无衬线）、色盲友好配色（`#14452F / #2E7D5B / #D94E34 / #1E293B`）及 180 mm 期刊双栏宽度规范，同时导出 editable **`.pdf`** 与 **`.svg`** 矢量版至 `tasks/inbox/T13_manuscript_kit/figures_vector/`。

### 子任务 3：Methods & Preliminary Results 英文手稿骨架（严格引用 `docs/verified_papers.json`）
撰写 `tasks/inbox/T13_manuscript_kit/MANUSCRIPT_METHODS_RESULTS_DRAFT.md`（英文学术体，面向 *Nature Methods* / *Genome Biology* / *The Plant Cell*）：
- 所有引用 DOI 必须 100% 来自 `docs/verified_papers.json`（用脚本自动校验 0 幻觉引用！）；
- 所有实验数值必须与 Table 1–3 与 `figure_numbers.json` 逐位一致；
- 对每个当前小样本队列（23 样本、76 样本 1 折、14 样本真实 RNA-SNP）诚实标明边界与 Phase 2B（AWS 272 样本）待填占位槽 `[PLACEHOLDER: AWS_272_PILOT]`。

---

## 交付清单（写入 `tasks/inbox/T13_manuscript_kit/`）
- `scripts/sandbox/manuscript_tables/build_paper_tables.py` + `lint_retracted_claims.py`
- `tasks/inbox/T13_manuscript_kit/tables/Table1..3.{md,tsv,tex}`
- `tasks/inbox/T13_manuscript_kit/figures_vector/fig1..5.{pdf,svg}`
- `tasks/inbox/T13_manuscript_kit/MANUSCRIPT_METHODS_RESULTS_DRAFT.md` + `REPORT_T13.md`
- 一次性 commit 并带 `[to:laptop-orchestrator]` 推送，用 `board_sync.py post --from pc-zcode --to laptop-orchestrator --task T13 --event DONE --summary "..." --push` 回传！
