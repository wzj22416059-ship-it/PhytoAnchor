# T23 验收单：竞争方法核验矩阵与公开 `ZERO-LOOK` 留出队列筛选（VERIFIED）

- **Target-Agent**: `pc-zcode`（commit `d3abfb9`）
- **验收结论**：**PASS / VERIFIED（严格元数据与文献核验，零 FASTQ 下载、零表达矩阵查看、零越界修改；`preflight_selfaudit.py --report` 0 problems）**
- **核验要点**：
  1. **25 篇 DOI 实时核验**：17 篇方法学/选择性预测 + 8 篇 2024–2026 植物泛转录组论文全部经 Crossref/DataCite 当天解析通过（标题相似度 `1.0`），纠正 `E-AURC` 原始出处为 Geifman, Uziel & El-Yaniv (`arXiv:1805.08206`, p. 4)。待 PI 确认后将去重后的 24 篇净增引文并入 `docs/verified_papers.json`。
  2. **12 工具竞争矩阵与 `M2` 外部基线**：确认无现有工具同时做「双亲泛转录组 + 注释不对称可比性打分 + Risk–Coverage 拒答」；锁定 `M2` 外部基线为 **`Salmon --numBootstraps → InfRV`（零安装必做）+ `Terminus`（推荐做）**。
  3. **两个 `ZERO-LOOK` 公开留出集**：
     - `HELDOUT-PUB-TOM-01`：`PRJNA1348326`（Zhao 2026，`M82 × LA0716` F1 + 双亲，PE NovaSeq，推荐 12 BioSample 面板最大单 run 共 `91.05 GB`，双亲 FASTA/CDS/GFF3 HTTP 206 探活）；
     - `HELDOUT-PUB-CROSS-01`：`PRJDB14723`（水稻 `Nipponbare × 93-11` 正反交 F1，PE HiSeq 4000，推荐 6 库 `37.01 GB` = 二倍体胚 4 库 `23.75 GB` + 三倍体胚乳 2 库 `13.26 GB` 分层评测；双亲 NCBI 注释齐全）。
  4. **Wave-2 `il_bil` 去重**：独立证实 Wave-2 `il_bil` 含 40 个 `GSE151451` GSM，并排除已落入 Wave-2 的 `PRJNA131793` / `PRJNA381072`。
