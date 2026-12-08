# PhytoAnchor 全局状态账本（PROJECT_STATE）

> **最后更新**：2026-12-08 12:05（`T09b` 全票验收 PASS：Task 1 质控后 14 洁净番茄样本真实跨研究/跨平台/跨器官 RNA-SNP 达成 **`AUROC = 0.9398, p = 1.19e-6`**, 27.6× 分离！加固云端 worker 解决 56 GB 磁盘峰值；生成 PI 汇报 PPT v2；提前派发双机中期自治队列 `T11 -> T12` 与 `T08d -> T13`！）
> **GitHub 仓库**：`https://github.com/wzj22416059-ship-it/PhytoAnchor`
> **双机 Tailscale 拓扑**：笔记本总控 `laptop-4g54j6lm` (`100.75.39.126`) ↔ 主力执行机 `pc-20240723nbsk` (`100.123.68.103`)（形态 2 桌面端 Harness，主通道走 GitHub 黑板，SSH 修复中）
> **维护原则**：本项目唯一真相源。任何路线变更、新确立数字、已闭环风险、派发任务均在此登记。

---

## 1. 已拍板的战略路线（经 71 篇核验文献二次校准）

| 决策项 | 决议 | 核心依据与备注 |
|---|---|---|
| **主战物种** | **番茄（Solanum lycopersicum）**为主；玉米作为方法学对照/压力测试床 | 实验室主攻番茄；无参考基因型陷阱（Heinz 1706 仅 22 样本）；`tissue_v2` 修复后拯救 549 份 `fruit` 样本、多组织桥接研究增至 20 个 |
| **Task 1 协议推断** | **叶绿体读取占比 + rRNA + 非 poly(A) 组蛋白/snoRNA 自动反推建库方式** | 76% 研究缺失 `libprep`；`Choi et al. (2026)` 在同属茄科的辣椒中实测去 rRNA 叶绿体占比 **50.9%–51.6%** vs poly(A)+ **0%**，`Salmon` 索引必须纳入番茄叶绿体与 rRNA decoy |
| **Task 4 架构** | **「RNA-SNP + 单样本表达谱」双通道解耦** | `NGSCheckMate (2017)` / `Muller (2025)` 证明 RNA-SNP 在 **0.5× / 500k reads** 即达 100% 跨研究认证，而纯表达谱按批次聚类失败；小众/无参物种采用三级降级（单参编码区 SNP → 无参 k-mer SNP pair → 无 FASTQ 纯表达降级） |
| **跨研究归一化** | **主线仅采用严格零泄露单样本 (`n = 1`) 方法：`Raw log2(TPM+1)`、`YuGene`、`UPC`、`TSP`**；将 `QN-Target / FSQN / TDM / ComBat-addon / RUVg / PXN` 定位为**退化压力测试对照** | **关键修正**（来自 `docs/01_methodology_literature_survey_verified.md`）：`Rank-In (2021)` Step 3 含类均值减法与联合 SVD，**不是**严格零泄露 `n = 1` 方法；`Van (2024)` 实证异质多库下 `FSQN/QN/limma` 均跑输裸数据；`PXN` 需配对桥接链，已由执行机跑完验证待入库审核 |
| **测序深度与抽样** | **AWS `us-east-1` 直连 S3 + `seqtk sample` 均匀随机抽稀至 5M reads**（禁 `head` 截断） | `Alpern (2019)` / `SEQC (2014)` 证明 1M reads 捕获 >97% 蛋白编码基因（r=0.89–0.92），5M–10M 覆盖定量与分类饱和点；`TileQC (2008)` + `Meacham (2011)` 警示 `head` 截断耦合边缘 tile 误差（可顺带做 `head vs seqtk` 消融补齐文献证据缺口 #3） |
| **H2 定位与湿实验** | **暂缓湿实验**；先用公共近等基因代理集（15 个同研究 WT vs 突变/转基因研究，86 样本）+ 跨研究 LOSO 定边界，并**将 H2 聚焦于“固定基因型后的组织/发育/胁迫/协议上下文增量”** | `Melé (2015)` 证明组织占方差 47% vs 个体 4%；`Lindenbergh (2012)`、`Azodi (2020)`、`Schmid (2025)` 一致指向 RNA 相对 DNA 的正交增量在于**动态上下文与功能状态**而非静态遗传身份 |
| **多模型协同** | **GitHub `PhytoAnchor` 文件黑板（形态 2）+ 云端 API 批处理（T02）** | `tasks/outbox/` 派发 → 执行机 `tasks/inbox/` 回收 → 本机 `scripts/verify/` 自动验真后合入 `data/canonical/` |

---

## 2. 当前已核实的关键基准数字与新发现（2026-12-07 审计闭环）

### 已确立资产
- **71 篇核验文献库**（42 篇全文精读 + 29 篇摘要核验，全部 DOI 校验）：
  - `docs/01_methodology_literature_survey_verified.md`
  - `docs/verified_papers.json`
  - 锁定 5 大可发表的文献证据缺口（零重叠高 Cramér's V 跨研究品种分类基准、番茄跨研究批量品种基准、`head vs seqtk` 定量偏差基准、植物公共 bulk H2 边界、无物理掺入跨协议标尺）。
- **T01 确定性清洗结果**（`scripts/verify/run_T01_clean_audit.py`，详报 `reports/T01_cleaning_and_tomato_audit_report.md`）：
  - **番茄**：原始 3,261 → 洁净 Bulk **3,206**（硬剔除 **55** = 1.69%，含 **34 条线虫 `Meloidogyne incognita`** + 21 条 scRNA/单分生组织）。
  - **玉米**：原始 7,589 → 洁净 Bulk **6,789**（硬剔除 **800** = 10.54%，含 ChIP/ATAC/Bisulfite/ncRNA/OTHER 及真菌病原体）。
  - **水稻**：原始 11,730 → 洁净 Bulk **9,803**（硬剔除 **1,927** = 16.43%，含 775 条 ChIP-Seq、237 条 Bisulfite 等）。
  - **`p1_manifest_300.csv`（291 样本）**：检出 **8 条污染**（2 条 scRNA `GSE157759`、2 条 `smRNASeq` `GSE15286`、4 条标为 `Phyllachora maydis` 的 `GSE296174`），详见 `data/canonical/p1_manifest_300_qc.csv`。
  - **番茄 `tissue_v2` 抢救**：原始正则漏掉 `fruit` 并将 179 条 `Fruit pericarp` 错判为 `seed/kernel`！修复后 **`fruit` 0 → 549 条**，`other/unknown` **677 → 47 条**，多组织桥接研究 **16 → 20 个**。
  - **番茄 53 个原始强标签规范化**（`data/canonical/tomato_label_map.tsv`，0 未映射）：新增 `is_engineered_or_mutant` 标记，揪出 145+ 条挂自然品种名但实为单基因突变体/RNAi/过表达的样本；纯自然野生型品种 × 研究 **Cramér's V = 0.822**（N = 1,126），含 ≥2 自然野生型品种的桥接研究共 **7 个**（四大主力品种同框：`GSE206365` leaf 与 `GSE255611` stem）。
- **T04 番茄三套 Pilot 均衡抽样清单（v1）**（`scripts/verify/run_T04_tomato_manifests.py`，详报 `reports/T04_tomato_manifest_design_report.md`）：
  - `data/manifests/tomato_task2_tissue_v1.csv`：**107 样本 / 37 研究**（5 大器官，含 18 个多组织桥接研究）
  - `data/manifests/tomato_task4_cultivar_leaf_v1.csv`：**111 样本 / 25 研究**（Moneymaker 36 / M82 36 / Micro-Tom 28 / Ailsa Craig 7 / Heinz 1706 4，含叶桥接与茎跨器官桥接）
  - `data/manifests/tomato_h2_isogenic_proxy_v1.csv`：**86 样本 / 15 配对研究**（同研究同品种同组织 WT vs 单基因突变/过表达）
  - **三表去重并集**：**284 个唯一 GSM / 71 个独立研究** → 实测映射至 **272/284 (95.8%)** 公开 SRA/ENA，共 **348 条 Run（100% 为 `SRR`，直连 AWS `us-east-1` ODP 免费桶）**，原始压缩 SRA **538.1 GB** / FASTQ **826.6 GB**（中位深度 22.5M reads）。
  - **AWS `us-east-1` 精确报价单**（`reports/T04_aws_us_east_1_budget_quote.md`）：本地 0.3 MB/s 需连下 **21.3 天**；云端 `c6i.8xlarge` Spot 仅需 **3.2–7.0 小时、\$2.51–\$5.85**（On-Demand 封顶 \$11.52，建议向 PI 申请 **\$25 ≈ ¥180 RMB** 含 2× 复算/玉米对照缓冲）。

---

## 3. 本周冲刺目标（用于向老板汇报 & 申请 AWS 云预算）

- [x] **M1. 数据去污与番茄标签规范化**：完成三物种非 bulk 清洗、`tissue_v2` 抢救、`p1_manifest_300` 质控与番茄 53 标签规范化字典（`T01 DONE`）。
- [x] **M1.5. 核验文献底座入库**：71 篇核验文献与方法矩阵入库 `docs/`，完成路线二次校准。
- [ ] **M2. 元数据 LLM 重挖**：调度器与原文逐字引证验真器已就绪（`scripts/dispatch/run_T02_extract_tomato_meta.py` + `scripts/verify/verify_T02_meta.py`），待填入 API Key（或 `--export-packets` 交执行机）执行。
- [x] **M3. SRA 体积反查与 AWS 报价单**：272/284 GSM 精确映射至 348 条 `SRR`（538.1 GB SRA），PI 审批报价单已生成（`reports/T04_aws_us_east_1_budget_quote.md`，Spot \$2.51–\$5.85，建议预算 \$25）。
- [x] **M4. 外部算法探路回收（PXN + 标准化沙箱 v2）**：**Part A（PXN）与 Part B v2（11 方法标准化沙箱 + 44 项 `pytest`，commit `08b01f9`）已全部验收闭环**。在公平 `log2(TPM+1)` 尺度下复测模拟番茄高共线（`V = 0.8174` + 零重叠 + 10% 协议偏移）：`inflated` 全员 `0.98–0.99` 无区分度；LOSO 下 **A 组单样本（0.72–0.79）及 `qn_target (0.781)`** 稳健，而逐基因强制对齐的 **`fsqn (0.248)` / `combat_addon (0.254)` 依然暴跌 0.74 崩塌**，永久列为负对照。
- [x] **M5. 云端流水线就绪**：AWS `us-east-1` 全套脚本（`scripts/cloud/00_setup_aws_tomato_env.sh`、`01_run_sample_worker.sh`、`02_run_pilot_batch.sh`、`README_AWS_RUNBOOK.md`）已完工，含叶绿体协议检测 + `seqtk 5M` + `head` 消融开关 + 轻量编码区 RNA-SNP + Spot 断点续跑。

---

## 4. 任务队列看板

| Task ID | 目标 | 负责方 | 状态 | 输入/输出路径 |
|---|---|---|---|---|
| `T00_workspace_init` | 建立规范化工作区与拉通协议 | 总控 | **DONE** | `phytoanchor/` |
| `T01_clean_audit_and_tomato_labels` | 三物种去污 + 番茄 `tissue_v2` 抢救 + 53 标签规范化 | 总控 | **DONE** | `data/canonical/*`, `reports/T01_*` |
| `T02_tomato_meta_llm_extract` | 批量抽取番茄缺失的扰动/发育期/建库元数据 | DeepSeek / GLM API | **CODE_READY** | `scripts/dispatch/run_T02_*`, `scripts/verify/verify_T02_*` |
| `T03_pxn_and_norm_sandbox` | **Part A (PXN) & Part B (标准化沙箱) 全部 VERIFIED** | 主力执行机 (`pc-20240723nbsk`) | **DONE** | `tasks/verified/T03_partA_*`, `T03_partB_*` |
| `T04_tomato_sra_manifest_and_budget` | 番茄均衡抽样清单 + 348 SRR 体积反查 + AWS PI 报价单 | 总控 | **DONE** | `data/manifests/*`, `reports/T04_*` |
| `T05_aws_pipeline_v1` | AWS `us-east-1` 流水线（已合入 Zcode 4 补丁 + T07b 3 处实测修复 + **T09 56 GB 磁盘峰值修复：`01_run_sample_worker.sh` 改为逐 SRR `seqtk` 抽稀再拼接，峰值压至 `< 6 GB`**） | 总控 + Zcode + DeepSeek | **BATTLE_TESTED** | `scripts/cloud/*`, `tasks/verified/T05_redteam_verified.md` |
| `T06_norm_v2_and_snp_engine` | **Phase 2A**：10 种子×3 分类器 + RUVSeq 核对 + RNA-SNP/k-mer 引擎（69 pytest） | `pc-deepseek` | **DONE (VERIFIED)** | `tasks/verified/T06_norm_v2_and_snp_verified.md` |
| `T07a_real_geo_expr` | **Phase 2A+**：真实番茄 GEO 补充矩阵审计（57/71 快照仅 8 匹配且混杂 CPM/FPKM；**已撤回 84.5% 误算**）+ 23 样本品种 LOSO（0.95→0.09–0.40）+ **76 样本组织 LOSO 勘误（守卫生效后仅 1 折可评：`combat_addon 0.0` / `fsqn 0.105` vs 单样本 `0.1765–0.200`，正式撤回 `0.434` 与 `13×`）** | `pc-deepseek` + `pc-zcode` 复核 | **DONE (VERIFIED + RETRACTED)** | `tasks/verified/T07a_real_geo_verified.md` |
| `T07b_unblock_gvcf_and_minipilot` | **Phase 2A+**：单类折守卫 + gVCF 解析 + **6 样本 WSL2 真实 FASTQ（`head 5M` vs `seqtk 5M` 11.3% 转录本 >2× / `p95 = 3.549 log2 ≈ 11.7×` 填补缺口 #3！叶绿体 0.05–2.38%；揪出 `GSE206365` 无原始读段）** | `pc-deepseek` | **DONE (VERIFIED)** | `tasks/verified/T07b_minipilot_verified.md` |
| `T08_figures_and_t07a_audit` | **Phase 2A+**：独立复核 T07a + 3 张 300-DPI 主图；`T08b` 精修标签 + 新增 Fig4 消融图（**并揪出 `11.7×` 笔误**） | `pc-zcode` | **DONE (VERIFIED)** | `tasks/verified/T08_figures_verified.md`, `T08b_figures_verified.md` |
| `T08c_sync_fig1c_retraction` | **Phase 2A+**：同步刷新 Fig1 Panel C 对齐 `T07a` 1 折真值 + Fig4 补注 `(≈11.7x fold)` | `pc-zcode` | **DONE (VERIFIED)** | `tasks/verified/T08c_figures_verified.md` |
| `T09_real_snp_cross_study_16` | **Phase 2A+**：16/16 真实番茄全跑通（M82 跨研究+跨器官 4/4=100%；初版跨研究 4/14=28.6%，但总控法医审计揪出 `vcf_fingerprint.py` L172 `max_block_len=200` 与 L244 `min_alt_depth` 误杀 `AD=1,99` 纯合 SNP 两处 P0 Bug） | `pc-deepseek` | **DONE (VERIFIED → T09b)** | `tasks/verified/T09_real_snp_16_verified.md` |
| `T09b_forensic_snp_rescue` | **Phase 2A+ 里程碑**：修复 `vcf_fingerprint.py` 双 P0 Bug（位点数 22× 暴涨至 29,310 纯合位点，91 pytest 全过）+ Task 1 质控（`mapped > 10%` 拦截 2 例 0.0028%/85% rRNA 废库）后，**14 洁净番茄样本真实跨研究/跨平台/跨器官 RNA-SNP 达成 `AUROC = 0.9398 (p = 1.19e-6)`、27.6× 中位 IBS 分离、Ailsa Craig 4/4 & M82 4/4 = 100%**！锁定 R2 + `mapped >= 10%` 为默认纯系协议 | `pc-deepseek` | **DONE (VERIFIED)** | `tasks/verified/T09b_forensic_snp_verified.md` |
| `T08d_fig5_real_rna_snp_proof` | **自治中期队列 #1 (`pc-zcode`)**：绘制 Fig 5（14 样本真实跨研究/跨平台/跨器官 RNA-SNP IBS 热图 + R0→R2+QC 救援消融图） | `pc-zcode` | **DISPATCHED** | `tasks/outbox/T08d_fig5_real_rna_snp_proof.md` |
| `T11_moneymaker_introgression_and_bridge` | **自治中期队列 #1 (`pc-deepseek`)**：零下载定位 Moneymaker `GSE294808` 染色体渗入/亚系区间 + 250k–5M 真实深度饱和曲线 + 1 个小体积同研究多品种桥接研究 | `pc-deepseek` | **DISPATCHED** | `tasks/outbox/T11_moneymaker_introgression_and_bridge.md` |
| `T12_real_h2_isogenic_and_kmer_tier2` | **自治中期队列 #2 (`pc-deepseek`, T11 后自动接力)**：真实番茄 H2 公共近等基因代理实证（2 个小体积 WT vs 突变体研究）+ 真实 FASTQ 无参 Tier-2 k-mer 基准 | `pc-deepseek` | **QUEUED_AUTO** | `tasks/outbox/T12_real_h2_isogenic_and_kmer_tier2.md` |
| `T13_manuscript_tables_and_draft_kit` | **自治中期队列 #2 (`pc-zcode`, T08d 后自动接力)**：自动化论文表 Tables 1–3（含撤回数字 Linter）+ Fig 1–5 矢量 PDF/SVG 套装 + 英文 Methods/Results 骨架 | `pc-zcode` | **QUEUED_AUTO** | `tasks/outbox/T13_manuscript_tables_and_draft_kit.md` |
| `T10_nn_domain_gen_prototype` | **Phase 2C 预备**：8 种子 + 真实番茄 445 通路 GO GMT 复测完毕（`PathwaySparseDANN` 从 `0.140 → 0.237` 大幅回血，但 `N≈300` 仍显著输于线性 `0.419–0.472`, `p=0.0078` → 小样本不晋级，封存待 3,206 全量启） | `pc-deepseek` | **DONE (VERIFIED)** | `tasks/verified/T10_nn_domain_gen_verified.md`, `data/reference/tomato_itag4_go.gmt` |
| `T07_aws_smoke_and_ablation` | **Phase 2B**：12 样本云端冒烟（`< $1`）+ `head vs seqtk` 消融（Gate 1） | AWS `us-east-1` + 总控 | AWAITING_BUDGET | `reports/PhytoAnchor_PI_Pitch_2026-12-08_v2.pptx`, `reports/PI_PITCH_PHASE1_TO_2.md` |
| `T08_aws_stage1_tomato_272` | **Phase 2B**：272 样本全量（3.2–7.0h，`$2.5–5.85` Spot） | AWS `us-east-1` | AWAITING_GATE1 | `/scratch/out/` → S3 → 执行机 |
| `T09–T12_real_benchmarks_h2` | **Phase 2C**：真实番茄 Task 1/2/4 决胜 + 混系筛查 + H2 裁决（Gate 2） | 主力执行机 + 总控 | QUEUED | `reports/` |
