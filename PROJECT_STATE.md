# PhytoAnchor 全局状态账本（PROJECT_STATE）

> **最后更新**：2026-12-19（总控验收归档 `T20`、`T21` [合成夹具]、`T22` [双独立审计]、`T23` [25 篇 DOI 核验 + `PRJNA1348326` / `PRJDB14723` 留出集]、`T24` [`M1-Fix`]；本机 WSL 独立复现 `298 passed / 11 skipped / 0 failed`，`README.md` 与 `PROJECT_STATE.md` `preflight` 全绿；`M0` `BENCHMARK_PROTOCOL.md` 待 Checker 签字后启 `T25`）
> **GitHub 仓库**：`https://github.com/wzj22416059-ship-it/PhytoAnchor`
> **双机协同拓扑**：笔记本总控 `laptop-orchestrator` ↔ 主力执行机 `pc-20240723nbsk`（`pc-deepseek` + `pc-zcode`，主通道走 GitHub 文件黑板；私有内网 IP 已脱敏）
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
  - **番茄 `tissue_v2` 抢救**：原始正则漏掉 `fruit` 并将 179 条 `Fruit pericarp` 错判为 `seed/kernel`！修复后 **`fruit` 0 → 549 条**，`other/unknown` **677 → 47 条**；**多组织桥接研究按 T01 脚本定义**（非 EXCLUDE、`tissue_v2 != other/unknown`、≥2 类）**为 20 个（含 callus/cell）**；若把 `other/unknown` 也当组织类型则为 21 个（多 `GSE164382`）；若在该 21 口径再排除 callus/cell 为 20 个（少 `GSE109772`、仍含 `GSE164382`）；若在 T01 20 口径再排除 callus/cell 则为 19 个（少 `GSE109772`）。精确 GSE 列表见 `tasks/inbox/T24_m1_fixes/REPORT_T24_M1_FIXES.md` §3。
  - **番茄 53 个原始强标签规范化**（`data/canonical/tomato_label_map.tsv`，0 未映射）：新增 `is_engineered_or_mutant` 标记，揪出 145+ 条挂自然品种名但实为单基因突变体/RNAi/过表达的样本；纯自然野生型品种 × 研究 **Cramér's V = 0.847**（全 20×89 列联表 `scipy` 复核校正，原 `0.822` 漏计空单元格，N = 1,126），含 ≥2 自然野生型品种的桥接研究共 **7 个**（四大主力品种同框：`GSE206365` leaf 与 `GSE255611` stem）。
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
| `T07b_unblock_gvcf_and_minipilot` | **Phase 2A+**：单类折守卫 + gVCF 解析 + **6 样本 WSL2 真实 FASTQ；`head 5M` vs `seqtk 5M` 仅 `n=1` SRR（`SRR1706546`）：11.3% 转录本 >2× / `p95 = 3.549 log2 ≈ 11.7×`；叶绿体 0.05–2.38%；揪出 `GSE206365` 无原始读段** | `pc-deepseek` | **DONE (VERIFIED; n=1 SRR 限定)** | `tasks/verified/T07b_minipilot_verified.md` |
| `T08_figures_and_t07a_audit` | **Phase 2A+**：独立复核 T07a + 3 张 300-DPI 主图；`T08b` 精修标签 + 新增 Fig4 消融图（**并揪出 `11.7×` 笔误**） | `pc-zcode` | **DONE (VERIFIED)** | `tasks/verified/T08_figures_verified.md`, `T08b_figures_verified.md` |
| `T08c_sync_fig1c_retraction` | **Phase 2A+**：同步刷新 Fig1 Panel C 对齐 `T07a` 1 折真值 + Fig4 补注 `(≈11.7x fold)` | `pc-zcode` | **DONE (VERIFIED)** | `tasks/verified/T08c_figures_verified.md` |
| `T09_real_snp_cross_study_16` | **Phase 2A+**：16/16 真实番茄全跑通（M82 跨研究+跨器官 4/4=100%；初版跨研究 4/14=28.6%，但总控法医审计揪出 `vcf_fingerprint.py` L172 `max_block_len=200` 与 L244 `min_alt_depth` 误杀 `AD=1,99` 纯合 SNP 两处 P0 Bug） | `pc-deepseek` | **DONE (VERIFIED → T09b)** | `tasks/verified/T09_real_snp_16_verified.md` |
| `T09b_forensic_snp_rescue` | **Phase 2A+ 里程碑**：修复 `vcf_fingerprint.py` 双 P0 Bug（29,310 纯合位点）+ Task 1 质控（`mapped >= 10%` 拦 2 例 0.0028% 废库）后，14 洁净样本（7 研究）跨研究配对 **`AUROC = 0.9398 (U = 812/864)`，研究级精确置换单侧 `p = 0.01905 (12/630)`**（未校正配对 MW `p = 1.23e-6` 仅作描述），中位 IBS 分离 **`38×`**（`0.00077` vs `0.0293`）；跨研究 1-NN 可评 `12` 样本中命中 **`8/12 (66.7%)`**（Ailsa Craig 4/4、M82 4/4、Moneymaker 0/4、Micro-Tom 无跨研究候选未测）；LOCO 留一面板防线 `1.00/1.00/0.80/0.75` | `pc-deepseek` | **DONE (VERIFIED + AUDITED)** | `tasks/verified/T09b_forensic_snp_verified.md` |
| `T08d_fig5_real_rna_snp_proof` | **Phase 2A+**：300-DPI Fig 5（14 洁净样本真实 IBS 热图 + R0→R2+QC 救援阶梯，精确核实 `38×` 与 `p = 1.23e-6`） | `pc-zcode` | **DONE (VERIFIED)** | `tasks/verified/T08d_fig5_verified.md` |
| `T11_moneymaker_introgression_and_bridge` | **Phase 2A+**：Moneymaker `GSE294808` 234 位点富集 ch06 (`3.0×`)/ch11 (`3.9×`) 区域分歧；250k–5M 深度无饱和（1M 仅占 5M 24.2%）；`GSE135232` 桥接实证 RNA-SNP 边际 `186×` vs 表达谱 `1.32×`（`29×` 边际优势） | `pc-deepseek` | **DONE (VERIFIED)** | `tasks/verified/T11_snp_deepdive_verified.md` |
| `T12_real_h2_isogenic_and_kmer_tier2` | **Phase 2A+**：`GSE49289` 1,231 位点 0 差异证实 H2 序列通道；单研究无参 21-mer 300k/2.1s 达 `AUROC = 1.0`（`GSE65242 0.41` 后在 `T14` 纠偏为中性面板 `0.0205`） | `pc-deepseek` | **DONE (VERIFIED + REVISED IN T14)** | `tasks/verified/T12_h2_and_kmer_verified.md` |
| `T13_manuscript_tables_and_draft_kit` | **Phase 2A+**：Tables 1–3 自动化构建 + 三门禁撤回数字 Linter（0 告警）+ Fig 1–5 矢量母版 + 27 篇引文 Methods/Results 骨架；校出全表 `Cramér's V = 0.847` | `pc-zcode` | **DONE (VERIFIED)** | `tasks/verified/T13_manuscript_kit_verified.md` |
| `T14_cross_study_kmer_msh1_and_maize` | **Phase 2A+**：纠偏 `GSE65242` 为中性面板 `0.0205 WARN_BORDERLINE` + 固化 `isogenic_guard` / `flag_low_mapping` / `preflight_selfaudit`；诚实证伪无参 k-mer 跨研究（番茄 28 对含研究内配对；`AUROC 0.495–0.526` → 限单研究内）；玉米 `GSE39232` 演示 `AUROC 0.75`；LOCO 留一面板防线 `4/4` 过线 | `pc-deepseek` | **DONE (VERIFIED)** | `tasks/verified/T14_cross_study_and_maize_verified.md` |
| `LIT01_rnaseq_progress_2024_2026` | **2024–2026 文献增补**：104 篇 DOI 核验最新文献（13 环节），证实核心缺口在 2026 年仍空白 | `pc-zcode` | **DONE (VERIFIED)** | `tasks/verified/LIT01_rnaseq_progress_2024_2026_verified.md` |
| `T10_nn_domain_gen_prototype` | **Phase 2C 预备**：8 种子 + 真实番茄 445 通路 GO GMT 复测完毕（`PathwaySparseDANN` 从 `0.140 → 0.237` 大幅回血，但 `N≈300` 仍显著输于线性 `0.419–0.472`, `p=0.0078` → 小样本不晋级，封存待 3,206 全量启） | `pc-deepseek` | **DONE (VERIFIED)** | `tasks/verified/T10_nn_domain_gen_verified.md`, `data/reference/tomato_itag4_go.gmt` |
| `T07_T08_aws_pilot_260` | **Phase 2B (AWS `us-east-1` 实跑完成)**：`272` 队列完成 **`260 PASS (95.6%)`**，核心表达矩阵（`33,950 × 260`）与 QC 指纹已入库 `data/pilot_260/`；均耗时 `541 s/样本`（推算 1,000 样本 `\$10.32` Spot / 3,206 样本 `\$33.10` Spot） | AWS `us-east-1` + 总控 | **DONE (PARTIAL 260/272)** | `data/pilot_260/*`, `tasks/verified/T16_il_pan_and_260_audit_verified.md` |
| `T15_coexpression_engine_and_asat_benchmark` | **Co-expression 探索 #1**：260 份真实番茄 `M0–M3b` 共表达基准 + `ASAT` 阳性对照（揭示 `Solyc12g006330` 缺失及表皮毛稀疏） | `pc-deepseek` | **DONE (VERIFIED)** | `tasks/verified/T15_coexpression_260_verified.md` |
| `T16_il_pantranscriptome_and_coexpr_viz` | **IL/BIL 泛转录组 + AWS-260 审计**：纯标准库 M82×LA0716 双亲泛转录组流水线（21 项单测）+ 260 样本审计（低比对尾多为 `rRNA-depleted`；栽培种 polyA 内 Heinz 1706 参考偏倚 `p=0.797`，但 Heinz 仅 `n=4` 且仅一个研究，不能外推为广谱 cultivar 结论）+ 180 mm 规范 Fig 6 | `pc-zcode` | **DONE (VERIFIED; p=0.797 限定 n=4/研究)** | `tasks/verified/T16_il_pan_and_260_audit_verified.md` |
| `T17_m4_coexpr_asat1_and_trichome_cohort` | **Co-expression 探索 #2**：`M4` 帕累托测试（`M4b w50` GO 中位 `0.6427` vs `M2 0.6400`，`p=0.185` 不显著，暂作候选默认）+ **已撤销候选：`Solyc12g006820`；T19 序列核验 `0/419` 8-mer，非 `SlASAT1`** + 1,516 样本表皮毛/果皮/IL-BIL 扩库清单 | `pc-deepseek` | **DONE (VERIFIED; 候选已撤销)** | `tasks/verified/T17_coexpr_m4_and_cohort_verified.md` |
| `T18_joint_767_m4_coexpression` | **审计修复 v2**：修复 `M3` 零方差 `NaN` 重归一化；同边数三轴评测 + `GSE151451`（~4% 共享读段果皮子集）独立外部复现（方向一致率 `66.38%`；`|r|>=0.3` 严格复现仅 `0.385%`，方向一致不等于效应复现）；**修复折内选特征 + `tissue_v2` 17 折零泄露真实 LOSO：A 组均值领先（200 特征 `BA 0.8235` vs `0.7418`；2000 特征 `0.8235` vs `0.7908`），但 2000 特征下 B 组单方法 `combat_addon` 最高 `0.8480`，不能称 A 全面胜出** | `pc-deepseek` | **DONE (VERIFIED; 口径收窄)** | `tasks/verified/T18_audit_fix_and_replication_verified.md` |
| `DECISION_PHASE3_SCOPE` | **已拍板（选 B）**：正式将「M82×LA0716 双亲泛转录组（Phase 3A）+ 证据化 Co-expression（Phase 3B）」并入 PhytoAnchor 并更新 `README.md` | PI + 总控 | **DONE (OPTION B)** | `README.md`, `PROJECT_STATE.md` |
| `T19_evidence_cards_gse_dedup_and_asat1` | **Phase 3B 里程碑**：`35 GSM` 确定性连通分量去重 → **64 canonical studies**（10 次乱序 100% 不变，17 折零泄露 LOSO 与 T18 逐列一致 `BA=0.8235`）；升级结构化共表达证据卡（`r_global / r_within / leaf / fruit / N_eff / tau2 / I2 / Simpson / drop-1 / delta_r`）；序列实锤 **`SlASAT1 (Solyc12g006330)` 真正缺失于 ITAG4.0 CDS**（`Solyc12g006820` `0/419` 8-mer 正式撤销候选），而 Track A `M82_T2T × LA0716_T2T` 自动找回 `SlASAT1/SpASAT1` (`OG17837`, `419/419`) | `pc-deepseek` | **DONE (VERIFIED)** | `tasks/verified/T19_evidence_cards_verified.md` |
| `TrackA_MGI30_full_il_pan` | **Phase 3A 内部实测里程碑（数据留本地不推公库）**：30/30 全深度 MGI（86.34 GB, `ISR` 100%, 中位 `2,233` LA0716 PAV, `--min-genes 15` 滤除 `276/311` 毛刺）：15/15 奇数复本为 100% 纯合 `IL10-3`（`chr10:64.11–66.79Mb`, 7.4 kb 断点零漂移），并盲检发现偶数对照组 12/15 复本携带 `chr06+chr11` 完美共变（`r=0.999014`）的 `3.4%–91.6%` 连续混杂 | 总控（本地 WSL） | **DONE (LOCAL)** | `deliverables/20261216_mgi30_full_il_pan/`（本地未推公库） |
| `T20_evidence_card_ranking_annotation_and_wave2_ready` | **Phase 3B 精修 + Wave-2 接驳**：证据卡加 `N_eff` 收缩排序 + `GOLD/SILVER/BRONZE/CONFLICT` 分级（分级分数非显著性检验）+ GO 注释 + `GSE151451` 外部复现列（sign agree 与严格效应复现分报）+ `Solyc12g006820` 防复燃守卫 + Wave-2 一键合库脚本与单测（T24：`GSE151451` 40 GSM 硬排除，eligible resolved 369；真实 Wave-2 仍未入库） | `pc-deepseek` | **DONE (VERIFIED + HARDENED IN T24)** | `tasks/verified/T20_evidence_cards_v2_verified.md` |
| `T21_il_pan_v2_homolog_tiers_and_unification` | **Phase 3A v2**：三层同源归组（`HOMOLOG_LINKED`/`TRUE_PAV`）、原生估计计数视图、seqtk/Python 均匀抽稀、two-pass；`0dc1d9d` 全库 `273 passed/11 skipped`（合成夹具）；**限制**：LA0716 `is_pav` 在全状态（含 AA/AB）保留，有坐标 M82 `is_pav` 在 BB 被删，Pass2 逐样本 TPM 分母漂移（留待 `T25`） | `pc-deepseek` | **DONE (VERIFIED · SYNTHETIC-ONLY)** | `tasks/verified/T21_il_pan_v2_verified.md` |
| `T22_m1_repo_audit` | **M1 双独立只读审计**：DeepSeek `19044`（`0d6b2ad`，34 行追溯 + 24 缺陷）+ Codex `19045`（25 行复核 + 14 缺陷，独家拦截 Wave-2 40 个 `GSE151451` 样本并独立复算 `T09b` `12/630` 与 `T20` 300 行）；非冻结项已于 `T24` 关闭 | Independent Checkers（DeepSeek `19044` + Codex `19045`） | **DONE (VERIFIED)** | `tasks/verified/T22_m1_repo_audit_verified.md` |
| `T23_competing_methods_and_heldout` | **M3 前置（纯文献与元数据）**：25 篇 DOI 实时核验（纠正 `E-AURC` 出处为 `arXiv:1805.08206`）、12 工具竞争矩阵、锁定 `M2` 外部基线（`Salmon InfRV` + `Terminus`）及 `ZERO-LOOK` 公开留出集（`TOM-01 = PRJNA1348326`、`CROSS-01 = PRJDB14723` 6 库 `37.01 GB`） | `pc-zcode` | **DONE (VERIFIED)** | `tasks/verified/T23_competing_methods_and_heldout_verified.md` |
| `T24_m1_fixes` | **M1-Fix**：关闭双审计全部 P0/P1 非冻结项；Wave-2 `GSE151451` 40 GSM 硬排除（可入池 `369`）、空 run 过滤、QC→去重顺序、原始重复表头/QC 冲突检测；`T09b` 630 精确置换（`812/864`, `12/630`）；`T01` `V=0.847`；preflight/lint/路径卫生；本机 WSL 复现 `298 passed/11 skipped` | `pc-deepseek` | **DONE (VERIFIED)** | `tasks/verified/T24_m1_fixes_verified.md` |
