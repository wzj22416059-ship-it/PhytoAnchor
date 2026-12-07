# PhytoAnchor 全局状态账本（PROJECT_STATE）

> **最后更新**：2026-12-07
> **GitHub 仓库**：`https://github.com/wzj22416059-ship-it/PhytoAnchor`
> **双机 Tailscale 拓扑**：笔记本总控 `laptop-4g54j6lm` (`100.75.39.126`) ↔ 主力执行机 `pc-20240723nbsk` (`100.123.68.103`)，已实测直连互通
> **维护原则**：本项目唯一真相源。任何路线变更、新确立数字、已闭环风险、派发任务均在此登记。

---

## 1. 已拍板的战略路线（2026-12-07 决议）

| 决策项 | 决议 | 核心依据与备注 |
|---|---|---|
| **主战物种** | **番茄（Solanum lycopersicum）**为主；玉米作为方法学对照/压力测试床 | 实验室主攻番茄；无参考基因型陷阱（Heinz 1706 仅 22 样本）；Task 2 组织覆盖极佳 |
| **Task 4 架构** | **升级为「RNA-SNP + 表达谱」双通道解耦** | 回 SRA 取原始 FASTQ 已天然拥有编码区变异；同时建立面向小众/无参物种的降级架构（单参考保守编码区 SNP → 无参 k-mer SNP pair → 无 FASTQ 时纯表达谱降级） |
| **跨研究归一化** | **主攻路线 A（冻结参考映射 / 相对排序 / TSP）+ 路线 B（`fastp` 技术指纹 + 稳定 mRNA 锚点）**；**同步将 PXN 下发外部 AI 跑通验证** | 放弃小 RNA 通用锚点与全量重跑 ComBat；PXN 作为独立对比分支，先验真实可用性再决定是否纳入主线 |
| **H2 湿实验** | **暂缓启动**，先以公共数据跨研究 LOSO 基准定边界 | 避免在未经公共数据证伪的假设和存在 DNA 天花板效应的样本设计上浪费经费 |
| **计算与取数** | **转向 AWS `us-east-1` 云端就近计算**（直连 `s3://sra-pub-run-odp`） | 解决本地 0.1–0.5 MB/s 瓶颈与 110 MB 前缀截断偏差；本周需先产出阶段硬成果用于汇报立项 |
| **多模型协同** | **轨道 1（API 化）+ 本地文件系统黑板拉通**：核心总控（本工作区） + DeepSeek（harness/API） + Zcode（GLM） + 确定性检索与校验脚本 | 严禁外部产出未经验收进入 `data/canonical/` |

---

## 2. 当前已核实的关键基准数字与新发现（2026-12-07 审计）

### 已确立资产
- **三物种 GEO 审计表**：水稻 9,820（9,814 去重） / 玉米 6,978 / 番茄 3,261 样本。
- **玉米同研究分母（`GSE116496`, 48/48）**：基因型效应 / 条件效应 = 1.40；留一基因型 100%；跨条件迁移 91.7%–100%。
- **方法学调研**：已收回并归档至 `docs/00_literature_survey_2026-12-07.md`。

### 2026-12-07 原始表核查发现的待修复问题（P0）
1. **番茄标签×研究共线极高**：规范化后 **Cramér's V = 0.804**（N=1,216, 36 标签, 85 研究）。四大主力品种（Moneymaker / M82 / Micro-Tom / Ailsa Craig）在同一研究内同框的**全库仅 2 个研究**（`GSE206365` leaf、`GSE255611` stem/other，均为 M82 vs Moneymaker）。
2. **审计表与 `p1_manifest_300` 存在非 bulk 污染**：
   - `p1_manifest_300.csv` 混入 2 条单细胞（`GSE157759`）和 2 条 small RNA（`GSE15286`）；
   - 潜在 scRNA/spatial：番茄 19 / 玉米 27 / 水稻 41；
   - 潜在 smRNA/Ribo-seq：玉米 53 / 水稻 181。
3. **番茄多组织同框研究稀缺**：175 个含已知组织的研究中，含 ≥2 组织的研究仅 **16 个**（leaf & root 同框仅 5 个）。Task 2 必须使用多组织混合跨研究集，不能只用叶片。
4. **番茄元数据隐藏金矿**：被 `geolib.py` 标为 `not_stated` 的 59% 扰动和 73% 发育阶段中，大量信息实际存在于 `chars` 和 `title` 自由文本中（如 `GSE220056` 的 fruit load 处理），极适合用 DeepSeek/GLM API 批量重抽取。

---

## 3. 本周冲刺目标（用于向老板汇报 & 申请 AWS 云预算）

- [ ] **M1. 数据去污与番茄标签规范化**：剔除三物种 scRNA/smRNA 污染；完成番茄 53 个原始标签的规范化表（`data/canonical/tomato_label_map.tsv`）。
- [ ] **M2. 元数据 LLM 重挖**：通过 API 调度器调用 DeepSeek/GLM 重抽番茄 3,261 条 `chars/title`，显著提升 Task 3（扰动）与发育期标注覆盖率，并生成前后对比统计图/报告。
- [ ] **M3. 冻结跨研究抽样清单**：输出严格“每研究限额抽样”的番茄 Task 2（~80 样本）与 Task 4 叶片集（~100–120 样本）清单，映射至 SRA/ENA Run accession 并估算精确文件体积与 AWS 费用。
- [ ] **M4. 外部算法探路（PXN 等）**：派发任务给外部 AI 验证 PXN 代码仓库可用性并搭建 `Rank-In / TDM / RUVg / PXN` 统一评估脚手架。
- [ ] **M5. 云端流水线就绪**：产出可直接部署到 AWS `us-east-1` 的无人值守定量 + 真随机抽稀 + 轻量 RNA-SNP 脚本与费用预算单（给老板审批）。

---

## 4. 任务队列看板

| Task ID | 目标 | 负责方 | 状态 | 输入/输出路径 |
|---|---|---|---|---|
| `T00_workspace_init` | 建立规范化工作区与拉通协议 | 总控 | **DONE** | `phytoanchor/` |
| `T01_clean_audit_and_tomato_labels` | 审计表去污 + 番茄 53 标签规范化 | 总控 | PENDING | `data/canonical/tomato_label_map.tsv` |
| `T02_tomato_meta_llm_extract` | 批量抽取番茄缺失的扰动/发育期/建库元数据 | DeepSeek / GLM API | PENDING | `tasks/outbox/T02_*` → `tasks/inbox/` |
| `T03_pxn_and_norm_sandbox` | 核验 PXN 代码并跑通玩具集 + 基准脚手架 | 外部 AI / Zcode | PENDING | `tasks/outbox/T03_*` |
| `T04_tomato_sra_manifest_and_budget` | 生成番茄跨研究抽样清单 + SRA 映射 + AWS 费用测算 | 总控 | PENDING | `data/manifests/` |
| `T05_aws_pipeline_v1` | AWS `us-east-1` 流水线（S3→seqtk→fastp→Salmon→RNA-SNP） | 总控 + DeepSeek 红队审计 | PENDING | `scripts/cloud/` |
