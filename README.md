# PhytoAnchor · 植物公共转录组锚定、渐渗系无偏定量与证据化共表达框架

本目录是 **PhytoAnchor** 项目的唯一权威工作区（Single Source of Truth）。原始交接快照完整保留于只读目录 `../PACKAGE_2026-12-07/`，**禁止直接修改原始快照**。

> **架构定位（2026-12-16 正式拍板：三层闭环）**：本项目经 175 篇 DOI 核验文献与真实番茄大规模实测，正式放弃早期「靠纯表达内源管家基因做跨研究校正」的旧设想，确立服务于植物公共库整合与番茄渐渗系（IL/BIL）基因发掘的三层架构：
> 1. **Phase 1–2A/2B（质量与身份底座）**：统一重定量（5M `seqtk` 均匀抽稀）+ 建库/低比对硬门禁（`MIN_SALMON_MAP_PCT=10%`）+ **Tier-1 编码区 RNA-SNP 遗传身份锚定**（跨研究 `AUROC=0.9398`，研究级置换单侧 `p=0.01905`，LOCO 留一面板防线 `1.00/1.00/0.80/0.75`）+ **严格单样本零泄露表达上下文**（17 折 `tissue_v2` 零泄露 LOSO `BA=0.8235` 全面胜出跨批校正）。
> 2. **Phase 3A（渐渗系双亲泛转录组无偏引擎）**：面向番茄渐渗系（M82 × *S. pennellii* LA0716 IL/BIL），构建纯标准库双亲合并泛转录组（`scripts/sandbox/il_pan/`），无需事前 DNA 重测序与拼 N 套伪基因组，一步产出无参考偏倚统一 TPM（含双方 PAV 及 `Solyc` 映射）、等位比与 `AA/AB/BB` 渐渗断点。
> 3. **Phase 3B（证据化跨研究 Co-expression 基因发掘引擎）**：面向 `ASAT` 酰基糖、果实类胡萝卜素（`LCYE` 等）及渐渗系表型靶标发掘，以「结构化共表达证据卡（`r_global / r_within / τ² / N_eff / Simpson 冲突标记`）」取代单一黑箱分数，消除跨研究技术假阳性并量化生物学异质性。

## 目录结构

```text
phytoanchor/
├── PROJECT_STATE.md          # 全局状态账本（所有 Agent/协作者开始工作前必读）
├── README.md                 # 本说明
├── docs/
│   ├── 00_original_idea.txt                # 原始立项备忘
│   ├── 00_project_overview_2026-12-07.md   # 阶段总览快照
│   ├── 00_literature_survey_2026-12-07.md  # 已收回的跨研究方法学调研
│   └── ARCHITECTURE_COLLAB.md              # 多模型/API 协同与验收拉通协议
├── data/
│   ├── raw/                  # 原始输入数据拷贝（只读约定）
│   ├── canonical/            # 【唯一可信】通过机械验收后的干净数据表
│   └── manifests/            # 冻结的实验抽样清单（Task 2 / Task 4 / 云端定量）
├── tasks/
│   ├── outbox/               # 总控派发给外部模型/API 的标准化任务单
│   ├── inbox/                # 外部模型返回的原始产出（未经验证禁止下游使用）
│   └── verified/             # 通过机械与逻辑验收后的归档结果
├── scripts/
│   ├── dispatch/             # 多模型统一 OpenAI-Compatible API 调度器（DeepSeek/GLM 等）
│   ├── verify/               # 确定性机械验收脚本与单元测试
│   └── cloud/                # AWS us-east-1 云端就近定量 + 随机抽稀 + RNA-SNP 流水线
└── reports/                  # 周报、实验报告、老板汇报材料
```

## 快速拉通规则（给所有协作者与外部 Harness）

1. **只信文件，不信聊天历史**：开始任何子任务前，先读 `PROJECT_STATE.md` 和对应的 `tasks/outbox/<task_id>.*`。
2. **输出只进 `tasks/inbox/`**：任何外部模型（DeepSeek / GLM / 其它）产出的结果先写进 `tasks/inbox/`，必须通过 `scripts/verify/` 校验后才能合并进 `data/canonical/`。
3. **禁止编造外部事实**：任何 DOI、BioProject、WGS 来源、杂种优势群归属，未查证一律留空或标 `unknown`。
