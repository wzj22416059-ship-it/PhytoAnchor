# PhytoAnchor 第一阶段 · 核心总控工作区

本目录是 **PhytoAnchor（植物公共转录组双通道解耦：RNA-SNP 序列身份锚定 + 严格单样本表达上下文锚定）** 项目的唯一权威工作区（Single Source of Truth）。
> **架构定位说明**：本项目经 71 篇文献与真实番茄数据实证，已正式放弃早期「靠纯表达内源管家/锚点基因做跨研究校正」的旧设想，确立**序列变异锁遗传身份（Tier-1 编码区 RNA-SNP，跨研究主线；Tier-2 无参 k-mer 仅限单研究内）+ 零泄露单样本表达特征判器官/生理状态**的双通道路线。
原始交接快照完整保留于只读目录 `../PACKAGE_2026-12-07/`，**禁止直接修改原始快照**。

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
