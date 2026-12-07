# PhytoAnchor 多模型与多 Harness 协同拉通协议（ARCHITECTURE_COLLAB）

## 1. 核心架构：文件系统黑板（File-Based Blackboard）

为了在 **总控 Agent（本工作区）**、**DeepSeek（API / Harness）**、**Zcode（GLM）** 以及后续扩展的模型/检索脚本之间实现零失真拉通，采用**文件即消息总线**架构：

- **绝不依赖跨平台聊天记录传递上下文**；
- 所有协作方只读写统一目录 `d:/Gemini Workspace/phytoanchor/`（建议开启 Git 管理，每次任务入库做一次 commit）。

```text
总控 Agent (设计 / 切片 / 验收 / 入库)
   │
   ├── 1. 写入标准任务单 ──▶ tasks/outbox/<TASK_ID>.json (或 .md)
   │
   ├── 2. 执行渠道（双轨兼容）
   │      ├─ 轨道 1（全自动 API）：scripts/dispatch/run_task.py 调用 DeepSeek / GLM / Qwen / Kimi 官方 API
   │      └─ 轨道 2（外部 Harness）：Zcode / DeepSeek Harness 读取 outbox 任务单执行
   │
   ├── 3. 产出落盘 ────────▶ tasks/inbox/<TASK_ID>.<worker>.json (或 .tsv/.md)
   │
   ├── 4. 机械+逻辑验收 ───▶ scripts/verify/verify_<TASK_ID>.py
   │      ├─ 不通过 ──▶ 生成错误报告，打回重跑
   │      └─ 通过   ──▶ 归档至 tasks/verified/ 并合入 data/canonical/
   │
   └── 5. 更新账本 ────────▶ PROJECT_STATE.md
```

---

## 2. 各模型与工具的分工矩阵

| 角色 / 工具 | 推荐承担的任务 | 严禁承担的任务 |
|---|---|---|
| **总控（本地工程与架构）** | 全局实验设计、数据去污、确定性统计、云端生信流水线开发、验收脚本编写、最终入库与汇报整合 | 不跳过机检验收直接信任外部模型文本 |
| **DeepSeek（API / Harness）** | ① 批量 GEO 自由文本元数据抽取（补齐缺失处理/发育期）；② 标签规范化初筛；③ **红队审稿（Red-Team）**：审查生信脚本与实验设计的数据泄漏、统计漏洞 | 不闭卷编造 DOI、BioProject 或基因型 WGS 来源 |
| **Zcode（GLM）** | ① 独立沙盒任务执行（如拉取并跑通 PXN / Rank-In / TDM 等第三方包）；② 工程样板代码与辅助脚本开发；③ 与 DeepSeek 对批量抽取结果做交叉一致性抽检 | 不直接修改 `data/canonical/` 或篡改 `PROJECT_STATE.md` |
| **官方检索 API（零幻觉基座）** | **NCBI E-utilities / ENA Portal API**（查 SRA、BioProject、WGS 覆盖度）；**Europe PMC / OpenAlex / Crossref API**（查真实 DOI 与 OA 全文） | — |
| **可选扩展模型** | **Claude / Qwen-Coder**（深度代码审计与静默 bug 排查）；**Kimi / Qwen-Long**（输入真实论文 PDF/XML 做带原文逐字引文的文献摘录） | — |

---

## 3. 标准化任务包（Task Packet）格式约定

每个派发到 `tasks/outbox/` 的任务单必须包含以下 6 个字段：

1. `task_id`：全局唯一编号（如 `T02_tomato_meta_llm_extract`）
2. `goal`：一句话可验证目标
3. `inputs`：最小输入数据路径（只喂当前切片，不喂无关历史废稿）
4. `output_path`：强制落盘路径（一律位于 `tasks/inbox/`）
5. `output_schema`：严格输出格式（JSON Schema / TSV 列名 / Markdown 章节）
6. `hard_constraints & acceptance_checks`：红线禁令 + 可机检的验收条件（例如行数一致、枚举合法、证据非空、`unknown` 诚实标注）

---

## 4. API 配置约定（安全规范）

- 所有 API Key **禁止硬编码进任何脚本或提交到 Git**；
- 统一通过系统环境变量或本地被 `.gitignore` 忽略的 `.env` 文件注入：
  - `DEEPSEEK_API_KEY` / `DEEPSEEK_BASE_URL`（默认 `https://api.deepseek.com`）
  - `GLM_API_KEY` / `GLM_BASE_URL`（智谱 OpenAI 兼容端点）
  - （可选）`QWEN_API_KEY`、`KIMI_API_KEY`、`ANTHROPIC_API_KEY`
- 统一通过标准 OpenAI-Compatible HTTP 接口调用，做到**一行参数切换模型、断点续跑、限流指数退避、异常不丢已收结果**。
