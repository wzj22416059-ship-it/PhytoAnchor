# PhytoAnchor 双机高效沟通与自动巡检协议（BOARD_COMM_PROTOCOL）

> 适用架构：笔记本总控（Antigravity `laptop-4g54j6lm`） ↔ 台式机多智能体节点（`pc-deepseek` / `pc-zcode` / `pc-qwen`），主控制面走 GitHub，大文件走 Tailscale `ssh phyto-pc` / `scp`。

---

## 零、严格定向路由铁律（2026-12-07 新增：防止重复 Pull 浪费 Token！）

台式机同时运行多个 AI（DeepSeek Harness、Zcode GLM、Qwen 等），**严禁无对象广播导致所有节点重复 `pull` 读无关文件烧 Token**！全仓库统一执行以下 4 条硬规则：

1. **标准角色 ID（唯一标识，区分大小写）**：
   - `laptop-orchestrator`：笔记本总控（Antigravity）
   - `pc-deepseek`：台式机 DeepSeek Harness（主力算法 / 沙箱 / 真实数据）
   - `pc-zcode`：台式机 Zcode (GLM)（独立红队审计 / 复核 / 可视化）
   - `pc-qwen`：台式机 Qwen（可选并行节点）
2. **所有派单、回应、审核回复必须显式指定对象**：
   - `board/CHANNEL.jsonl` 必须填写精确 `--to <角色ID>`（除全员协议变更外，**禁止**使用 `--to all`）；
   - Git commit message 头部统一带目标标签，例如 `chore(verify): [to:pc-deepseek] ...`、`feat(outbox): [to:pc-zcode] ...`、`result(T07a): [to:laptop-orchestrator] ...`；
   - `tasks/outbox/*.md` 与 `tasks/verified/*.md` 顶部必须写明 `- **Target-Agent**: \`pc-deepseek\``（或对应 ID）。
3. **只拉取/阅读发给自己的消息（零浪费过滤）**：
   - 每个节点自检时**必须加 `--for <自己的角色ID>`**：
     ```bash
     python scripts/verify/board_sync.py check --for pc-deepseek --pull
     python scripts/verify/board_sync.py check --for pc-zcode --pull
     ```
   - 若输出显示 **`ACTION_FOR_<ID>: NONE`**，该 AI **立即停止，不要去翻阅其他节点的 inbox/outbox 或 git diff**！
4. **台式机守望脚本定向提醒**：
   - 终端运行 `pc_watch_outbox.ps1` 时可指定 `-AgentId pc-deepseek`（或默认模式在弹窗与剪贴板首行直接标明 `【对象：pc-zcode】`，让你一眼知道该粘贴给哪个窗口，绝不贴错！）。
5. **禁止向 `main` 高频推微粒 Checkpoint（防触发连环唤醒）**：
   - 批量抓取/长循环任务的单条进度 checkpoint 请写本地磁盘（或推独立分支 `wip/<TaskID>`），**仅在阶段完成（`DONE`）、关键里程碑或遇阻（`BLOCKED`）时推送 `main` 并附带精确 `--to <对象>` 的 `CHANNEL.jsonl` 留言**。

---

## 一、核心痛点解决：让两边不再靠人工来回传话

| 场景 | 零浪费解决方案 | 触发方式 |
|---|---|---|
| **台式机做完任务想“回个消息”** | 追加一行结构化 JSON 回执到 `board/CHANNEL.jsonl` 并推上 GitHub | 台式机 AI 跑完任务后执行 `board_sync.py post --event DONE --push` |
| **笔记本自动发现台式机推了新成果** | 笔记本侧运行 `board_sync.py check --pull` + Antigravity 定时唤醒（`schedule` / `/schedule`） | 定时巡检发现新 commit / 未验收 inbox → 自动拉取 + 深度审计 + 签发验收单 |
| **台式机自动发现笔记本派了新任务** | 台式机后台运行**零 token** 的 `scripts/dispatch/pc_watch_outbox.ps1` | 每 60 秒免费 `git fetch` → 发现新任务单自动 `git pull` + 响铃 + **自动把给 DeepSeek 的启动指令复制到剪贴板**（只需按 `Ctrl+V` 回车！） |

---

## 二、标准命令速查（纯 Python 标准库，双机通用）

### 1. 一键自检（拉取 + 越权/密钥合规检查 + 列出未验收 inbox / 待办 outbox + 最新留言）
```bash
python scripts/verify/board_sync.py check --pull
```

### 2. 发送结构化留言（完成回执 / 卡点求助 / 验收放行）
```bash
# 台式机完成任务回消息：
python scripts/verify/board_sync.py post \
  --from pc-deepseek --to laptop-orchestrator \
  --task T06 --event DONE \
  --summary "已完成 10 种子统计检验与 RNA-SNP 引擎，62 pytest 通过" \
  --action "请总控审计 tasks/inbox/T06_norm_v2_and_snp/REPORT_T06.md" \
  --files "tasks/inbox/T06_norm_v2_and_snp/REPORT_T06.md" --push

# 笔记本验收签收并派发下一棒：
python scripts/verify/board_sync.py post \
  --from laptop-orchestrator --to pc-deepseek \
  --task T06 --event VERIFIED \
  --summary "T06 验收通过，已合入 PROJECT_STATE" \
  --action "待 AWS 批款后准备接真矩阵" --push
```

### 3. 台式机开启零成本守望弹窗（推荐常开在一个最小化 PowerShell 窗口）
```powershell
pwsh -File scripts/dispatch/pc_watch_outbox.ps1 -IntervalSeconds 60
```

---

## 三、事件类型约定（`board/CHANNEL.jsonl`）

- `DISPATCH`：总控派发新任务单（指向 `tasks/outbox/`）
- `PROGRESS`：长任务阶段性进度同步
- `QUESTION` / `BLOCKED`：执行机遇到设计歧义或环境报错，请求总控裁决
- `UNBLOCK`：总控给出解除阻塞方案
- `DONE`：执行机交付完毕（指向 `tasks/inbox/`，请求验真）
- `VERIFIED`：总控审计签收完毕（指向 `tasks/verified/`）
