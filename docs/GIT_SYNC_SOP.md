# PhytoAnchor 双机 GitHub 同步操作手册（GIT_SYNC_SOP）

> **拓扑结构**：
> - **笔记本（总控节点）**：规划、派发任务单（`tasks/outbox/`）、验收代码与数据、合并入库（`data/canonical/`）、更新 `PROJECT_STATE.md`
> - **另一台电脑（执行节点：DeepSeek / Qwen / GLM / R 沙盒）**：拉取任务单、执行计算与沙盒实验、把产出写入 `tasks/inbox/`

---

## 1. 零冲突铁律（为什么永远不会打架）

两台电脑严格按**目录所有权**分工，天然避免 Git 合并冲突：

| 目录 / 文件 | 谁可以改 | 谁只读 |
|---|---|---|
| `PROJECT_STATE.md`、`docs/`、`tasks/outbox/`、`data/canonical/`、`tasks/verified/`、`scripts/verify/` | **仅笔记本（总控）** | 另一台电脑 |
| `tasks/inbox/`、`scripts/sandbox/`（如 PXN 试验代码） | **另一台电脑（执行节点）** | 笔记本只读并验收 |
| `.env`、`*.fastq*`、`*.sra`、`*.bam`、`work/` | **双方均被 `.gitignore` 忽略，永不进 Git** | — |

---

## 2. 首次初始化绑定（仅做一次）

### 在笔记本（当前电脑）执行：
```powershell
cd "d:\Gemini Workspace\phytoanchor"
git init -b main
# 若未配置全局用户名邮箱，先配置：
# git config user.name "你的名字"
# git config user.email "你的邮箱"
git add .
git commit -m "chore: init phytoanchor workspace and handoff docs"
git remote add origin https://github.com/wzj22416059-ship-it/PhytoAnchor.git
git push -u origin main
```

### 在另一台电脑执行：
```bash
git clone https://github.com/wzj22416059-ship-it/PhytoAnchor.git
cd phytoanchor
# 复制 .env.example 为 .env 并填入本机可用的 API Key（不要提交 .env）
```

---

## 3. 日常双机拉通标准动作（每次只需 3 行命令）

### 笔记本派发任务（Push）
```powershell
cd "d:\Gemini Workspace\phytoanchor"
git pull --rebase origin main
git add tasks/outbox/ PROJECT_STATE.md docs/ scripts/
git commit -m "dispatch(T0X): <任务简述>"
git push origin main
```

### 另一台电脑接单执行并回传（Pull → 跑任务 → Push）
```bash
cd phytoanchor
git pull --rebase origin main
# 让 DeepSeek / Qwen / GLM 按 tasks/outbox/T0X 执行，产出写入 tasks/inbox/
git status   # 确认没有误包含 .env 或超大文件（>20MB 禁止进 Git）
git add tasks/inbox/
git commit -m "result(T0X): <worker名> 完成输出"
git push origin main
```

### 笔记本收回验收并入库（Pull → Verify → Push）
```powershell
cd "d:\Gemini Workspace\phytoanchor"
git pull --rebase origin main
# 总控运行 scripts/verify/verify_T0X.py 验收，通过后合入 data/canonical/ 并更新 PROJECT_STATE.md
git add data/canonical/ tasks/verified/ PROJECT_STATE.md
git commit -m "verify(T0X): 验收通过并入库"
git push origin main
```

---

## 4. 防踩坑红线

1. **禁止提交大文件**：GitHub 单文件硬限制 100 MB（建议 >20 MB 的矩阵或原始数据一律走网盘/云端 S3，不要 `git add`）。当前 `data/raw/audit/` 三个 CSV 最大仅 4.4 MB，可以安全进私有仓库。
2. **禁止提交密钥**：每次 `git add` 前先扫一眼 `git status`，确保 `.env` 永远不在列表里。
3. **先 `git pull --rebase` 再 `push`**：养成习惯，保持提交历史是一条干净直线。
4. **推荐使用私有仓库（Private Repo）**：虽然当前数据来自公共 GEO，但包含课题路线、实验设计和未发表分析，务必设为 Private。
