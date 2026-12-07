# T07a + T07b 任务单：不等 AWS！台式机直跑真实番茄公开表达矩阵 + WSL2 12 样本真实 FASTQ 迷你实跑

- **Task ID**: `T07_pc_real_tomato_fasttrack`
- **Owner**: 主力执行机 (`pc-20240723nbsk` — DeepSeek Harness，已核实 `D:` 剩余 78.6 GB + 已装 WSL2 Ubuntu！)
- **Reviewer / Verifier**: 笔记本总控 (`laptop-4g54j6lm`)
- **前置参考**:
  - T06 验收单（**必读第 2 节 `bcftools -mv` 漏 `0/0` 关键修复**）：`tasks/verified/T06_norm_v2_and_snp_verified.md`
  - 番茄三套清单：`data/manifests/tomato_task2_tissue_v1.csv`、`tomato_task4_cultivar_leaf_v1.csv`、`tomato_h2_isogenic_proxy_v1.csv`、`tomato_pilot_284_srr_resolved.csv`
  - 沟通协议：`docs/BOARD_COMM_PROTOCOL.md`（每完成一个子阶段请用 `board_sync.py post --event PROGRESS/DONE --push` 回消息！）

---

## 战略意图

AWS `us-east-1` 仍用于最终 272 样本（538 GB SRA）全量拉通；但在等待 PI 审批预算期间，台式机完全可以在 **0 美元成本**下先把**真实番茄数据**跑出第一波硬实证，直接把立项汇报从“模拟数据”升级到“真实番茄实测”！

---

## Part 1 (`T07a`)：真实番茄 GEO 公开表达矩阵跨研究 LOSO 基准（Windows 原生即可跑，优先！）

许多番茄 GEO 研究已经在 NCBI GEO 提供了现成的补充表达矩阵（`counts` / `TPM` / `FPKM`，每研究仅 1–10 MB，几分钟即可下载完）：

1. **自动抓取与筛选（`scripts/sandbox/real_geo/fetch_geo_tomato_matrices.py`）**：
   - 遍历 `tomato_task2_tissue_v1.csv` 和 `tomato_task4_cultivar_leaf_v1.csv` 涉及的独立 `GSE`（共 50+ 个）；
   - 通过 NCBI GEO FTP / HTTP 接口检查每个 `GSE` 的补充文件列表（`suppl/`），自动下载体积适中（`< 50 MB`）且为基因级计数/TPM/FPKM 表达表的 CSV/TSV/TXT/XLSX（下载的原始文件放 `tmp/` 或 `.gitignore` 忽略目录，**不要提交进 Git**）；
   - 记录每个 `GSE` 是否有现成表达表、ID 空间（`Solyc` 版本 `ITAG2.4/3.2/4.0`）、量纲（raw counts / FPKM / TPM），输出覆盖审计表 `tasks/inbox/T07a_real_geo_expr/geo_suppl_audit.csv`。
2. **统一基因 ID 与矩阵拼接**：
   - 将各研究的 `SolycXXgXXXXXX` 去掉版本号后缀取交集（保留公共表达基因集，如 ≥ 10,000 个基因），把 raw counts/FPKM 尽量标注清楚量纲（对 raw counts 做 CPM/TPM 统一，或在报告中严格区分混合量纲风险！）；
   - 至少汇总出 **≥ 8 个独立番茄研究** 的真实表达矩阵（优先覆盖 Task 2 多器官 + Task 4 核心品种）。
3. **直连 `run_real_matrix.py` 跑真实 LOSO 基准**：
   - 在真实番茄 GEO 表达矩阵上跑通全套 A/B 组方法（含 `qn_target`、`tdm`、`raw_log2_tpm`、`tsp_rank`、`yugene`、`upc_approx`、`ruvg_seg`、`fsqn`、`combat_addon`），对比 `inflated` vs `LOSO` Macro-F1（3 分类器）！
   - 产出：`tasks/inbox/T07a_real_geo_expr/REPORT_T07a_REAL_GEO.md` + `real_task2_loso.csv` + `real_task4_loso.csv`（如有足够品种研究）。

---

## Part 2 (`T07b`)：WSL2 Ubuntu 12 样本真实番茄 FASTQ 迷你实跑（`Stage 0` 提前验证 + `head vs seqtk` 消融！）

已通过 Tailscale SSH 确认台式机具备 **WSL2 Ubuntu** 且 **`D:` 剩余 78.6 GB**。本阶段在本地挑 **12 个极小体积的番茄样本**（优先选压缩 SRA `< 0.8 GB/样本`，总计仅 **~6–10 GB**，必须包含叶桥接研究 `GSE206365` 的 M82 + Moneymaker 及 `GSE64087` Ailsa Craig / `GSE56610` 花+叶）：

1. **落地 P0 修复（`bcftools` 不漏 `0/0` 位点）**：
   - 按 `tasks/verified/T06_norm_v2_and_snp_verified.md` 第 2 节要求，在 WSL2 迷你实跑流水线中采用 **两遍联合位点分型**（Pass 1 汇总 12 样本所有变异坐标 `sites.tsv` → Pass 2 用各样本 `cds.bam` 执行 `bcftools mpileup -T sites.tsv | bcftools call -m` 无 `-v`），同时把这一修复方案回写建议给 `T05` 云端脚本！
   - 同步验证 `00_setup_aws_tomato_env.sh` 中的参考序列构建（**顺手核实**：整条 155 kb 叶绿体进 `Salmon` 索引是否正常，以及 `ITAG4.0_cDNA` vs `ITAG4.0_cds` 哪个更适合同时定量 + `minimap2` 提 SNP）。
2. **产出 4 项真实番茄 FASTQ 硬结果**（全落盘 `tasks/inbox/T07b_local_wsl_12/`，大中间文件放 `D:\tmp\` 不进 Git）：
   - ① **`head 5M` vs `seqtk 5M` 真实 TPM 与 SNP 偏差实测**（直接填补 71 篇文献证据缺口 #3！）；
   - ② **真实番茄叶绿体读取占比（`chloroplast_read_frac`）+ `fastp` 指纹**（验证 Task 1 协议推断）；
   - ③ **真实番茄 12 样本编码区 RNA-SNP IBS / VAF 聚类**（验证 `GSE206365` 的 M82 vs Moneymaker 与跨研究 Ailsa Craig 是否 100% 精准分离！）；
   - ④ **实测单样本耗时、内存与磁盘峰值**，反向校准 AWS `c6i.8xlarge` 报价单！

---

## 执行建议与回报机制

- **先跑 Part 1 (`T07a`)**，出结果后立刻推送并用 `board_sync.py post --from pc-deepseek --to laptop-orchestrator --task T07a --event DONE --summary "..." --push` 回消息；
- 再切入 **Part 2 (`T07b`)**（若 WSL2 网络拉取慢或工具安装卡点，立刻用 `board_sync.py post --event BLOCKED` 留言，笔记本定时巡检会自动接管协助！）。
- **严禁**：提交 `*.fastq*` / `*.sra` / `*.bam` / `>20 MB` 文件，或修改 `PROJECT_STATE.md` / `data/canonical/`。
