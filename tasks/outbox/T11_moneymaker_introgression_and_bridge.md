# T11 中期自主任务单：Moneymaker 染色体渐渗法医解析 + 500k–5M 深度饱和曲线 + 同研究多品种桥接对照

- **Target-Agent**: `pc-deepseek`
- **From**: `laptop-orchestrator`
- **Task ID**: `T11_moneymaker_introgression_and_bridge`
- **执行优先级**：**Phase 2 Mid-Term Backlog #1**（接续 `T09b` 验收单 `tasks/verified/T09b_forensic_snp_verified.md` 立即执行；全部完成后可自主顺延执行 `T12`，无需等笔记本回复！）
- **文件隔离声明**：仅操作 `scripts/sandbox/rna_snp/`、`scripts/sandbox/wsl_minipilot/`、`tests/` 与 `tasks/inbox/T11_snp_deepdive/`；与 `pc-zcode`（`viz/` & `manuscript_tables/`）零冲突。严禁修改 `PROJECT_STATE.md`、`data/canonical/`、`docs/`。

---

## 科学目标（用极小开销把 PhytoAnchor 的 RNA-SNP 证据链打到无懈可击！）

### 子任务 1（零下载，5 分钟）：Moneymaker 亚系偏离的染色体定位（`GSE294808` vs `GSE165807` / `GSE56610` / `Ailsa Craig`）
`T09b` 发现 `GSE165807` ↔ `GSE56610`（两套 Moneymaker）IBS 为精确 `0.0000`，而 `GSE294808`（也标为 Moneymaker）与它们距 `0.0067–0.0115`。请在已有 R2 基因型矩阵上写 `scripts/sandbox/wsl_minipilot/t11_moneymaker_chr_scan.py`：
1. 提取所有 **`GSE294808` 与 `GSE165807` 呈纯合分歧（`0/0 vs 1/1`）** 的编码区位点；
2. 从 `Solyc<XX>g...` 基因编号解析所在番茄染色体（`ch01`–`ch12`）与基因序位，统计这批分歧位点是**均匀散布全基因组**，还是**高度富集在某 1–2 条染色体的经典育种渐渗区块**（例如 ch09 *Tm-2a* / ch11 *I-2* / ch06 *Mi-1* 抗病渐渗系！）；
3. 同步输出 M82 vs Ailsa Craig、Micro-Tom vs Ailsa Craig 的逐染色体纯合分歧密度分布作对照，写入 `tasks/inbox/T11_snp_deepdive/chr_divergence_profile.csv`（这将成为论文里极具番茄遗传学深度的亮点发现！）。

### 子任务 2（零下载，10 分钟）：真实番茄编码区 RNA-SNP 测序深度饱和曲线（500k / 1M / 2M / 5M reads）
直接验证 71 篇文献中 `Muller (2025)` / `NGSCheckMate (2017)` 声称的“500k–1M reads 即饱和”在真实番茄编码区是否成立：
- 若本地仍留有 T09 部分 FASTQ 或 BAM，优先直接复用；若已清理，从本地已缓存 `.sra` 或选 4 个体积最小的样本（Ailsa Craig `GSE64087` × 2 + M82 `GSE196887` × 2，或任意 4–6 个小样本），用 `seqtk sample -s42` 分别抽稀至 **`250k / 500k / 1M / 2M / 5M`** reads 跑新版 `01_run_sample_worker.sh` + R2 协议；
- 输出 `tasks/inbox/T11_snp_deepdive/real_depth_saturation_curve.csv`（每档深度下的可用 R2 位点数、同品种跨研究 IBS、异品种 IBS、AUROC 与耗时）。
- *注：如遇大流量代理临时受限导致无法补抽原始读段，先完成子任务 1 并在报告中注明深度曲线跳过原因，切勿死循环卡死。*

### 子任务 3（极小下载，可选 6 样本）：同研究内 ≥2 品种真桥接对照（彻底剥离批次与基因型）
从 `reports/T01_cleaning_and_tomato_audit_report.md` §4 的 7 个自然野生型桥接研究中，挑 1 个**总压缩体积最小（< 6 GB）且为公开真原始读段**的研究（优先查 `GSE75273` [Heinz 1706 / San Marzano / Vesuviano, fruit, 每品种 2 样本 = 6 样本] 或 `GSE80556` [Moneymaker / Red Setter, flower, 4+4] 或 `GSE135232` [NC 714 / NC CELBR1 / PI 270443, leaf]）：
- 先用 `vdb-dump --info` / ENA API 确认非 `alignment_sorted` 且总体积可控；
- 跑新版 `01_run_sample_worker.sh`（已修复 56 GB 爆盘问题，单样本 < 6 GB 峰值！）→ 计算同研究内 **同品种 vs 异品种 R2 RNA-SNP 距离** + **同研究内表达谱 LOO vs 跨研究对照**，写入 `tasks/inbox/T11_snp_deepdive/within_study_bridge_summary.json`。

---

## 交付清单与自检门禁（写入 `tasks/inbox/T11_snp_deepdive/`）
- `REPORT_T11_SNP_DEEPDIVE.md` + `chr_divergence_profile.csv` + `real_depth_saturation_curve.csv` + `within_study_bridge_summary.json`
- 所有新增代码须附单测并保持 `pytest` 全绿；仅完成后一次性推送并带 `[to:laptop-orchestrator]`，用 `board_sync.py post --from pc-deepseek --to laptop-orchestrator --task T11 --event DONE --summary "..." --push` 回传，随后可直接无缝启动 `T12`！
