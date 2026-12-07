# T05 红队代码审计任务单（AWS 上线前安全与边界体检）

- **Task ID**: `T05_redteam_audit`
- **Owner**: 独立红队节点（`pc-20240723nbsk` — Qwen / Zcode(GLM)，如未启用则由 DeepSeek 单独开新会话审）
- **Reviewer / Verifier**: 笔记本总控 (`laptop-4g54j6lm`)
- **审查对象**（只读审查，不要直接修改原脚本；把问题与修复补丁建议写入 inbox 报告）：
  - `scripts/cloud/00_setup_aws_tomato_env.sh`
  - `scripts/cloud/01_run_sample_worker.sh`
  - `scripts/cloud/02_run_pilot_batch.sh`
  - `scripts/cloud/README_AWS_RUNBOOK.md`
  - `data/manifests/tomato_pilot_284_srr_resolved.csv`

---

## 红队重点排查清单（请逐项给出 PASS / RISK / BUG 判定与复现/修复代码）

1. **参考基因组下载可靠性 (`00_setup_aws_tomato_env.sh`)**：
   - `solgenomics.net` FTP/HTTPS 偶尔限流或断连，请核查 ITAG4.0 CDS 真实 URL 是否可达、文件格式是否含多异构体/版本号，并给出 NCBI RefSeq / Ensembl Plants 备用下载源与 SHA256/行数校验。
   - 检查 `tomato_chloroplast_NC_007898.fa` 与 `tomato_rrna.fa` 放进 `Salmon` 索引时，**整条 155 kb 叶绿体基因组作为单个转录本条目**是否会导致 Salmon 有效长度/GC bias 计算异常，还是应改用叶绿体 CDS/rRNA 注释或 `minimap2`/decoy 统计叶绿体占比！**（非常关键的生信细节，请重点核查！）**
2. **多 Run 混合布局与低深度样本边界 (`01_run_sample_worker.sh`)**：
   - 如果某个 GSM 有多个 SRR，且其中一个 SRR 原始 reads < 5M，或者总 reads < 5M，`seqtk sample -s42 <fq> 5000000` 实际表现是什么？（是否报错、是否静默全量保留？）
   - 如果 `fasterq-dump --split-3` 对某些 paired-end 数据同时吐出 `_1.fastq`、`_2.fastq` 和 orphan `.fastq`，当前脚本是否安全处理？
   - **编码区 RNA-SNP (`minimap2 -ax sr` 比对 CDS)**：因为 `ITAG4.0_cds.fasta` 只有编码序列，若 150 bp 双端读段跨越 5'UTR/3'UTR 或内含子剪接边界，软剪切（soft-clipping）是否影响 `bcftools mpileup`？对比 `ITAG4.0_cDNA.fasta`（含 UTR）vs `ITAG4.0_cds.fasta` 哪个更适合同时给 `Salmon` 定量与 `minimap2` 提 SNP？
   - 检查 `01_run_sample_worker.sh` 里内嵌 Python 块中 `$(date +%s)` 是否在 heredoc `<<PY` 下正确展开、以及 `wall_seconds` 是否有引号/变量展开陷阱。
3. **Spot 中断、并发磁盘峰值与成本防泄漏 (`02_run_pilot_batch.sh`)**：
   - `tomato_pilot_284_srr_resolved.csv` 中最大单样本压缩 SRA 为 21.52 GB（解压 FASTQ 可能 > 80–100 GB）；8 个 worker 并发时，400 GB `/scratch` EBS 是否存在 OOM / 满盘风险？建议按体积降序/交错调度还是限制并发数（如 6 workers）？
   - 检查 `02_run_pilot_batch.sh` 的 `parallel --resume-failed` 在 Spot 中断重跑时的行为，以及聚合脚本遇到个别缺失/失败样本是否会崩溃。

---

## 交付清单

- `tasks/inbox/T05_redteam_audit/REPORT_T05_REDTEAM.md`（按 **P0 必修 / P1 建议修 / P2 优化** 分级列出问题和精确 diff 补丁）
