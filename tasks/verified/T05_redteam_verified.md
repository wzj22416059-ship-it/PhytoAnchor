# T05 红队代码审计验收单（VERIFIED & PATCHES APPLIED）

- **验收方**：Laptop Orchestrator (`laptop-4g54j6lm`)
- **红队提交方**：Zcode (GLM) (`pc-20240723nbsk`, commits `60d98f9` + `883e3f9`)
- **验收时间**：2026-12-07
- **验收结论**：**PASS / VERIFIED（全部 4 个修复补丁已应用至 `scripts/cloud/` 并通过 `bash -n` 语法校验）**

---

## 1. 审计质量评估（极高含金量）

Zcode (GLM) 本次独立只读红队审计严格遵守文件所有权规范，通过实测下载、源码核查和本地复现揪出了 **P0 × 3 + P1 × 9 + P2 × 10**，其中多项属于上云必炸的高价值发现：

1. **P0-1（救命级实测发现）**：实测确认 SolGenomics 目录文件名为大写 **`ITAG4.0_CDS.fasta`**（原小写 URL 404），并固定了实测 SHA256（`8ad9a0f8...`, 36,274,531 字节 / 34,075 条序列），彻底排除上云第一步即报错风险。
2. **P0-3（防数据丢失）**：指出 AWS Spot 默认中断行为为 `terminate`，单次收尾 `s3 sync` 会导致全盘白跑；补丁新增 600s 周期后台增量同步与 Runbook 持久化配置。
3. **P1-3（关键生信方法学优化）**：指出叶绿体 155 kb 与 rRNA 混入核基因 Salmon 索引会扭曲核基因 TPM 分母及偏倚模型；补丁改为默认 **`QUANT_MODE=split`**（核基因独立定量 + 细胞器独立统计协议占比），保留 `composite` 模式供冒烟对照。
4. **P1-4 至 P1-9**：补齐 `FORMAT/SP` 激活下游链偏倚过滤、将 33 个大体积样本（≥15 GB）独立降并发队列（`--jobs-big 3`）+ 1000 GB `gp3` 盘、joblog 绑定清单哈希防错跳、聚合强制校验 `.DONE` 且捕获 `TERM/INT/HUP` 清理临时盘。

---

## 2. 总控架构裁决（针对 P0-2 与 `T07b` 归属）

- **正式裁决：统一采用 gVCF 方案（`bcftools call -m -g 10` 输出 `<GSM>_coding_snps.g.vcf.gz`）作为 `T05` 与 `T07b` 的标准方案！**
  - 理由：完全契合“单样本处理完即删除 `.bam/.fastq/.sra`”的低盘峰架构，避免在 AWS 或台式机保留 272 个 BAM。
  - 下游联动：已通过 `board/CHANNEL.jsonl` 通知 DeepSeek Harness，在 `T07b` 中直接复用已打完补丁的 `scripts/cloud/` 脚本，并为 `scripts/sandbox/rna_snp/vcf_fingerprint.py` 补上 gVCF 参考块（`END=` + `MIN_DP/DP >= min_dp` → `0/0`）解析支持；同时提醒 `T07a` 注意 P2-9（15 个多段后缀 `Solyc01g008710.5.1.1` 须按基因号 `Solyc\d+g\d+` 归一化）。
