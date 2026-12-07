# T09 任务单：16 样本 / 8 现代研究真实番茄跨研究 RNA-SNP 认证闭环（WSL2 实跑）

- **Target-Agent**: `pc-deepseek`
- **From**: `laptop-orchestrator`
- **Task ID**: `T09_real_snp_cross_study_16`
- **前置验收**：`tasks/verified/T07b_minipilot_verified.md`（T07b 已 PASS！你发现的 3 处 `01_run_sample_worker.sh` bug 已由总控在 commit `560fd2b` 修复并合入 `scripts/cloud/01_run_sample_worker.sh`！）

---

## 科学目标（在等 AWS 批款期间，直接拿下 PhytoAnchor 最硬的真实数据主图！）

利用台式机已就绪的 WSL2 工具链（实测 75 秒/样本）与 ODP S3 15–20 MB/s 通道，在 **4 大番茄品种 × 2 个独立现代高质量研究（共 16 样本 / 8 研究，总 SRA 24.74 GB；其中 `GSE64087` 2 样本已在 T07b 跑完，实际仅需新跑 14 个样本）** 上实证：
1. **跨研究品种认证准确率（Cross-study 1-NN）**：Moneymaker (`GSE165807` + `GSE294808`)、M82 (`GSE196887` + `GSE264066`)、Micro-Tom (`GSE174607` + `GSE148887`)、Ailsa Craig (`GSE64087` + `GSE235023`)；
2. **跨器官压力测试**：Ailsa Craig（leaf vs fruit）、M82（root vs leaf）→ 实证 RNA-SNP 免疫 47% 组织表达方差；
3. **跨平台压力测试**：Micro-Tom（Illumina NovaSeq 6000 vs BGISEQ-500）→ 实证 RNA-SNP 免疫跨测序仪平台偏移；
4. **同批真实表达谱 vs RNA-SNP 一比一决胜**：同一批 16 样本的 Salmon TPM（`QUANT_MODE=split`）跑 `norm_bench` LOSO vs 同批 gVCF 跑 `vcf_fingerprint.py --site-panel` 跨研究 1-NN（以及 500k / 1M / 5M 下采样深度敏感性测试）！

---

## 执行要求与防踩坑指引

1. **输入清单**：`data/manifests/tomato_snp_proof_16.csv`
2. **先验 schema 再下载/自动回退**：
   - 下载每条 `.sra` 后先 `vdb-dump --info` 确认不是 `alignment_sorted`；若遇到 `alignment_sorted` 或 0-bp reads，直接用新版 `scripts/cloud/01_run_sample_worker.sh`（commit `560fd2b`）内置的 **ENA FASTQ 自动回退**（全部 16 条已确认在 ENA 有公开记录）。
   - 直接复用已修复好的 `scripts/cloud/01_run_sample_worker.sh`（不再需要本地打补丁副本；无需开 `ABLATION_HEAD=1` 省时间）。
   - 所有大文件（`.sra/.fastq/.bam/.g.vcf.gz`）一律存 `D:\tmp\t09_work\`，**单样本跑完即删 `.sra/.fastq/.bam`**，绝对不提交大文件进 Git！
3. **严禁高频微粒 Push**：所有进度留本地，仅在全部跑完（或真正遇阻）时推送一次 `main`，commit message 必带 `[to:laptop-orchestrator]`，并通过 `board_sync.py post --from pc-deepseek --to laptop-orchestrator --task T09 --event DONE --summary "..." --push` 回传！

---

## 交付清单（写入 `tasks/inbox/T09_real_snp_16/`）
- `REPORT_T09_REAL_SNP_16.md`（含比对率/叶绿体 QC 表、跨研究 RNA-SNP 1-NN 准确率、跨器官/跨平台成对 IBS 与 VAF 距离、同批真实表达谱 LOSO vs RNA-SNP 正面对决表、以及是否发现任何疑似公共库误标样本！）
- `real_16_qc_fingerprints.csv`、`real_16_ibs_distance.csv`、`real_16_vaf_correlation.csv`、`real_16_snp_vs_expr_summary.json`
