# AWS `us-east-1` 云端就近计算部署与成本保护手册（T05 Runbook）

> **核心原则**：所有计算在 **`us-east-1` (N. Virginia)** 就近直连 NCBI 免费公开桶 `s3://sra-pub-run-odp` 完成，每条样本处理完毕立即销毁原始 `.sra/.fastq/.bam`，只留存 `< 2 MB/样本` 的表达矩阵、QC 指纹与编码区 RNA-SNP VCF。

## 1. 推荐 EC2 实例规格（务必选 `us-east-1`！）

- **Region**：`us-east-1`（必须！否则拉 `sra-pub-run-odp` 不走免费同区路由）
- **AMI**：Ubuntu Server 24.04 LTS (x86_64)
- **Instance Type**：`c6i.8xlarge`（32 vCPU / 64 GB RAM，Spot ≈ \$0.55/hr，On-Demand = \$1.36/hr）
- **Storage**：1 块 `400 GB gp3` EBS 卷（挂载至 `/scratch`，供 8 并发 worker 临时展开 SRA，处理完单样本自动清空）
- **预算安全阀**：建议在 AWS Budgets 设置 **\$20 告警 / \$30 封顶告警**。

## 2. 一键启动流程

```bash
# 1. 拉取 PhytoAnchor 仓库
git clone https://github.com/wzj22416059-ship-it/PhytoAnchor.git
cd PhytoAnchor

# 2. 一次性安装环境 + 构建番茄 ITAG4.0 + 叶绿体 (NC_007898.3) + rRNA 复合索引（约 5-8 分钟）
bash scripts/cloud/00_setup_aws_tomato_env.sh /scratch/phytoanchor_ref

# 3. 先跑 Stage 0 冒烟验证（12 样本，含 GSE206365 桥接 + head vs seqtk 5M 消融实验，约 15 分钟，< $1）
bash scripts/cloud/02_run_pilot_batch.sh --stage smoke --jobs 4

# 4. 检查冒烟产出无误后，跑 Stage 1 全量 272 样本（约 3-6 小时，$3-$6 Spot）
bash scripts/cloud/02_run_pilot_batch.sh --stage full --jobs 8 --s3-dest s3://<你的桶>/phytoanchor_pilot/
```

## 3. Spot 中断续跑 & 防账单泄漏

- **断电/Spot 回收续跑**：每条样本完成后自动写入 `/scratch/out/<GSM>/.DONE`，重启后重新执行同一条 `02_run_pilot_batch.sh` 命令会自动跳过已完成样本。
- **回传并销毁**：
  1. 确认 `tomato_full_tpm_matrix.tsv.gz`、`tomato_full_qc_fingerprints.csv` 和所有 `*_coding_snps.vcf.gz` 已同步到 S3（总大小 < 2 GB）或 `scp` 回本地；
  2. **立刻在 AWS Console 执行 `Terminate Instance` 并确认删除临时 EBS 卷**，避免闲置计费！
