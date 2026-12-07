# AWS `us-east-1` 云端就近计算部署与成本保护手册（T05 Runbook）

> **核心原则**：所有计算在 **`us-east-1` (N. Virginia)** 就近直连 NCBI 免费公开桶 `s3://sra-pub-run-odp` 完成，每条样本处理完毕立即销毁原始 `.sra/.fastq/.bam`，只留存 `< 2 MB/样本` 的表达矩阵、QC 指纹与编码区 RNA-SNP VCF。
>
> T05 红队审计修订（详见 `tasks/inbox/T05_redteam_audit/REPORT_T05_REDTEAM.md`）：补充根卷与数据卷容量、Spot 中断行为、S3 写权限与参考文件校验；修正 SGN 参考文件名。

## 1. 推荐 EC2 实例规格（务必选 `us-east-1`！）

- **Region**：`us-east-1`（必须！否则拉 `sra-pub-run-odp` 不走免费同区路由）
- **AMI**：Ubuntu Server 24.04 LTS (x86_64)
- **Instance Type**：`c6i.8xlarge`（32 vCPU / 64 GB RAM，Spot ≈ \$0.55/hr，On-Demand = \$1.36/hr）
- **数据卷**：挂载到 `/scratch` 的 **gp3** 卷。**建议 1000 GB**（原方案 400 GB）：`fasterq-dump` 官方说明临时目录最坏可达最终 FASTQ 的 10 倍；清单中两个最大样本各约 21.5 GB SRA / 33 GB FASTQ，按 8 并发估算峰值 219–352 GB（临时空间为 FASTQ 的 0–1 倍），余量不足。gp3 为 \$0.08/GB-月，多出的 600 GB 跑 7 小时约 \$0.5。
- **根卷**：**建议 30 GB**（默认 8 GB）。若未扩容，`00_setup` 会把 micromamba 环境放到 `/scratch/micromamba`（设置 `MAMBA_ROOT_PREFIX`）。
- **预算安全阀**：建议在 AWS Budgets 设置 **\$20 告警 / \$30 封顶告警**。

## 2. 启动前的三项设置（成本与数据安全的关键）

1. **Spot 中断行为设为 `stop`**（默认是 `terminate`，会把实例连同标记为随实例删除的卷一起销毁）。需要：Spot 请求类型为 `persistent`；数据卷（`/scratch`）**不要**勾选“随实例终止时删除”。中断后 EC2 会在有容量时自动重启，`/scratch/out` 里已完成的样本得以保留，只需重新执行第 4 步的命令。
2. **给实例配置 S3 写权限**（实例角色 IAM Role，或 `aws configure`）。第 4 步的 `--s3-dest` 上传需要凭据；读取 `sra-pub-run-odp` 不需要。
3. **先设中断提醒**：Spot 回收前有 2 分钟警告，批处理脚本默认每 10 分钟（`--sync-every 600`）把已完成的结果增量同步到 S3，中断时只损失尚未同步的部分。

## 3. 一键启动流程

```bash
# 1. 拉取 PhytoAnchor 仓库
git clone https://github.com/wzj22416059-ship-it/PhytoAnchor.git
cd PhytoAnchor

# 2. 一次性安装环境 + 构建番茄 ITAG4.0 + 叶绿体 (NC_007898.3) + rRNA 索引（约 5-8 分钟）
#    SGN 上的文件名是 ITAG4.0_CDS.fasta（大写 CDS）；下载后由脚本校验 SHA256 与记录数
bash scripts/cloud/00_setup_aws_tomato_env.sh /scratch/phytoanchor_ref

# 3. 先跑 Stage 0 冒烟验证（12 样本，含 GSE206365 桥接 + head vs seqtk 5M 消融实验，约 15 分钟，< $1）
bash scripts/cloud/02_run_pilot_batch.sh --stage smoke --jobs 4

# 4. 检查冒烟产出无误后，跑 Stage 1 全量 272 样本（约 3-6 小时，$3-$6 Spot）
bash scripts/cloud/02_run_pilot_batch.sh --stage full --jobs 8 --s3-dest s3://<你的桶>/phytoanchor_pilot/
```

冒烟阶段结束后请核对：

- `cat /scratch/phytoanchor_ref/REFERENCE_SHA256SUMS.txt`：`ITAG4.0_cds.fasta` 的 SHA256 应为 `8ad9a0f8…e23248`（34,075 条 CDS）。
- `tomato_smoke_missing_samples.txt` **不应存在**（存在则说明有样本未完成，原因见对应 `GSM*/logs/`）。
- `tomato_smoke_qc_fingerprints.csv` 中的 `subsampling_target_reached`：为 `false` 的样本 reads 数不足 5M（全量清单中有 16 个 GSM 属于这种情况，属正常）。

## 4. Spot 中断续跑 & 防账单泄漏

- **中断后续跑**：每条样本完成后写入 `/scratch/out/<GSM>/.DONE`；重新执行第 3 节第 4 步的同一条命令即可，已完成的样本会被跳过，只补跑未完成的。
- **清单变更后**：`02_run_pilot_batch.sh` 的 joblog 文件名包含清单的校验值，清单一旦更新会自动换新日志，不会因序号错位而漏跑样本。
- **回传并销毁**：
  1. 确认 `tomato_full_tpm_matrix.tsv.gz`、`tomato_full_qc_fingerprints.csv` 和所有 `*_coding_snps.vcf.gz` 已同步到 S3（总大小 < 2 GB）或 `scp` 回本地；
  2. **立刻在 AWS Console 执行 `Terminate Instance` 并确认删除临时 EBS 卷**，避免闲置计费！

## 5. 已知限制（审计确认，接入真实数据前请知悉）

- **定量方式**：默认 `QUANT_MODE=split`——核基因 TPM 来自仅含 ITAG4.0 CDS 的索引（偏倚模型只用核基因 reads 学习），叶绿体与 rRNA reads 由单独的小索引统计。原复合索引方式可用 `QUANT_MODE=composite` 复现；冒烟阶段建议两种模式各跑一次，比较核基因 TPM 是否一致。
- **rRNA 参考**：`X51576.1`（17S rRNA 基因，1,800 bp）与 `X13557.1`（25S rRNA 基因，3,381 bp）是两条独立的基因记录，不含 5.8S 与 5S rRNA，`rrna_read_frac` 是下限估计。
- **协议判定阈值**（叶绿体或 rRNA 占比 ≥ 5%）尚未用已知建库方式的样本验证。
- **RNA-SNP**：比对参考为 CDS（无 UTR）。若希望更多位点可分型，可改用 `ITAG4.0_cDNA.fasta` 比对并限制在 CDS 区域内 calling；VCF 已注解 `FORMAT/SP`、`FORMAT/ADF/ADR` 供下游过滤链偏倚。
