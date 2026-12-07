# T05 红队代码审计报告（REPORT_T05_REDTEAM）

- **Task ID**：`T05_redteam_audit`
- **审计方**：独立红队节点 Zcode (GLM)（`pc-20240723nbsk`）
- **验收方**：笔记本总控（`laptop-4g54j6lm`）
- **审计基线**：commit `63f2f9e`（`scripts/cloud/*` 与清单自 `d36462d` 起未变动）
- **审计日期**：2026-12-07
- **审计方式**：只读审查，**未修改任何原脚本**；修复以补丁形式附在 `tasks/inbox/T05_redteam_audit/patches/`
- **一句话结论**：流水线整体设计合理（断点续跑、均匀抽稀、双通道定量），但**当前状态下无法在 AWS 上跑通**：参考基因组下载地址返回 404（P0-1），且存在结果只在收尾时才上传、Spot 默认中断即全部丢失的成本/数据风险（P0-3）。共 **P0 × 3、P1 × 9、P2 × 10**。

> 说明：`P0-2`（`bcftools call -mv` 不输出 `0/0` 位点）由总控在 T06 验收中发现，本报告将其纳入统一的修复补丁并注明出处；其余问题为本审计独立发现。

---

## 1. 任务单逐项判定

| # | 排查项 | 判定 | 说明 | 对应条目 |
|---|---|---|:---:|---|
| 1a | ITAG4.0 CDS 真实 URL 是否可达 | **BUG** | 脚本中的文件名大小写错误，服务器返回 HTTP 404 | P0-1 |
| 1b | 文件格式（异构体 / 版本号） | PASS | 34,075 条 CDS，每基因恰好 1 个异构体，ID 无重复；15 个 ID 多一段后缀 | P2-9 |
| 1c | NCBI RefSeq / Ensembl Plants 备用源 | **RISK** | NCBI 的 SL4.0 目录没有 CDS 文件；Ensembl Plants 的 SL4.0 CDS 文件 ID 带 `mRNA-` 前缀，不能直接替换（见第 7 节） | P1-1 |
| 1d | SHA256 / 行数校验 | **BUG** | 脚本没有任何校验，下载中断留下的残缺文件会被当作已完成 | P1-1 |
| 1e | 叶绿体整条基因组作为单个转录本进入 Salmon 索引 | **RISK** | 有效长度本身没有问题；问题在于核基因 TPM 的分母和偏倚模型会被细胞器 reads 主导 | P1-3 |
| 2a | 多 Run 样本中某个 SRR 不足 5M reads | PASS | 脚本先拼接全部 SRR 再抽稀，单条 Run 的深度不影响结果 | — |
| 2b | `seqtk sample` 在总 reads 不足 5M 时的行为 | PASS | 不报错、不重复，静默输出全部 reads（已读源码并实测） | P2-2 |
| 2c | `fasterq-dump --split-3` 的 orphan reads | PASS | 无配对的 reads 写入 `<SRR>.fastq`，脚本将其丢弃，不会混入配对数据 | P2-7 |
| 2d | 编码区 RNA-SNP 用 CDS 比对：软剪切与 UTR | **RISK** | 软剪切碱基不进入 pileup，不会产生假变异；但 UTR 来源的 reads 全部浪费，可分型位点偏少 | P2-6 |
| 2e | heredoc `<<PY` 下 `$(date +%s)` 的展开 | PASS | 未加引号的 heredoc 会正确执行命令替换，`wall_seconds` 数值正确（已复现） | P2-1 |
| 2f | `bcftools call -mv` 的位点输出 | **BUG** | 仅输出变异位点，纯合参考 `0/0` 缺失（T06 验收发现） | P0-2 |
| 2g | VCF 是否带链偏倚证据 | **BUG** | 未注解 `FORMAT/SP`，下游指纹引擎的链偏倚过滤从未生效 | P1-4 |
| 3a | 8 并发下 400 GB `/scratch` 的磁盘峰值 | **RISK** | 8 个最大样本并发时需 219–352 GB（临时空间取 0–1 倍 FASTQ），官方最坏口径为 10 倍 | P1-5 |
| 3b | `parallel --resume-failed` 在 Spot 中断后的行为 | **RISK** | 中断后重跑本身是安全的；但清单一旦变化会按序号错位，跳过错误的样本 | P1-6 |
| 3c | 聚合脚本遇到缺失/失败样本 | **BUG** | 未完成的样本会被并入矩阵；一个样本都没完成时仍以退出码 0 结束 | P1-8 |
| 3d | Spot 中断时的数据与成本保护 | **BUG** | 结果只在全部样本结束后上传；Spot 默认中断行为是终止实例 | P0-3 |

---

## 2. P0（上云前必须修复）

### P0-1 参考基因组下载地址返回 404，环境搭建会立即中止

- **位置**：`scripts/cloud/00_setup_aws_tomato_env.sh` 第 30 行
- **现象**：脚本请求 `.../ITAG4.0_release/ITAG4.0_cds.fasta`（小写 `cds`）；SGN 目录中的实际文件名是 **`ITAG4.0_CDS.fasta`**（大写）。请求原地址返回 `HTTP 404`。
- **证据**：通过两条相互独立的网络路径读取 `https://solgenomics.net/ftp/tomato_genome/annotation/ITAG4.0_release/` 目录，均只列出 `ITAG4.0_CDS.fasta`（35 MB）、`ITAG4.0_cDNA.fasta`（44 MB）、`ITAG4.0_proteins.fasta`、`ITAG4.0_gene_models.gff` 等，不存在小写文件名的文件。
- **影响**：`set -euo pipefail` 下 `curl -fL` 失败，脚本在“[2/4]”处退出，三个 Salmon 索引和 minimap2 索引都不会建立，后续两个脚本无法运行。
- **修复**：补丁 `00_setup_aws_tomato_env.sh.patch` 改用正确文件名（本地文件名保持 `ITAG4.0_cds.fasta` 不变，下游脚本无需改动），并固定 SHA256。

### P0-2 `bcftools call -mv` 不输出纯合参考位点（T06 验收发现）

- **位置**：`scripts/cloud/01_run_sample_worker.sh` 第 144–145 行
- **现象**：`-v` 表示只输出变异位点。若某品种在某个多态位点为 `0/0`，该位点不会出现在它的 VCF 中。
- **影响**：`scripts/sandbox/rna_snp/vcf_fingerprint.py` 的覆盖率过滤（`cover >= 0.6`）会把这些位点当作缺失丢弃，而它们恰恰是区分品种的诊断位点（详见 `tasks/verified/T06_norm_v2_and_snp_verified.md` 第 2 节）。
- **修复**：补丁 `01_run_sample_worker.sh.patch` 为每个样本额外输出一份保留纯合参考块的 gVCF（`bcftools call -m -g 10`），文件名为 `<GSM>_coding_snps.g.vcf.gz`。总控提出的另一方案是先汇总队列级候选位点再做定向 calling，该方案需要保留全部 BAM，与当前“单样本处理完即删除中间文件”的设计冲突，因此补丁采用 gVCF。**T07b 计划修复同一问题，请总控确定采用哪一种，避免重复修改。**

### P0-3 结果只在收尾时上传，Spot 默认中断会丢失全部产物

- **位置**：`scripts/cloud/02_run_pilot_batch.sh` 第 129–132 行；`README_AWS_RUNBOOK.md` 第 3 节
- **现象**：`aws s3 sync` 只在全部样本结束、聚合完成之后执行一次。Runbook 没有要求设置 Spot 中断行为。
- **证据**：AWS 文档写明 Spot 实例被中断时默认行为是 **terminate**（“The default behavior is that Amazon EC2 terminates Spot Instances when they are interrupted”）；只有把中断行为设为 `stop`（要求请求类型为 `persistent`）时 EBS 卷才会保留。
- **影响**：全量阶段预计运行 3–7 小时，一旦被回收，`/scratch/out` 中已完成样本的全部结果随实例销毁，已花的计算费用作废，需要从头重跑。
- **修复**：
  - 补丁 `02_run_pilot_batch.sh.patch`：指定 `--s3-dest` 时启动后台循环，默认每 600 秒增量同步一次（`--sync-every` 可调，`0` 为关闭）。
  - 补丁 `README_AWS_RUNBOOK.md.patch`：新增“启动前的三项设置”——中断行为设为 `stop`、数据卷不随实例删除、为实例配置 S3 写权限。

---

## 3. P1（建议在 Stage 0 冒烟前修复）

### P1-1 下载没有重试和校验，残缺文件会被当作已完成

- **位置**：`00_setup_aws_tomato_env.sh` 第 29–45、49–51 行
- **现象**：下载只用 `curl -fL`，没有 `--retry`，随后以 `if [ ! -f ... ]` 判断是否已下载。连接中断留下的残缺文件在下次运行时会被直接复用；Salmon 索引目录也是只判断是否存在。
- **影响**：用截断的参考文件建索引不会报错，但会得到错误的定量和 SNP 结果，且难以察觉。
- **修复**：补丁新增 `fetch` 函数：重试 5 次 → 下载到临时文件 → 校验记录数和碱基数（CDS 另校验 SHA256）→ 通过后才改成正式文件名；索引先建到临时目录再改名。同时在 `REF_DIR` 写出 `REFERENCE_SHA256SUMS.txt` 供事后核对。

### P1-2 micromamba 安装位置与运行用户不匹配，环境落在 8 GB 根卷上

- **位置**：`00_setup_aws_tomato_env.sh` 第 13–19 行
- **现象**：micromamba 被解压到 `/usr/local/bin`。Ubuntu AMI 的默认用户 `ubuntu` 对该目录没有写权限，除非用 `sudo` 运行整个脚本（Runbook 未说明）。另外 conda 环境默认建在 `$HOME/micromamba`，位于默认 8 GB 的根卷上。
- **说明**：此项依据 Ubuntu AMI 的默认配置推断，**未在 EC2 上实测**。
- **修复**：补丁改为优先安装到用户可写的 `~/.local/bin`，并设置 `MAMBA_ROOT_PREFIX=/scratch/micromamba`，建好环境后清理包缓存。

### P1-3 叶绿体整条基因组与 rRNA 进入 Salmon 索引后对核基因定量的影响

- **位置**：`00_setup_aws_tomato_env.sh` 第 47–51 行；`01_run_sample_worker.sh` 第 104–107 行
- **核查结论（针对任务单的重点问题）**：
  - **有效长度**：155 kb 的序列作为单个转录本，其有效长度约为“长度 − 平均片段长”，计算本身没有异常，不会报错。
  - **核基因 TPM 的分母**：TPM 是样本内全部转录本读段数的占比。叶绿体 reads 在 poly(A) 文库中接近 0%，在去 rRNA 文库中可达约 50%，同一核基因在两类样本间的 TPM 会因此相差一个整体比例，这个差异来自建库方式而非生物学。
  - **偏倚模型**：Salmon 文档说明序列偏倚模型默认从 **100 万条已比对的 reads** 中学习。细胞器 reads 占比很高时，模型主要由这些序列决定，对核基因的校正可能失准。这是依据文档的推断，**没有做过对照实验**。
  - **文库类型**：`-l A` 依据最初若干 reads 的比对方向推断，细胞器 reads 无链特异性，可能把有链特异性的文库判为无链。
- **修复**：补丁新增两个索引（仅核基因 CDS、仅细胞器），worker 默认 `QUANT_MODE=split`：核基因 TPM 来自仅含 CDS 的索引（带偏倚校正），叶绿体与 rRNA 读段由另一个小索引统计。原来的复合索引方式保留为 `QUANT_MODE=composite`。代价是每个样本多运行一次 Salmon。**建议在冒烟阶段两种模式各跑一次，比较核基因 TPM 是否一致。**

### P1-4 VCF 缺少链偏倚字段，下游过滤从未生效

- **位置**：`01_run_sample_worker.sh` 第 144 行
- **现象**：`bcftools mpileup` 只注解了 `FORMAT/AD,FORMAT/DP`。`vcf_fingerprint.py` 第 190–196 行的逻辑是“仅当记录中存在 `SP` 字段时”才执行链偏倚过滤（阈值 60）。
- **影响**：使用当前脚本产出的 VCF 时，`rejected_strand_bias` 恒为 0，任务单要求的“排除极端链偏倚”实际上没有执行。
- **修复**：补丁在 mpileup 中增加 `-a FORMAT/SP,FORMAT/ADF,FORMAT/ADR,INFO/AD,INFO/DP`，这些字段不增加运行成本。

### P1-5 磁盘峰值与 8 并发不匹配

- **位置**：`README_AWS_RUNBOOK.md` 第 1 节（400 GB）；`02_run_pilot_batch.sh` 第 76–81 行
- **依据**：NCBI 文档说明 `fasterq-dump` 的临时目录最坏可达“最终输出文件大小的 10 倍”。按清单统计（272 个 GSM，SRA 合计 538.1 GB，FASTQ 合计 826.6 GB），8 个最大样本同时运行时的占用如下：

| 单样本临时空间 | 8 个最大样本并发占用 | 占 400 GB 的比例 |
|---|---:|---:|
| 0 倍 FASTQ | 219 GB | 55% |
| 1 倍 FASTQ | 352 GB | 88% |
| 2 倍 FASTQ | 485 GB | 121% |
| 10 倍 FASTQ（官方最坏值） | 1549 GB | 387% |

- 最大的两个样本（`GSM4887079`、`GSM4887078`，各含 3 个 Run）在 1 倍口径下分别需要约 88 GB 和 84 GB。脚本按研究名排序调度，这两个样本属于同一研究，会同时启动。
- **影响**：磁盘写满时 `fasterq-dump` 会失败（官方说明：“If you do not have enough space ... the tool will fail”），该样本失败并占用一次重跑。
- **修复**：补丁把估算占用 ≥ 15 GB 的 33 个样本放入单独队列，以 3 个 worker 处理（`--jobs-big`、`--big-gb` 可调），其余样本维持 8 并发；Runbook 建议数据卷改为 1000 GB（gp3 按 \$0.08/GB-月计费，多出的 600 GB 运行 7 小时约 \$0.5）。

### P1-6 `--resume-failed` 在清单变化后会跳过错误的样本

- **位置**：`02_run_pilot_batch.sh` 第 80–81 行
- **证据**：GNU parallel 手册说明 `--resume-failed` 只依据任务序号判断哪些任务已成功，并要求“the input, the command, and --joblog all have to remain unchanged”。
- **影响**：任务队列每次都从清单重新生成并排序。清单中 12 条 `UNRESOLVED` 记录一旦被补全，后续任务的序号会整体后移，旧 joblog 中记录的“已成功”会对应到别的样本，这些样本被跳过且没有 `.DONE` 标记。
- **修复**：补丁让 joblog 文件名包含清单内容的校验值，清单变化时自动使用新的 joblog。样本级的幂等仍由 `.DONE` 保证。

### P1-7 有样本失败时，聚合和上传不会执行

- **位置**：`02_run_pilot_batch.sh` 第 13、80–81 行
- **现象**：脚本开启了 `set -e`。GNU parallel 在任一任务失败时以非零状态退出（此为该工具的通用行为，本次未能抓取手册中 EXIT STATUS 一节的原文），脚本随即中止，后面的聚合和 S3 上传都不会运行。
- **影响**：只要有一个样本反复失败（例如某条 SRA 文件损坏），其余已完成样本的结果就无法汇总和回传。`parallel` 也没有设置 `--timeout`，卡住的任务会一直占用 worker。
- **修复**：补丁记录 parallel 的失败状态后继续执行聚合与上传，最后以非零状态退出并提示重跑；同时增加 `--timeout 8h`，worker 中的 `prefetch` 回退限制为 3 小时。

### P1-8 聚合脚本会把未完成的样本并入矩阵

- **位置**：`02_run_pilot_batch.sh` 第 94–98、126 行
- **复现**（对脚本中原始的聚合代码段，在伪造的输出目录上运行）：
  - 目录中放入一个已完成样本和一个“在 SNP 提取步骤中断”的样本（有 `quant.sf` 和 QC 文件，没有 `.DONE`）→ 两个样本都被合并。
  - 目录中没有任何样本 → 输出 `Merged 0 samples`，退出码为 0，脚本随后打印 `[ALL DONE]`。
- **影响**：表达矩阵与 VCF 的样本集合可能不一致；全部失败时也会显示成功。
- **修复**：补丁只合并带 `.DONE` 的样本，检查各样本的转录本列表一致，零样本时返回非零，并写出 `tomato_<stage>_missing_samples.txt` 列出未完成样本。

### P1-9 被终止的 worker 不会清理中间目录

- **位置**：`01_run_sample_worker.sh` 第 36–39 行
- **复现**：在本机运行 `bash -c 'trap "…" EXIT; sleep 30'` 后发送 SIGTERM 或 SIGKILL，EXIT trap 均**没有执行**。
- **影响**：Spot 回收或人工终止时，`/scratch/work/<GSM>_<pid>` 下数十 GB 的 `.sra`/`.fastq` 残留在数据卷上。若按 P0-3 的建议把中断行为设为 `stop`，实例重启后这些残留会持续占用空间。
- **修复**：补丁增加 `trap 'cleanup; exit 143' TERM INT HUP`，并在启动新一批任务前（确认没有其他 worker 在运行时）清理残留目录。

---

## 4. P2（优化项）

| # | 问题 | 位置 | 说明与建议 |
|---|---|---|---|
| P2-1 | 未加引号的 heredoc | `01` 第 149–195 行 | 当前代码可以正确运行，但 shell 会展开 Python 代码中的 `$变量` 和反引号（已复现）。补丁改为 `<<'PY'` 并通过参数传值。 |
| P2-2 | “5M reads”的单位与不足 5M 的样本 | `01` 第 80–81 行 | `seqtk sample` 的目标数对双端数据是**片段数**（即 1000 万条 reads），单端数据是 500 万条，两类样本深度相差一倍。清单中有 16 个 GSM 总 reads 不足 5M，`seqtk` 不给任何提示（已读源码并实测）。补丁在 QC 文件中记录 `subsampling_target_reached`。 |
| P2-3 | rRNA 参考与注释不符 | `00` 第 40–45 行 | 注释写的是“18S/5.8S/25S rDNA 单元”，实际取到的是两条独立记录：`X51576.1`（17S rRNA 基因，1,800 bp）与 `X13557.1`（25S rRNA 基因，3,381 bp）。其中不含 5.8S 和 5S，`rrna_read_frac` 是下限估计。 |
| P2-4 | 协议判定阈值未经校验 | `01` 第 174 行 | “叶绿体或 rRNA 占比 ≥ 5%”为经验阈值，建议在冒烟阶段用建库方式已知的样本核对。 |
| P2-5 | 14 条 CDS 短于 31 bp | — | Salmon 索引 `k=31`，短于 k 的转录本无法被索引（最短的一条只有 6 bp），这些基因的 TPM 恒为 0。影响很小，建议在报告中说明。 |
| P2-6 | 用 CDS 而不是 cDNA 做 SNP 比对 | `01` 第 110–112、144 行 | 跨越 CDS 与 UTR 边界的 reads 会被软剪切，剪切部分不进入 pileup，不会造成假变异；代价是 UTR 来源的 reads 无法利用。若需要更多可分型位点，可改用 `ITAG4.0_cDNA.fasta` 比对，并把 calling 限制在 CDS 区域。 |
| P2-7 | 混合布局样本的单端 reads 被静默丢弃 | `01` 第 62–69 行 | 当前清单中每个 GSM 的布局都是单一的（169 个双端、103 个单端），暂不触发。补丁在遇到这种情况时输出警告。 |
| P2-8 | 冒烟样本的选取与注释不一致 | `02` 第 60–67 行 | 注释写“另 2 个研究各取若干”，实际选出的是 3 个研究各 2 个。补丁已更正注释。 |
| P2-9 | 15 个转录本 ID 多一段后缀 | — | 形如 `Solyc01g008710.5.1.1`，比常规的 `Solyc…g….1.1` 多一段。T07a 做基因 ID 归一化时若按“去掉末尾两段”处理会出错，建议按基因号匹配。 |
| P2-10 | 错误输出全部被丢弃 | `01` 多处 `>/dev/null 2>&1` | 样本失败后没有任何日志可查。补丁把各步骤的输出写入 `<GSM>/logs/`。 |

---

## 5. 已核实为正确、无需修改的部分

| 项目 | 依据 |
|---|---|
| 多 Run 样本先拼接再抽稀 | 代码路径；清单中 29 个 GSM 含 2–8 个 Run |
| `seqtk sample` reads 不足时的行为 | 源码 `stk_sample` 为流式蓄水池抽样；本机编译后实测：请求 5,000,000 条、文件仅 1,000 条时，退出码 0、无警告、输出 1,000 条、无重复 |
| 同一种子下 R1/R2 配对保持 | 实测 R1 与 R2 选中的 read 名称及顺序完全一致 |
| `--split-3` 的 orphan 处理 | NCBI 文档：“Unmated reads are placed in *.fastq”；脚本只读取 `_1`/`_2` |
| heredoc 中的 `$(date +%s)` | 复现实验：`wall_seconds` 与预设的时间差一致 |
| 任务队列生成 | 在真实清单上运行脚本中的代码段：全量 272 行，冒烟 12 个样本（含 6 个 `GSE206365`），各字段不含空格或引号 |
| `.DONE` 幂等标记 | 标记在所有步骤完成后才写入，重跑时已完成的样本直接跳过 |
| 脚本中的敏感信息 | 四个脚本均不含密钥；读取公共数据桶使用 `--no-sign-request` |

---

## 6. 修复补丁

目录：`tasks/inbox/T05_redteam_audit/patches/`，均为 unified diff，在仓库根目录执行 `git apply -p1 <补丁文件>` 即可。

> Windows 上检出时，Git 可能把这些 `.patch` 文件的换行转成 CRLF，导致 `git apply` 报错。遇到这种情况请加上 `--ignore-whitespace` 参数，或在 WSL 中应用。

| 补丁文件 | 覆盖条目 | 规模 |
|---|---|---|
| `00_setup_aws_tomato_env.sh.patch` | P0-1、P1-1、P1-2、P1-3、P2-3 | 3 处改动 |
| `01_run_sample_worker.sh.patch` | P0-2、P1-3、P1-4、P1-9、P2-1、P2-2、P2-7、P2-10 | 8 处改动 |
| `02_run_pilot_batch.sh.patch` | P0-3、P1-5、P1-6、P1-7、P1-8、P1-9、P2-8 | 6 处改动 |
| `README_AWS_RUNBOOK.md.patch` | P0-3、P1-5、使用说明 | 2 处改动 |

**补丁的验证范围**

- 已完成：四个补丁均通过 `git apply --check`（可干净应用于审计基线）；三个 shell 脚本通过 `bash -n` 语法检查；`01` 与 `02` 中的 Python 代码段已在本机单独运行（`02` 的队列生成使用了真实清单，`01` 的 QC 代码段在 `split` 与 `composite` 两种模式下对同一组伪造数据给出了相同的比例；修正后的聚合代码段确认会排除未完成样本、在零样本时返回非零）。
- **未完成**：补丁没有在 EC2 上实际运行（无云预算）。其中涉及的工具行为——`salmon index` 对超短转录本的处理、`QUANT_MODE=split` 的耗时、gVCF 的文件大小——都需要在 Stage 0 冒烟阶段确认。建议先只应用 `00` 的补丁完成环境搭建并核对 `REFERENCE_SHA256SUMS.txt`，再应用 `01` 与 `02`。

---

## 7. 参考文件核实记录（2026-12-07）

| 文件 | 来源 | 实测属性 |
|---|---|---|
| `ITAG4.0_CDS.fasta` | `https://solgenomics.net/ftp/tomato_genome/annotation/ITAG4.0_release/ITAG4.0_CDS.fasta` | 36,274,531 字节；633,471 行；34,075 条序列；SHA256 `8ad9a0f858a940f78d0ff74eab11244a6718ab51d739bf6be1d53fb07ae23248`；长度最小 6 bp、中位 804 bp、最大 15,315 bp，合计 34.99 Mb；无非 ACGT 字符 |
| 叶绿体 `NC_007898.3` | NCBI `efetch`（脚本原地址可用） | 返回 1 条记录，标题为 `Solanum lycopersicum chloroplast, complete genome` |
| rRNA `X51576.1` + `X13557.1` | NCBI `efetch`（脚本原地址可用） | 返回 2 条记录：`Tomato 17S rRNA gene`（1,800 bp）、`Tomato 25S ribosomal RNA gene`（3,381 bp） |
| 备用：Ensembl Plants | `.../plants/current/fasta/solanum_lycopersicum_gca000188115v5cm/cds/Solanum_lycopersicum_gca000188115v5cm.SL4.0.cds.all.fa.gz` | 12,131,522 字节；33,553 条序列；ID 形如 `mRNA-Solyc04g011850.1.1` 且带描述文本。**不能直接替换**：需去掉 `mRNA-` 前缀，且比 SGN 文件少 522 条 |
| 备用：NCBI | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/188/115/GCA_000188115.5_SL4.0/` | 只有基因组序列 `GCA_000188115.5_SL4.0_genomic.fna.gz` 与 `md5checksums.txt`，**没有 CDS 或 RNA 文件**。`GCF_000188115.*` 系列的 RefSeq 组装最高只到 SL3.1，不含 SL4.0 |

说明：`ITAG4.0_CDS.fasta` 的 SHA256 是本次下载得到的值，用于固定本次审计使用的文件版本；SGN 若重新发布该文件，需要重新确认。

---

## 8. 本审计未能验证的事项

- 所有结论来自代码审阅、官方文档和本机小规模实验，**没有在 AWS 上运行过任何脚本**。实例规格、耗时与费用的估算均沿用原 Runbook。
- `fasterq-dump` 的实际临时空间占用没有实测，第 3 节 P1-5 给出的是一个范围；运行时可查看 `/scratch/work` 的实际峰值来校准。
- P1-3 中“偏倚模型会被细胞器 reads 主导”是依据 Salmon 文档的推断，需要对照实验确认。
- Salmon 对 14 条短于 31 bp 的转录本的处理方式（跳过还是报错）未实测。
- P1-2 关于默认用户权限的判断基于 Ubuntu AMI 的默认配置。

---

## 9. 给总控的验收提示

1. 本目录另附 `redteam_summary.json`，逐条列出问题编号、等级、位置与判定，便于机检。
2. P0-1 可在任意联网机器上复核：对原地址发送请求应得到 404，对更正后的地址应得到 36,274,531 字节的文件。
3. P1-8 与 P1-9 可在本机复现：把 `02` 中第 85–126 行的 Python 代码段保存后对一个空目录运行，应看到 `Merged 0 samples` 且退出码为 0。
4. 本审计没有改动 `scripts/cloud/` 下的任何原文件，也没有改动 `PROJECT_STATE.md`、`docs/`、`data/canonical/`、`tasks/outbox/`。
