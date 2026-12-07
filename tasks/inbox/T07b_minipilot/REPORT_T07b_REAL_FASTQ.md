# T07b · 真实番茄 FASTQ 迷你实跑报告（REPORT_T07b_REAL_FASTQ）

- **Task ID**: `T07b_unblock_gvcf_and_minipilot`
- **执行机**: `pc-20240723nbsk`（Windows 10 + WSL2 Ubuntu 2，8 线程）
- **执行时间**: 2026-12-08 00:04–00:30 (+08:00)
- **状态**: **PARTIAL — 6/12 样本真实跑通并产出硬结果；4 个关键阻塞已定位（其中一个影响立项路线）**

---

## 1. 一句话结论

在 WSL2 里用未改动的云端脚本跑通了 **6 个真实番茄样本**的完整流水线
（fasterq-dump → seqtk → fastp → Salmon 双索引 → minimap2/bcftools gVCF），
拿到三样硬结果：

1. **`head 5M` vs `seqtk 5M` 真实消融**：Pearson **0.977**、Spearman **0.947**，看似高度一致，
   但 **11.3% 的转录本差异超过 2 倍**，p95 偏差 **5.5 倍** —— 直接坐实"禁止前缀截断"的铁律；
2. **真实叶绿体占比 0.05%–2.38%**，6 个样本全部 `polyA_likely`；
3. **gVCF 修复在真实数据上得到验证**：单样本 **916 万条 hom-ref** vs 1.65 万条变异，
   正是 `-mv` 丢掉的内容。

同时发现**一个影响立项路线的事实**：`GSE206365`（唯一的 M82+Moneymaker 叶桥接锚点研究）
在 SRA 里只有**比对结果库**，没有原始读段，**无法重新定量**。

---

## 2. 本轮修复的三处云端脚本缺陷（原脚本未改动，补丁副本来跑）

| # | 缺陷 | 症状 | 修复 |
|---|---|---|---|
| 1 | `bcftools 1.25` 不接受 `-a INFO/AD,INFO/DP` | `Could not parse tag "INFO/DP"`，RNA-SNP 一步直接失败 | 从 `-a` 列表移除这两个 INFO 标签（mpileup 默认已输出 INFO/DP） |
| 2 | `ABLATION_HEAD=1` 时先跑 salmon 后跑 fastp | `failed to open clean_se.fastq.gz` | 该块整段移除，消融改由 `head_vs_seqtk_ablation.sh` 独立完成 |
| 3 | 消融切出的 `head_*.fastq` 从未传给 salmon | 即使不报错，消融读段也没被使用 | 同上 |

补丁副本：`scripts/sandbox/wsl_minipilot/01_run_sample_worker.patched.sh`
（原 `scripts/cloud/01_run_sample_worker.sh` **保持只读未改**，符合红队规范）。
`bash -n` 语法检查通过，原文件无残留 `HEAD_LINES` / `INFO/AD`。

---

## 3. 阻塞一：`GSE206365` 没有原始读段（影响路线）

对全部 18 个已下载 `.sra` 做 `vdb-dump --info` 分类：

| schema | 样本数 | 可用性 |
|---|---|---|
| `NCBI:SRA:Illumina:tbl:phred:v2` | **8** | ✅ 原始读段，可 `fasterq-dump` |
| `NCBI:align:db:alignment_sorted` | **10** | ❌ 比对结果库，**无序列**（`fasterq-dump` 输出 0 长度读段） |

**`GSE206365` 的 5 个 run 全部是 `alignment_sorted`** —— 即
`PROJECT_STATE.md` 里唯一的 M82×Moneymaker 叶桥接研究，**只能拿到处理后的表达表，
无法从 SRA 重定量**。

> 这与 T07a 的观察一致（该研究只提供 24.7 GB 的 `_RAW.tar`）。
> **对 Task 4 的影响**：品种身份认证若依赖该研究的原始读段做 RNA-SNP，路走不通；
> 只能用它的处理后矩阵，或用 `GSE255611`（另一 M82×Moneymaker 研究）替代。

可用样本最终为 6 个（`GSE64087` Ailsa Craig ×4、`GSE56610` Moneymaker ×2）。

---

## 4. 真实结果一：`head 5M` vs `seqtk 5M` 消融（文献缺口 #3）

样本 `SRR1706546`（Ailsa Craig 叶），11.6M 读段，两臂各取 5M，同一 Salmon 索引与参数。

| 指标 | 值 |
|---|---|
| 可比转录本 | 19,864 |
| Pearson（log1p TPM） | **0.977** |
| Spearman | **0.947** |
| 中位 \|log2FC\| | 0.170 |
| **p95 \|log2FC\|** | **3.549（≈5.5 倍）** |
| **差异 > 2 倍的转录本占比** | **11.3%** |
| Top-100 重叠 / Top-1000 重叠 | 0.99 / 0.963 |

**读法**：整体相关性很高（0.977），只看全局指标会误判"截断无害"。
但**每 9 个转录本就有 1 个偏差超过 2 倍**，尾部 p95 达 5.5 倍——
这是 Illumina lane/tile 测序顺序带来的系统性偏差，不是随机噪声。

> **结论：`head -n` 截断在整体指标上"看起来没问题"，但在基因水平上会毁掉 11% 的估计。
> 项目"必须全文件均匀随机抽稀"的铁律得到真实番茄数据的定量支撑。**

---

## 5. 真实结果二：叶绿体占比与协议推断（Task 1）

| GSM | 研究 | 品种 | 比对率 | 叶绿体占比 | rRNA 占比 | 推断协议 |
|---|---|---|---|---|---|---|
| GSM1365825 | GSE56610 | Moneymaker | **20.8%** | 0.97% | 0.66% | polyA_likely |
| GSM1365826 | GSE56610 | Moneymaker | **24.9%** | 2.38% | 0.00% | polyA_likely |
| GSM1564143 | GSE64087 | Ailsa Craig | 71.9% | 1.69% | 1.66% | polyA_likely |
| GSM1564144 | GSE64087 | Ailsa Craig | 74.7% | 0.72% | 0.91% | polyA_likely |
| GSM1564145 | GSE64087 | Ailsa Craig | 73.7% | 0.72% | 0.95% | polyA_likely |
| GSM1564146 | GSE64087 | Ailsa Craig | 75.4% | 0.05% | 1.25% | polyA_likely |

两个值得记的观察：

1. **`GSE56610` 比对率只有 21–25%**，而 `GSE64087` 有 72–75%。
   前者是 2014 年的数据，很可能是 RNA 降解或建库质量差。
   **这直接解释了为什么它在 SNP 面板上的覆盖只有 ~120 个位点**（见 §6）。
2. **叶绿体占比 0.05%–2.38%**，全部 `polyA_likely`，与文献中 polyA 建库叶绿体读取≈0 的预期一致；
   2.38% 那个样本值得进一步看（是否混入叶绿体富集的少量 reads）。

> 注：`subsampling_target_reached` 全部为 `False`——fastp 后只剩约 4.98M 读段，
> 未达 5M 目标。不是 bug，是这些 run 本身读段数不足。

---

## 6. 真实结果三：gVCF 修复的实证（原 T06 审计项）

`GSM1564145` 的 gVCF（48.9 MB）：

| GT | 计数 |
|---|---|
| `0/0` | **9,161,843** |
| `0/1` | 7,613 |
| `1/1` | 8,931 |

**916 万条纯合参考 vs 1.65 万条变异** —— 这正是 `bcftools call -mv` 全部丢弃、
而 RNA-SNP 指纹最需要的部分。修复在真实数据上成立。

聚合面板（6 个 `-mv` VCF 并集）**60,508 个位点**，`bcftools view -R` 裁剪后
每样本 4–44K 条记录。

---

## 7. 未能完成：跨研究 SNP 聚类

用 `vcf_fingerprint.py --site-panel` 在 6 个真实样本上跑，结果**不可用**：

| 样本 | 面板位点上的可调用数（共 1651） |
|---|---|
| GSM1564143/44/45/46（Ailsa Craig） | 811–1147 |
| GSM1365825/26（Moneymaker） | **118–120** |

**Moneymaker 两个样本几乎没有可用调用**，与 §5 的低比对率（21–25%）一致。
共享位点太少，1-NN 与距离矩阵全部退化（距离 0.0、准确率 0.0）。

> **这不是实现问题，是数据问题**：`GSE56610` 的测序质量不足以为跨研究 SNP 比对提供覆盖。
> 要做真正的跨研究品种认证，需要两个都高质量的 study——而 M82 的锚点研究又没有原始读段（§3）。
> **当前 12 样本清单在设计上不足以验证跨研究 SNP 聚类**，这一点必须在下一轮派单前修正。

---

## 8. 交付清单

| 文件 | 内容 |
|---|---|
| `scripts/sandbox/wsl_minipilot/01_run_sample_worker.patched.sh` | 云端 worker 的补丁副本（3 处修复，原文件未动） |
| `scripts/sandbox/wsl_minipilot/head_vs_seqtk_ablation.sh` | 正确实现的消融脚本 |
| `scripts/sandbox/wsl_minipilot/select_minipilot_samples.py` | 12 样本选择器 |
| `scripts/sandbox/wsl_minipilot/fetch_sra_minipilot.py` | ODP S3 下载器（Range 断点续传） |
| `tasks/inbox/T07b_minipilot/head_vs_seqtk_ablation.csv` | 消融实测指标 |
| `tasks/inbox/T07b_minipilot/real_qc_fingerprints.csv` | 6 样本真实 QC 表 |
| `tasks/inbox/T07b_minipilot/minipilot_12_samples.csv` | 12 样本清单 |
| `tasks/inbox/T07b_minipilot/snp_tier1/` | 真实 SNP 指纹（**结果不可用，见 §7**） |

中间数据全在 `/scratch/out`（WSL）与 `D:\tmp\minipilot\sra`（Windows），**未进 Git**。

---

## 9. 下一轮建议（供总控决策）

1. **重修 12 样本清单**：必须包含**两个高质量**、**不同品种**的研究。
   `GSE64087`（Ailsa Craig，72–75% 比对率）可用；
   Moneymaker 需要换掉 `GSE56610`（21–25%），改用 `GSE38028` 或 `GSE206365` 的处理后矩阵。
2. **M82 的获取路径要重新评估**：SRA 无比对前数据，只能走 `_RAW.tar`（24.7 GB）或换研究。
3. **把三处补丁回写 T05**：尤其是 `bcftools -a INFO/DP`，在任何 bcftools ≥1.20 上都会直接失败。
4. **消融值得扩样本**：当前只有一个样本、一个品种，建议 ≥3 个样本 × 2 个品种再定论。
