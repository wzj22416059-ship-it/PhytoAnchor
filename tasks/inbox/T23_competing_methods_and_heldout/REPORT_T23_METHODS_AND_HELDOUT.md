# T23 报告：竞争方法矩阵核验 + 公开 ZERO-LOOK 留出队列筛选

角色 pc-zcode ｜ 核验日期 2026-12-19 ｜ 任务开始时 `origin/main` = `0dc1d9d`；提交前 rebase 到 `8f7e525`（T22-M1、T24-M1），两者之间 wave-2 的逐 run 清单和 `docs/verified_papers.json` 都没有变化，`tomato_wave2_summary.json` 的变化见 3.1

## 0. 结论

1. **红线自证：零 FASTQ 下载、零表达矩阵查看。** 全程只访问文献与元数据登记接口；对数据文件链接只做了首字节的分段请求（HTTP 206），没有下载任何 FASTQ / SRA 对象，没有运行 Salmon 或任何定量，没有打开任何候选留出集的表达矩阵、series matrix 或补充表。
2. **引文**：25 篇 DOI（17 篇方法学 + 8 篇近三年植物论文）全部在当天经 Crossref 或 DataCite 实时解析成功，登记标题与声称标题相似度均为 1.0，无一已在 `docs/verified_papers.json`。E-AURC 的出处是 Geifman、Uziel、El-Yaniv 的 arXiv:1805.08206（PDF 第 4 页给出定义），不是 SelectiveNet。
3. **HELDOUT-PUB-TOM-01 首选 PRJNA1348326**：M82 × S. pennellii LA0716 的 F1 加双亲，果实三组织，双端 NovaSeq 6000。它与 PhytoAnchor 用的是同一对参考，双亲的 FASTA、CDS、GFF3 都有公开下载（BTI、Zenodo、NCBI）。
4. **HELDOUT-PUB-CROSS-01 首选 PRJDB14723**：水稻 Nipponbare × 93-11 正反交 F1，双端 HiSeq 4000。推荐面板 6 个文库、37.01 GB；“不少于 6 个文库”和“不超过 30 GB”两条同时满足的组合不存在，只取胚的 4 个文库是 23.75 GB。
5. **M2 外部基线**：建议 Salmon `--numBootstraps` 的 InfRV（必做，零安装）和 Terminus（建议做）。

## 1. 红线合规与写入范围

访问过的接口：Crossref、DataCite、Europe PMC、NCBI E-utilities 与 PMC 全文 XML、arXiv API、GitHub API、PyPI、CRAN、Bioconductor、anaconda.org、Zenodo API、ENA portal API、BTI 与 NCBI FTP 的目录列表。

番茄 F1 论文（PMC13832059）的全文只取了两处：数据可用性声明，以及含 g2gtools、LA0716 等关键词的方法原句。结果表、补充文件、任何逐基因数据都没有打开。标记了需要留到 M2 规则冻结之后再看。

写入范围只有 `tasks/inbox/T23_competing_methods_and_heldout/`（以及 `board/CHANNEL.jsonl`）。没有改 `docs/verified_papers.json`。中间产物（API 原始响应、PDF）都在被忽略的 `_work/` 里；`evidence/` 里是整理后的证据表。

## 2. 子任务 1：竞争方法核验

详见 `competing_methods_matrix.md`（人读）和 `competing_methods_matrix.tsv`（机读）。

### 2.1 引文核验与纠正

| 对象 | 核验后的引文 | DOI |
|---|---|---|
| EMASE | Raghupathy N 等, 2018, Bioinformatics | `10.1093/bioinformatics/bty078` |
| Terminus | Sarkar H 等, 2020, Bioinformatics | `10.1093/bioinformatics/btaa448` |
| Swish | Zhu A 等, 2019, Nucleic Acids Research | `10.1093/nar/gkz622` |
| sleuth | Pimentel H 等, 2017, Nature Methods | `10.1038/nmeth.4324` |
| MMSEQ | Turro E 等, 2011, Genome Biology | `10.1186/gb-2011-12-2-r13` |
| WASP | van de Geijn B 等, 2015, Nature Methods | `10.1038/nmeth.3582` |
| vg | Garrison E 等, 2018, Nature Biotechnology | `10.1038/nbt.4227` |
| rpvg | Sibbesen JA 等, 2023, Nature Methods | `10.1038/s41592-022-01731-9` |
| ASEP | Fan J 等, 2020, PLOS Genetics | `10.1371/journal.pgen.1008786` |
| MBASED | Mayba O 等, 2014, Genome Biology | `10.1186/s13059-014-0405-3` |
| 拒答规则 | Chow C, 1970, IEEE Trans. Inf. Theory | `10.1109/TIT.1970.1054406` |
| 深度选择性分类 | Geifman Y, El-Yaniv R, 2017, NeurIPS | `10.48550/arXiv.1705.08500` |
| SelectiveNet | Geifman Y, El-Yaniv R, 2019, ICML | `10.48550/arXiv.1901.09192` |
| **E-AURC** | Geifman Y, Uziel G, El-Yaniv R, arXiv:1805.08206（作者备注 ICLR 2019） | `10.48550/arXiv.1805.08206` |
| AURC 评测 | Jaeger PF 等, ICLR 2023 | `10.48550/arXiv.2211.15259` |
| Salmon | Patro R 等, 2017, Nature Methods | `10.1038/nmeth.4197` |

核验中纠正的地方（以登记为准）：

- E-AURC 由 arXiv:1805.08206 提出，原文第 4 页定义 “Excess-AURC (E-AURC) = AURC(κ) − AURC(κ*)”。SelectiveNet 的 PDF 里没有 “AURC” 一词；Jaeger 等 2023 只用 AURC。
- MMSEQ 的论文是 2011 年 Turro 等的 “Haplotype and isoform specific expression estimation using multi-mapping RNA-seq reads”。
- sleuth 论文标题是 “Differential analysis of RNA-seq incorporating quantification uncertainty”。
- rpvg 的仓库现在是 `jonassibbesen/rpvg`（`vgteam/rpvg` 返回 404）。
- Terminus 不在 CRAN 和 bioconda；PyPI 上的 `terminus` 是无关的 Debian 工具。
- fishpond 的仓库由 `mikelove/fishpond` 重定向到 `thelovelab/fishpond`。
- g2gtools 没有检索到方法论文，GitHub 上也没有声明许可证（PyPI 元数据写 MIT）。
- El-Yaniv 与 Wiener 2010（JMLR 11(53):1605–1641）没有 DOI，所以没有进 `proposed_papers.json`；引文已对 jmlr.org 第 11 卷目录核过。

两篇 ICLR 论文的会议归属只有 arXiv 作者字段作依据，OpenReview 在核验时返回 403，未能独立确认，已在 `proposed_papers.json` 的 `t23.venue` 字段注明。

### 2.2 代码仓库、许可证、维护状态

| 工具 | 仓库 | 许可证 | 最新版本 | 最近推送 | Linux 安装 |
|---|---|---|---|---|---|
| EMASE | churchill-lab/emase | GPL-3.0 | v0.10.16（2017） | 2023-05-09 | MEDIUM |
| Terminus | COMBINE-lab/terminus | BSD-3-Clause | v0.1.0（2020） | 2022-08-11 | MEDIUM |
| Swish | thelovelab/fishpond | GPL-2 | Bioconductor 2.20.0 | 2026-11-30 | EASY |
| sleuth | pachterlab/sleuth | GPL-3.0 | v0.30.2（2025-05） | 2025-05-28 | EASY |
| MMSEQ | eturro/mmseq | GPL-2.0 | 无发版 | 2024-03-14 | HARD |
| WASP | bmvdgeijn/WASP | Apache-2.0 | v0.3.4（2019） | 2021-04-23 | MEDIUM |
| vg | vgteam/vg | MIT（conda 元数据） | v1.79.0（2026-12-01） | 2026-12-17 | MEDIUM |
| rpvg | jonassibbesen/rpvg | MIT | v1.0（2023） | 2025-09-06 | HARD |
| ASEP | Jiaxin-Fan/ASEP | 未声明 | 无发版 | 2023-09-12 | MEDIUM |
| MBASED | Bioconductor | Artistic-2.0 | 1.48.0 | UNVERIFIED | EASY |
| g2gtools | churchill-lab/g2gtools | GitHub 未声明 | PyPI 0.2.7 | 2025-04-01 | EASY–MEDIUM |
| Salmon | COMBINE-lab/salmon | BSD-3-Clause | v2.13.0（2026-12-09） | 2026-12-14 | EASY |

### 2.3 与 PhytoAnchor 的位置关系

12 个工具没有一个同时做 PhytoAnchor 的三件事。在“reads 分不清给哪个旁系同源”这一步，EMASE、MMSEQ、rpvg、Terminus 都做得更早，PhytoAnchor 不宜主张定量算法上的新颖性。把多套注释并进一个索引（大麦 pan-RTD、小麦 pan-transcriptome、rpvg）解决的是“放进同一张表”，没有一个工具把“两套注释对不上”当成要打分的对象，也没有一个输出逐基因的风险分（只有 Salmon 的 InfRV 可以直接当风险分用）。PhytoAnchor 可以清楚占住的位置是：在双亲泛转录组索引上，把可比性打分和 Risk–Coverage 拒答连起来。

### 2.4 近三年植物泛转录组 / 高分化基因组定量论文

均不在 `docs/verified_papers.json`。除 Zhao 2026 已在 LIT01 的提议清单中外，其余 7 篇与 LIT01 不重复。

| DOI | 一作、年份、期刊 | 和 PhytoAnchor 的关系 |
|---|---|---|
| `10.1186/s12915-024-01853-w` | Coombes B, 2024, BMC Biology | 六倍体小麦渐渗片段导致参考偏差；把 10 个基因组的基因模型并成泛转录组来降低偏差。与番茄 IL 的处境同类，但只做“扩充参考”，没有逐文库可比性评分和拒答。 |
| `10.1093/plcell/koae039` | Zhong Y, 2024, The Plant Cell | 11 个水稻品种的泛转录组（Iso-Seq + RNA-seq），用于低温下可变剪接的生物学分析。资源型工作，不处理歧义与拒答。 |
| `10.1038/s41588-024-02069-y` | Guo W, 2025, Nature Genetics | 20 个大麦基因型的泛转录组：基因型特异参考转录本集合成 pan-RTD，转录本分 core / shell / cloud。思路最接近“双亲泛转录组”，但没有可比性评分和拒答。 |
| `10.1186/s13059-026-04279-5` | Zhao J, 2026, Genome Biology（LIT01 已提议） | 番茄栽培种 × 三个野生种的 F1 等位特异表达；为 LA0716、LA2133 做了 HiFi 组装，用 g2gtools 建伪基因组。应用领域上最近的一篇，也是 TOM-01 候选的伴随论文。 |
| `10.1093/plphys/kiae078` | Shi TL, 2024, Plant Physiology | 毛白杨 × 腺柳 F1 “84K” 双亲的单倍型 T2T 基因组；用机器学习从基因组特征预测等位特异表达。也用了机器学习，但预测的是生物学结果，不是文库可比性。 |
| `10.1101/gr.279143.124` | Chandra G, 2024, Genome Research | 比对层面的单倍型感知（重组惩罚）。非植物数据。 |
| `10.1038/s41467-025-64046-1` | White B, 2025, Nature Communications | 小麦泛基因组的从头注释与泛转录本组；品种特异基因和亚基因组同源基因表达偏倚。直接说明“注释不对称”在植物里是现实问题。 |
| `10.1101/gr.280989.125` | Vaddadi K, 2026, Genome Research | 先做基因型填充再建个体化二倍体参考，降低参考偏差（DNA 测序、变异检出）。概念上与 Two-Pass-b 同向。 |

### 2.5 M2 外部基线建议

1. **Salmon `--numBootstraps` → InfRV（EASY，建议必做）**：在同一个双亲索引上，只拿 InfRV 当风险分画 Risk–Coverage 曲线。它回答“三轴可比性比单一的推断不确定性多带来了什么”。
2. **Terminus（MEDIUM，建议做）**：在同一份 Salmon 输出上合并歧义转录本，看拒答和合并哪个更划算。
3. 可选 MBASED（EASY），只作 F1 留出集上 ASE 检验的对照。

## 3. 子任务 2：留出队列筛选（仅元数据）

### 3.1 il_bil 子集去重

`data/manifests/tomato_wave2_trichome_pericarp_il_srr_resolved.csv` 中 `wave2_category = il_bil` 的部分：7 个研究、268 行 run、118 个 GSM（110 个已解析）、`sra_gb_est` 合计 40.80 GB。

| BioProject | GSE | run 行 | GSM | 已解析 | 布局 | GB | 组织 | 系 |
|---|---|---|---|---|---|---|---|---|
| PRJNA635884 | GSE151451 | 40 | 40 | 40 | SINGLE | 3.60 | fruit | BIL + IL3-4、IL4-3、IL7-4-1、IL9-3 |
| PRJNA343803 | GSE87162 | 190 | 40 | 40 | SINGLE | 13.16 | root | 31 个 IL 系 |
| PRJNA1028566 | GSE245472 | 12 | 12 | 12 | PAIRED | 15.72 | root | IL6-2、IL6-3 |
| PRJNA131793 | GSE23562 | 9 | 9 | 9 | SINGLE | 1.73 | whole_plant/seedling | 9 个 IL 系 |
| （未解析） | GSE338566 | 8 | 8 | 0 | — | 0 | leaf | IL6-4 |
| PRJNA527463 | GSE128409 | 6 | 6 | 6 | PAIRED 3 / SINGLE 3 | 6.03 | leaf | IL2-6、IL3-2 |
| PRJNA381072 | GSE97206 | 3 | 3 | 3 | SINGLE | 0.55 | whole_plant/seedling | IL1-1、IL2-5、IL8-3 |

完整行在 `evidence/il_bil_wave2_tally.tsv`。DAT01 线索里的两个“F1”项目（PRJNA131793、PRJNA381072）都在这张表里，所以不能当新留出。

提交前的上游提交 `8f7e525`（T24-M1）在 `tomato_wave2_summary.json` 里把 GSE151451 的 40 个 GSM 记为“外部重复验证集”，不再计入 wave-2 训练（`eligible_resolved_gsms_by_category` 里 il_bil 为 70）。逐 run 的 CSV 没有随之改动，上表仍是 CSV 中 il_bil 子集的全量。GSE151451 属于项目已经使用的数据，同样不能当新留出。

### 3.2 HELDOUT-PUB-TOM-01 候选

| 候选 | 项目 | 设计 | 规模 | 结论 |
|---|---|---|---|---|
| TOM-01-A | PRJNA1348326（SRP636963） | M82 × LA0716 的 F1 + 双亲 | 33 个 BioSample / 99 个 run；全项目 91 / 273 | **推荐** |
| TOM-01-A2 | 同上 | TA209 × LA2133、NC EBR-1 × LA2093（含反交） | 58 个 BioSample / 174 个 run | 可选（第二、第三档分化距离） |
| TOM-01-B | PRJNA131793 / GSE23562 | F1（2）+ F2（3）幼苗 | 5 个 run，SINGLE，2012 | 排除：单端，且已在 il_bil 子集 |
| TOM-01-C | PRJNA381072 / GSE97206 | F1 叶 / 花 / 花粉 | 12 个 BioSample / 28 个 run，SINGLE | 排除：实验标题写明是 sRNA-seq，且已在 il_bil 子集 |

TOM-01-A 的要点（ENA 与 NCBI 当天返回）：

- 273 个 run 全部是 PAIRED、RNA-Seq、NovaSeq 6000，首次公开 2026-06-06，FASTQ 合计 1500.5 GB（ENA `sra_bytes` 为空）。
- 基因型写在 SRA 实验标题里（如 `M82_Pericarp_MG_rep2`），BioSample 属性里没有；每个 BioSample 下有 3 个 run，标题编号 rep1–rep4。
- M82、LA0716、F1 各 11 个 BioSample：果冻（Br / MG / Ripe）、果皮与胎座（21 dpa、Br、MG / Ripe 等）。单 run 大小：M82 2.8–9.4 GB，LA0716 1.2–8.6 GB，F1 6.0–11.2 GB。
- 伴随论文是 Zhao J 等 2026（`10.1186/s13059-026-04279-5`），其数据可用性声明写明 RNA-seq 为 PRJNA1348326、HiFi 与基因组为 PRJNA807529。
- 与现有清单没有重叠：`data/manifests/*.csv` 和 `docs/` 里都搜不到 PRJNA1348326。

双亲参考的公开链接（状态为分段请求的首字节结果）：

| 文件 | 链接 | 状态 / 字节 |
|---|---|---|
| M82 基因组 | `https://ted.bti.cornell.edu/ftp/tomato_genome/M82/M82.fa.gz` | 206 / 225,374,610 |
| M82 CDS | `https://ted.bti.cornell.edu/ftp/tomato_genome/M82/M82.cds.fa.gz` | 206 / 12,269,827 |
| M82 GFF3 | `https://ted.bti.cornell.edu/ftp/tomato_genome/M82/M82.gff3.gz` | 206 / 4,425,036 |
| LA0716 基因组 | `https://ted.bti.cornell.edu/ftp/tomato_genome/Pennellii_LA0716/Pennellii_LA0716_genome.fa.gz` | 206 / 270,592,277 |
| LA0716 CDS | `https://ted.bti.cornell.edu/ftp/tomato_genome/Pennellii_LA0716/Pennellii_LA0716_CDS.fa.gz` | 206 / 12,436,251 |
| LA0716 GFF3 | `https://ted.bti.cornell.edu/ftp/tomato_genome/Pennellii_LA0716/Pennellii_LA0716.gff3.gz` | 206 / 4,141,893 |
| 备份（Zenodo） | `https://zenodo.org/api/records/24970753/files/M82.fa.gz/content`、`M82.gff3.gz`、`Pennellii.fa.gz`、`Pennellii.gff3.gz`（概念 DOI `10.5281/zenodo.22143443`） | 均为 206；Zenodo 上没有单独的 CDS |
| NCBI 组装 | GCA_027704885.1（M82，Cornell，scaffold 级）；GCA_056248605.1（LA0716 HiFi，Cornell，染色体级，无 NCBI 注释） | 目录列表 200 |

建议的 TOM-01 面板是 12 个 BioSample：果皮 Br / MG / Ripe 加胎座 MG，各取 M82、LA0716、F1。每个 BioSample 取最大的一个 run 时是 91.05 GB，三个 run 全取是 222.13 GB。清单在 `recommended_tomato_f1_panel.csv`（附加文件）。

### 3.3 HELDOUT-PUB-CROSS-01 候选

| 候选 | 项目 | 物种与设计 | 规模 | 结论 |
|---|---|---|---|---|
| CROSS-01-A | PRJDB14723（DRP011664） | 水稻 NIP × 9311 正反交 F1，另有 NIP × KAS | 32 个双端 HiSeq 4000 文库，286.8 GB | **推荐** |
| CROSS-01-B | PRJNA914316 / GSE221446 | 拟南芥 Col × C24，亲本各 3 加 F1 6 | 12 个双端 NovaSeq 文库，30.9 GB | 备选：C24 在 NCBI 只有 FASTA |
| CROSS-01-C | PRJNA923128（SRP417116） | 玉米 B73 × Mo17 的 F1 与 IBM 回交杂种 | 1152 个双端文库，3366.4 GB | 可选：样本名是编码，需查论文样本表 |
| CROSS-01-D | PRJNA1297979（SRP636993） | 玉米 B73 × Mo17 杂种胚 | 4 个双端 RNA-seq run | 可选：只有杂种 |
| CROSS-01-E | PRJNA168014 / GSE38480 | 水稻 93-11 × NPB 正反交加双亲 | SINGLE，2012 | 排除 |
| CROSS-01-F | PRJNA930042 / GSE224196 | 玉米 cis / trans 研究 | SINGLE，以 DAP-seq 为主 | 排除 |

CROSS-01-A 的要点：

- 32 个 BioSample，标题形如 `NIP-9311, 7dap embryo, rep 1`：NIP-9311、9311-NIP、NIP-KAS、KAS-NIP 四个杂交方向，各在 3 / 5 / 7 dap 胚乳和 7 dap 胚，每格 2 个文库。项目里没有亲本的 RNA-seq。
- 正反交的方向是按标题的命名惯例推断的，UNVERIFIED。所有样本的物种都登记成 “Oryza sativa Japonica Group”。
- 胚乳是 3 倍体（母本 : 父本 = 2 : 1），等位比例的预期和二倍体组织不同。
- ENA 的 `sra_bytes` 为空，大小取自 `fastq_bytes`。

双亲参考的公开链接（NCBI 目录列表均为 200，目录内的单个文件没有逐一做字节核验）：

| 亲本 | 组装 | 文件 |
|---|---|---|
| Nipponbare | GCF_034140825.1（AGIS1.0，BioSample 写 cultivar Nipponbare；contig N50 31.1 Mb；RefSeq 注释 2024-06） | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/034/140/825/GCF_034140825.1_ASM3414082v1/`：genomic.fna.gz、cds_from_genomic.fna.gz、genomic.gff.gz、protein.faa.gz、rna_from_genomic.fna.gz |
| 93-11 | GCA_000004655.2（ASM465v1；BIG 注释 2015-03；contig N50 23 kb，较碎） | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/004/655/GCA_000004655.2_ASM465v1/`：同样五个文件齐全 |
| 93-11（更连续） | GCA_052000235.1（isolate 9311，浙江大学，2025-08；contig N50 31.6 Mb） | 只有 genomic.fna.gz，没有注释 |
| Kasalath | GCA_055690895.1（NARO） | 只有 genomic.fna.gz |
| Col-0 | GCF_000001735.4（TAIR10.1） | 五个文件齐全 |
| C24 / Ler-0 / Cvi-0 | GCA_990133676.1 / GCA_965638225.1 / GCA_965638165.1 | 都只有 genomic.fna.gz |
| B73 / Mo17 | GCF_902167145.1（NAM-5.0）/ GCA_003185045.1（CAU-1.0） | 都齐全 |

拟南芥备选的问题就在这里：Col-0 有注释，C24、Ler-0、Cvi-0 在 NCBI 都没有 CDS 和 GFF，不满足“双亲都有 CDS”这一条。

### 3.4 推荐面板

`recommended_cross_species_manifest.csv`：水稻 NIP × 9311 正反交 F1，6 个文库，合计 37.01 GB。

| sample_id | SRR | 组织 | 大小（GB） |
|---|---|---|---|
| CROSS01-rice-NIP-9311-7dapembryo-rep1 | DRR424311 | 7 dap 胚 | 5.95 |
| CROSS01-rice-NIP-9311-7dapembryo-rep2 | DRR424312 | 7 dap 胚 | 5.71 |
| CROSS01-rice-9311-NIP-7dapembryo-rep1 | DRR424327 | 7 dap 胚 | 5.79 |
| CROSS01-rice-9311-7dapembryo-rep2 | DRR424328 | 7 dap 胚 | 6.29 |
| CROSS01-rice-NIP-9311-7dapendosperm-rep1 | DRR424309 | 7 dap 胚乳 | 6.76 |
| CROSS01-rice-9311-NIP-7dapendosperm-rep1 | DRR424325 | 7 dap 胚乳 | 6.50 |

口径：`sra_gb_est` 取 ENA `fastq_bytes`（压缩后的 FASTQ 字节数除以 10⁹），因为 ENA 对这批 run 没有给出 `sra_bytes`。预算硬性不超过 30 GB 时，可以退成只取胚的 4 个文库（23.75 GB），但那就少于 6 个文库。

## 4. UNVERIFIED 清单

| 事项 | 原因 |
|---|---|
| 两篇 ICLR 论文的会议归属（1805.08206、2211.15259） | 只有 arXiv 作者字段；OpenReview 403，OpenAlex 429 |
| PRJNA1348326 每个 BioSample 下 3 个 run 是技术重复还是未拆分的生物学重复 | 元数据只给了 rep1–rep4 的标题编号 |
| LA0716 这个编号 | BioSample 属性里只写了 S. pennellii；编号出自伴随论文 |
| PRJDB14723 正反交的方向 | 只能按标题命名惯例推断 |
| 多数工具在植物上是否用过 | 原文不是植物数据，植物应用没有逐一检索 |
| MBASED 的最近推送时间 | 没有查 Bioconductor 的 git 记录 |
| Terminus 发版是否附带预编译二进制 | 只确认了 v0.1.0 发版的存在 |
| 能力列里写“摘要未述及”的项 | 没有读方法全文 |
| NCBI 组装目录内单个文件的可下载性 | 只读了目录列表 |

## 5. 交付文件

| 文件 | 内容 |
|---|---|
| `REPORT_T23_METHODS_AND_HELDOUT.md` | 本报告 |
| `competing_methods_matrix.md`、`.tsv` | 引文、仓库、能力矩阵、M2 基线建议 |
| `proposed_papers.json` | 25 条，与 `docs/verified_papers.json` 同构，另带 `t23` 字段；其中 1 条与 LIT01 的提议重复 |
| `heldout_candidates.tsv` | 10 个候选的元数据、重叠情况与结论 |
| `recommended_cross_species_manifest.csv` | 推荐面板，列名按任务要求 |
| `recommended_tomato_f1_panel.csv` | 附加：TOM-01-A 的 12 个 BioSample |
| `evidence/` | DOI 核验记录、Europe PMC 摘要、仓库元数据、样本表、il_bil 去重表、各项检查记录 |
| `tools/` | 查询与生成脚本，只调用元数据接口 |

复现：`python -I -X utf8 tools/build_t23_tables.py` 和 `python -I -X utf8 tools/build_proposed_papers.py` 从 `evidence/` 重建表和 JSON。查询脚本（`t23_lookup.py`、`t23_ena_runs.py`、`t23_project_samples.py`、`t23_ncbi_assembly.py`、`t23_geo_search.py`、`t23_sra_discover.py`、`verify_dois.py`）各自只访问上文的登记接口。

## 6. 需要总控决定

1. **TOM-01-A 里双亲文库的归属**：M82 和 LA0716 的 22 个 BioSample 是留作留出，还是允许进入训练或校准。
2. **CROSS-01 面板大小**：6 个文库 37.01 GB，还是 4 个文库 23.75 GB。
3. **M2 基线**：是否采纳 Salmon InfRV（必做）和 Terminus（建议做）。
4. **`proposed_papers.json` 的并入**：25 条中 Zhao 2026 与 LIT01 重复，并入时需去重。
5. **ZERO-LOOK 的延续**：PRJNA1348326 有伴随论文，在 M2 规则冻结之前，这篇论文的结果表和补充文件、以及任何候选项目的 series matrix 都不应被打开。
