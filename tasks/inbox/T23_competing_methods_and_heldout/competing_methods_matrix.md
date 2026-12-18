# 竞争方法矩阵（T23 子任务 1）

核验时间 2026-12-19。每条引文的 DOI 都在当天经 Crossref 或 DataCite 实时解析（25 篇全部 `status=ok`，登记标题与声称标题相似度 1.0）；代码仓库经 GitHub API 读取许可证、最近推送和最新发版；打包情况查了 PyPI、CRAN、Bioconductor、bioconda。机器可读版见 `competing_methods_matrix.tsv`，证据见 `evidence/`（`doi_verification_*.json`、`epmc_enrichment.json`、`tool_repos.json`）。

阅读深度：除特别注明外只读了摘要（Europe PMC）。能力列中写“摘要未述及”的地方，是我没有读到方法全文，标为 UNVERIFIED，不是否定。

## 1. 准确引文

| 工具 / 主题 | 一作、年份、载体 | DOI | 代码仓库 | 许可证 | 最新版本 | 最近推送 |
|---|---|---|---|---|---|---|
| EMASE | Raghupathy N, 2018, Bioinformatics | `10.1093/bioinformatics/bty078` | github.com/churchill-lab/emase | GPL-3.0 | v0.10.16（2017-02-14；PyPI 0.10.16） | 2023-05-09 |
| Terminus | Sarkar H, 2020, Bioinformatics | `10.1093/bioinformatics/btaa448` | github.com/COMBINE-lab/terminus | BSD-3-Clause | v0.1.0（2020-04-08） | 2022-08-11 |
| Swish（fishpond） | Zhu A, 2019, Nucleic Acids Research | `10.1093/nar/gkz622` | github.com/thelovelab/fishpond（mikelove/fishpond 重定向） | GPL-2（Bioconductor） | Bioconductor 2.20.0；bioconda 2.16.0 | 2026-11-30 |
| sleuth | Pimentel H, 2017, Nature Methods | `10.1038/nmeth.4324` | github.com/pachterlab/sleuth | GPL-3.0 | v0.30.2（2025-05-28；bioconda 0.30.2） | 2025-05-28 |
| MMSEQ | Turro E, 2011, Genome Biology | `10.1186/gb-2011-12-2-r13` | github.com/eturro/mmseq | GPL-2.0 | 无正式发版（tag `latest`） | 2024-03-14 |
| WASP | van de Geijn B, 2015, Nature Methods | `10.1038/nmeth.3582` | github.com/bmvdgeijn/WASP | Apache-2.0 | v0.3.4（2019-04-30） | 2021-04-23 |
| vg（mpmap） | Garrison E, 2018, Nature Biotechnology | `10.1038/nbt.4227` | github.com/vgteam/vg | MIT（conda 元数据；GitHub 标为 NOASSERTION） | v1.79.0（2026-12-01）；bioconda 1.76.1 | 2026-12-17 |
| rpvg | Sibbesen JA, 2023, Nature Methods | `10.1038/s41592-022-01731-9` | github.com/jonassibbesen/rpvg | MIT | v1.0（2023-03-24） | 2025-09-06 |
| ASEP | Fan J, 2020, PLOS Genetics | `10.1371/journal.pgen.1008786` | github.com/Jiaxin-Fan/ASEP（原文数据声明给出） | 未声明 | 无发版 | 2023-09-12 |
| MBASED | Mayba O, 2014, Genome Biology | `10.1186/s13059-014-0405-3` | bioconductor.org/packages/MBASED | Artistic-2.0 | Bioconductor 1.48.0；bioconda 1.44.0 | UNVERIFIED（Bioconductor git） |
| g2gtools | 未检索到同行评议方法论文（UNVERIFIED）；应用见 Zhao J, 2026, Genome Biology | 应用论文 `10.1186/s13059-026-04279-5` | github.com/churchill-lab/g2gtools | GitHub 未声明；PyPI 标 MIT | PyPI 0.2.7 | 2025-04-01 |
| Salmon（`--numBootstraps` → InfRV） | Patro R, 2017, Nature Methods | `10.1038/nmeth.4197` | github.com/COMBINE-lab/salmon | BSD-3-Clause | v2.13.0（2026-12-09）；bioconda 2.13.0 | 2026-12-14 |

打包核查中排除的同名物：CRAN 没有 `terminus` 和 `sleuth`；PyPI 的 `terminus` 0.1.2 是一个改 Debian 网卡配置的工具，与本任务无关；bioconda 没有 emase、r-terminus、rpvg、wasp、asep、mmseq、g2gtools。

## 2. 选择性预测 / Risk–Coverage 核心文献

| 主题 | 引文 | DOI | 核验依据 |
|---|---|---|---|
| 拒答规则（reject option） | Chow C. 1970, "On optimum recognition error and reject tradeoff", IEEE Transactions on Information Theory | `10.1109/TIT.1970.1054406` | Crossref |
| 无噪声选择性分类的理论 | El-Yaniv R, Wiener Y. 2010, JMLR 11(53):1605–1641 | 无 DOI（JMLR 不登记） | jmlr.org/papers/v11/ 卷目录："(53):1605−1641, 2010"，摘要页 /papers/v11/el-yaniv10a.html；因无 DOI 未进 `proposed_papers.json` |
| 深度选择性分类（SSC） | Geifman Y, El-Yaniv R. 2017, "Selective Classification for Deep Neural Networks", NeurIPS | `10.48550/arXiv.1705.08500` | DataCite；标题见于 papers.nips.cc 2017 卷目录 |
| 集成拒答的网络 | Geifman Y, El-Yaniv R. 2019, "SelectiveNet: A Deep Neural Network with an Integrated Reject Option", ICML（PMLR v97） | `10.48550/arXiv.1901.09192` | DataCite；标题见于 proceedings.mlr.press/v97/ |
| **提出 E-AURC 的论文** | Geifman Y, Uziel G, El-Yaniv R. "Bias-Reduced Uncertainty Estimation for Deep Neural Classifiers", arXiv:1805.08206（作者备注 Accepted to ICLR 2019） | `10.48550/arXiv.1805.08206` | DataCite；PDF 第 4 页原文定义 |
| 以 AURC 为主评价量的失败检测评测 | Jaeger PF, Lüth CT, Klein L, Bungert TJ. "A Call to Reflect on Evaluation Practices for Failure Detection in Image Classification", ICLR 2023（arXiv journal_ref: oral） | `10.48550/arXiv.2211.15259` | DataCite；摘要与全文 |

E-AURC 的出处需要特别说明： arXiv:1805.08206 第 4 页写的是 “we define the Excess-AURC (E-AURC) as E-AURC(κ,f|Vₙ) = AURC(κ,f|Vₙ) − AURC(κ*,f|Vₙ) … E-AURC is a unitless measure in [0, 1]”。SelectiveNet（1901.09192）的 PDF 里没有 “AURC” 这个词；Jaeger 等 2023 把 AURC 作为主指标并归功于 Geifman 等 2019，但正文没有 E-AURC。两篇 ICLR 论文的会议归属只能由 arXiv 作者字段佐证：OpenReview 在核验时返回 403，OpenAlex 限流，未能独立确认。

## 3. 能力矩阵

列名按任务要求；`EASY|MEDIUM|HARD` 是在 Linux 上装到能跑的难度，含是否需要自备输入（VCF、二倍体转录组等）。

| tool | requires_per_line_wgs | handles_paralog_ambiguity | handles_annotation_asymmetry | outputs_abstention_or_risk_score | tested_in_plants | install | fair_baseline_role_for_PhytoAnchor |
|---|---|---|---|---|---|---|---|
| EMASE | 是：需品系 / 亲本变异构建二倍体转录组 | 是：层级 EM，先基因、后 isoform、最后等位 | 部分：品系特异转录本进入二倍体转录组；注释不对称摘要未述及 | 否 | UNVERIFIED | MEDIUM | 与 PhytoAnchor 信息量对等的 ASE 基线 |
| Terminus | 否 | 是：把分不开的转录本并成转录组 | 否：只在单一索引内工作 | 间接：合并即放弃转录本级结论，无逐基因风险分 | UNVERIFIED | MEDIUM | **推荐基线 2**：“以合并代替拒答”的消融 |
| Swish（fishpond） | 否（ASE 模式需杂合位点） | 部分：用推断重复，不重分配 reads | 否 | 否 | UNVERIFIED | EASY | 定量之后的统计检验基线 |
| sleuth | 否 | 否：依赖 kallisto 的 EM | 否 | 否 | UNVERIFIED | EASY | 只是差异表达下游对照 |
| MMSEQ | 否：可由 RNA-seq 重建亲本 isoform | 是：解卷积多 isoform / 单倍型 isoform 的比对 | 部分：建模单倍型特异 isoform | 否 | UNVERIFIED | HARD | 概念前身，引用而不实跑 |
| WASP | 是：需样本杂合位点 | 否：处理等位间比对偏差 | 否 | 间接：丢弃有偏差的 reads，无分值 | UNVERIFIED | MEDIUM | F1 留出上的等位比对偏差对照 |
| vg（mpmap） | 否：需群体变异集建图 | 部分：多路径比对，不显式区分旁系同源 | 部分：图里可放多套注释 | 否 | UNVERIFIED | MEDIUM | 有余力时的上限参照 |
| rpvg | 否：无需预知样本单倍型 | 是：泛转录组图上的单倍型感知定量 | 部分：泛转录组需含多套注释 | 软：路径后验概率 | UNVERIFIED | HARD | 文献上最接近的竞争方法 |
| ASEP | 否：只需 RNA-seq | 否 | 否 | 否 | UNVERIFIED | MEDIUM | IL 群体场景的群体 ASE 检验 |
| MBASED | 否：需逐位点等位计数 | 否 | 否 | 否 | UNVERIFIED | EASY | F1 留出上的 ASE 检验（可选） |
| g2gtools | 是：需 VCF | 否 | 部分：把一套注释投影到个体基因组 | 否 | 是（Zhao 2026 番茄 F1） | EASY–MEDIUM | 建参考的工具，可并入 Two-Pass-b 流程 |
| Salmon（InfRV） | 否 | 部分：EM 分摊 | 取决于索引（可用双亲泛转录组索引） | **是：逐转录本 InfRV** | 是（PhytoAnchor 自身的番茄流程） | EASY | **推荐基线 1**：零安装的 Risk–Coverage 拒答 |

## 4. 与 PhytoAnchor 的位置关系

PhytoAnchor 的三件事是 Two-Pass-b 定量、三轴可比性评分、Risk–Coverage 拒答。上表 12 个工具没有一个同时做这三件：

- **定量与旁系同源**：EMASE、MMSEQ、rpvg、Terminus 都在“reads 分不清该给谁”这一步做文章，而且都比 PhytoAnchor 早。PhytoAnchor 不应主张定量算法上的新颖性，可主张的是在双亲泛转录组索引上把这一步与可比性判断连起来。
- **注释不对称**：没有哪个工具把“两套注释对不上”当成要打分的对象。最接近的是把多套注释并进一个索引（大麦 pan-RTD、小麦 pan-transcriptome、rpvg），它们解决的是“放进同一张表”，不是“判断这个文库能不能并进来”。这是 PhytoAnchor 可以清楚占住的位置。
- **拒答**：只有 Salmon 的 InfRV 能直接当风险分用，其余要么不输出，要么是硬过滤（WASP）或合并（Terminus）。所以“拒答”这条轴的公平基线就是 InfRV，不需要另找。

## 5. M2 外部基线建议

1. **Salmon `--numBootstraps` → InfRV（EASY，建议必做）**。与 PhytoAnchor 用同一个双亲索引、同一批 reads，只把 InfRV 当风险分去画 Risk–Coverage 曲线。它回答的是“三轴可比性比单一的推断不确定性多带来了什么”。
2. **Terminus（MEDIUM，建议做）**。在同一份 Salmon 输出上跑 Terminus，看“把歧义转录本合并成组”之后剩下的对象上结论是否变化。它回答的是“拒答和合并哪个更划算”。安装要从源码编（Rust），GitHub 发版停在 v0.1.0，之后没有再更新过。
3. 可选：MBASED（EASY）只作为 F1 留出集上 ASE 检验的对照，不进入定量比较。

不建议进 M2 的：rpvg、MMSEQ（源码编译，无发行包）、vg（植物尺度建图成本高）、WASP（2021 年后无更新）、ASEP（无许可证，再分发有风险）。
