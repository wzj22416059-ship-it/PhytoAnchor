# T16 · M82 × LA0716 双亲泛转录组流水线，以及 260 份 AWS 真实样本的审计与 Fig 6

- **Task ID**：`T16_il_pantranscriptome_and_coexpr_viz`
- **执行机**：`pc-zcode`
- **执行日期**：2026-12-16
- **状态**：完成。`pytest` 241 passed / 11 skipped（原有 220 + 新增 21）

## 1. 结论

1. **流水线已交付，但没有在真实数据上跑过。** 三个文件都在 `scripts/sandbox/il_pan/`，只用 Python 标准库加 `salmon`。21 个新测试全部在合成的双染色体夹具上通过，包括用替身 salmon 驱动运行脚本的端到端测试。第一次真实使用建议先拿泛基因组项目自己的 M82、LA0716 RNA-seq（NGDC PRJCA030093）校准。
2. **“建库协议双峰”在数据里不成立。** 协议标签是按规则算出来的（叶绿体或 rRNA 占比任一 ≥ 5%）。叶绿体占比在对数尺度上是单峰右偏；5% 这条线切在长尾中间，两侧 1.6 倍范围内有 33 个样本（rRNA 占比是 28 个）。
3. **260 份样本里看不到 Heinz 1706 的比对率优势。** Heinz 1706 只有 4 个样本（同一个研究），中位比对率 76.6%，排第 2；与它的两两比较没有一个显著（最小 p = 0.22，Holm 校正后全是 1.0）。只看 polyA-likely 的 185 个样本，6 个品种组没有差别（p = 0.80）。
4. **成本外推**（单台 c6i.8xlarge、8 个并行 worker）：1,000 个样本约 18.8 实例小时，Spot $10.32、按需 $25.53；3,206 个样本约 60.2 实例小时，Spot $33.10、按需 $81.84。
5. **Fig 6** 满足 180 mm、≥ 6.5 pt：PNG 2126 px（300 dpi，180.00 mm），PDF 与 SVG 180.02 mm，最小字号 7.0 pt。

第 2、3 两条与任务单的预期方向相反，依据见第 3 节。

## 2. 子任务 1：双亲泛转录组流水线

### 2.1 交付文件

| 文件 | 作用 |
|---|---|
| `scripts/sandbox/il_pan/build_dual_parent_pantranscriptome.py` | 读入 M82 CDS、LA0716 CDS、直系同源表和可选的 Solyc 对照表，写出合并的 `m82_la0716_pantranscriptome.fa`、`pantranscriptome_index_map.tsv` 和构建摘要 |
| `scripts/sandbox/il_pan/parse_il_pan_quant.py` | 读入显式 samplesheet 指定的 `quant.sf`，写出统一 TPM、等位比、AA/AB/BB 区段和样本汇总；`strandedness` 子命令读回 salmon 对链型的判断 |
| `scripts/sandbox/il_pan/run_il_pan_salmon.sh` | 建索引、逐样本定量、记录链型、调用解析脚本；LF 换行，`bash -n` 通过 |
| `scripts/sandbox/il_pan/README.md` | 用法与输入输出说明 |
| `tests/test_il_pan.py` | 21 个测试 |

### 2.2 设计

- **一份参考，两套单倍型。** 1:1 直系同源对写成 `>OG00001|M82|<m82_id>` 和 `>OG00001|LA0716|<la_id>`，OG 编号按 M82 坐标排序，同样的输入总是得到同样的编号。单边独有的基因写成 `>PAV_M82_0001|M82|<m82_id>`、`>PAV_LA_0001|LA0716|<la_id>`，编号按 fasta 顺序。
- **每个基因只计一次。** 统一 TPM 矩阵里，一个直系同源对贡献两个等位之和，PAV 基因贡献自身，所以每列之和仍是 1e6。另附 `il_unified_gene_tpm_sly_indexed.tsv`，以 Solyc 基因号为行名，与 `coexpr_engine.load_expression` 的读法一致。
- **构建时的拦截。** 基因号重复、基因号含 `|`、一个基因出现在两对里、CDS 短于 90 bp、同源表引用了 fasta 里没有的基因，都会报错停止；`--skip-missing`、`--drop-short` 把后两种变成“可用的那个等位保留为 PAV 基因”。
- **AA/AB/BB 区段。** 可判定的基因 = 有 M82 坐标、两等位 reads ≥ 10、且 salmon 原则上能区分两个等位。每个基因先按 `la_frac` 判型（AA ≤ 0.15，BB ≥ 0.85，其余 AB），再用 Viterbi 平滑孤立的相反判定，短于 `--min-genes`（默认 5）的区段并入更长的邻段。`il_segments.tsv` 额外给出两侧标记的位置，交换点落在标记与区段外缘基因之间。

### 2.3 与任务单不同或补充的三点

1. **两套 CDS 完全相同的直系同源对不参与等位比和区段调用。** salmon 分不开完全相同的序列，reads 会对半分，任何样本看起来都是杂合，会产生假 AB。映射表用 `allele_resolvable` 标出这些对，它们仍参与表达定量。
2. **区段坐标以 M82 给出。** LA0716 独有基因没有 M82 坐标，不参与区段调用。
3. **SolPan v3 的源码不在仓库里。** 任务单点名了两个故障（glob 找样本、链型写死），这里按描述做了对应的修复并用测试验证，不是对那份脚本的逐行修改。

### 2.4 对两个点名故障的处理

- **显式 samplesheet。** 运行脚本的表是 `sample_id,r1,r2[,group,replicate]`，用 Python 的 `csv` 模块解析，文件名里有逗号、空格都可以；重复的 `sample_id`、空的 `r1`、不存在的文件都会报错。解析脚本的表是 `sample_id,quant_sf_path,group,replicate`，不做任何目录扫描，`quant.sf` 里出现索引里没有的转录本也会报错。
- **链型检测。** 定量用 `-l A`；每个样本跑完后，`strandedness` 子命令读回 `lib_format_counts.json` 和 `meta_info.json`，把 salmon 选定的链型、链偏倚和判定结果追加到 `strandedness_check.jsonl`。读段没有单一链型时 salmon 会失败，运行随即停止；用 `--libtype <类型>` 重跑只补做没有 `quant.sf` 的样本。

### 2.5 测试覆盖

| 测试 | 验证的内容 |
|---|---|
| 合成夹具 | 两条染色体各 18 对直系同源、各 2 个 M82 独有和 2 个 LA0716 独有基因；模拟 IL 在 chr04 带 BB 纯合区段、chr01 带 AB 杂合区段 |
| `test_build_emits_tagged_headers_and_exact_counts` 等 6 个 | 表头格式、计数、与同源表行序无关、各种应拦截的输入 |
| `test_unified_tpm_counts_every_gene_once` | PAV 原样保留且各出现一次；直系同源的值等于两等位之和；每列和为 1e6 |
| `test_breakpoints_recover_the_simulated_introgression` | chr04 BB 与 chr01 AB 的起止坐标精确恢复；区内一个噪声基因被纠正、一个低 reads 基因不切断区段 |
| `test_pure_m82_control_has_no_false_introgression` | 纯 M82 样本 0 个 BB、0 个 AB 区段 |
| `test_the_samplesheet_is_explicit_and_must_match_the_index` | 缺列、空路径、重复样本、索引不匹配都报错，且不留半截输出 |
| `test_runner_quantifies_an_explicit_samplesheet_end_to_end` | 替身 salmon 检查运行脚本传给它的参数、文件名原样传递、第二次运行跳过已完成的样本 |

端到端测试抓到了运行脚本里的两个问题，已修：`GROUPS` 是 bash 的内置数组（当前用户的用户组），给它赋值不生效；`group`、`replicate` 留空时 `set -u` 会中断。

## 3. 子任务 2：260 份 AWS 真实样本的审计

脚本 `scripts/sandbox/viz/t16_aws260_audit.py` 只用标准库，结果在 `aws260_audit_summary.json`。秩和检验是脚本自己实现的，每次运行都会和穷举结果对照（`self_check`），并与 SciPy 一致（`tests/test_il_pan.py`）。有并列值时，SciPy 的 `method="exact"` 本身不处理并列，这里的精确分布处理。

### 3.1 完成度

清单 284 个 GSM → 272 个入队 → 260 个 PASS（95.6%）+ 12 个缺失。

- 没有入队的 12 个：GSE139405 4 个、GSE245528 6 个、GSE296870 2 个，清单里没有可用的 SRA 运行号。
- “缺失”的含义：聚合脚本只合并带 `.DONE` 标记的样本。worker 在写出结果前中止，或比对率低于 10% 的质控门未过，都会留下缺失。逐样本的日志在 AWS 实例上，不在仓库里。

| 研究 | 缺失 / 入队 | 平台 | 读长 | 证据 |
|---|---|---|---|---|
| GSE38028 | 6 / 6 | Genome Analyzer IIx，单端 | 21 bp | 读长比 salmon 的 31 bp k-mer 短，无法比对（据清单推算） |
| GSE148887 | 4 / 4 | BGISEQ-500，双端 | 2 × 150 bp | GSM4485162、GSM4485164 在 T09 真实运行里比对率为 0.0028%、0.0023%；另两个同研究同平台 |
| GSE68500 | 1 / 4 | HiSeq 2000，单端 | 44 bp | GSM1673890，仓库里没有记录 |
| GSE117733 | 1 / 2 | HiSeq 2000，单端 | 94 bp | GSM3307878，仓库里没有记录 |

读长取清单的碱基数 ÷ reads 数，双端样本是两端之和。按品种：Moneymaker 7 个、Micro-Tom 4 个、未指定 1 个。

### 3.2 建库协议

`polyA_likely` 185 个，`rRNA_depleted_likely` 75 个。标签由规则给出，所以“标签与规则一致”是必然的；是否有两群，要看占比本身的分布。

| | 叶绿体占比 | rRNA 占比 |
|---|---|---|
| polyA-likely 中位数 | 0.29% | 0.58% |
| rRNA-depleted-likely 中位数 | 4.20% | 10.81% |
| 排序后相邻值的最大间隙 | 34.4% 与 49.4% 之间（1.43 倍） | 0.011% 与 0.044% 之间（3.96 倍） |
| 落在 5% 的 0.625–1.6 倍之间的样本 | 33 | 28 |
| 两群分离度 Ashman D（对数尺度） | 1.76 | 1.93 |
| 双峰系数（对数尺度，全部 / 仅 polyA） | 0.41 / 0.44 | 0.50 / 0.79 |

- 叶绿体占比是单峰右偏：最大间隙远离 5%，双峰系数低于 0.555（均匀分布的取值）。
- rRNA 占比在低端分出一小簇（28 个样本的 rRNA 占比 ≤ 0.011%），但这一簇和它旁边的主峰都在 polyA 标签内；被判为 rRNA-depleted 的是越过 5% 的长尾。75 个里由 rRNA 单独触发的 40 个、两者同时触发的 24 个、叶绿体单独触发的 11 个。
- GEO 里写明 poly(A) 的 31 个样本中，13 个（42%）被判为 `rRNA_depleted_likely`；另外 229 个 GEO 没有写。260 个样本里没有一个在 GEO 标为 rRNA 去除。
- 因此这个标签更适合读作“细胞器或 rRNA reads 的负担高”，而不是建库化学。两种标签的中位比对率是 77.2% 对 50.7%。

### 3.3 Heinz 4.0 参考与品种

响应变量是 `salmon_percent_mapped`，即比对到 ITAG4.0（Heinz 1706）CDS 索引的 reads 比例。任务单里的 “other/wild” 一组实际是其他栽培品种：260 个样本全部是 *Solanum lycopersicum*，没有野生种。

| 组 | 样本 | 研究 | 中位比对率 | 四分位 |
|---|---|---|---|---|
| Heinz 1706 | 4 | 1 | 76.6% | 76.3–77.1% |
| M82 | 55 | 11 | 72.2% | 20.8–77.6% |
| Moneymaker | 58 | 14 | 71.2% | 38.3–80.3% |
| Ailsa Craig | 31 | 7 | 75.4% | 72.5–82.8% |
| Micro-Tom | 38 | 7 | 77.9% | 74.2–80.2% |
| 其他栽培品种 | 74 | 26 | 75.3% | 70.5–78.4% |

- **总体。** Kruskal-Wallis：H = 21.41，df = 5，p = 6.8×10⁻⁴。差异来自 M82、Moneymaker 和其他品种里一批单端、带 rRNA-depleted 标签的文库（分别 26、16、8 个，中位比对率 20.3%、33.2%、15.8%；见 `medians_by_group_protocol_layout`）。
- **对 Heinz 1706 的两两比较。** M82 p = 0.22，Moneymaker 0.45，Ailsa Craig 0.86，Micro-Tom 0.92，其他 0.49；Holm 校正后都是 1.0。Heinz 1706 的中位数在 6 组里排第 2；其他品种里有 93 个样本高于 Heinz 1706 的最高值（77.6%）。
- **对 M82 的两两比较。** Ailsa Craig 高 8.1 个百分点（p = 5×10⁻⁴，Holm 0.0045），Micro-Tom 高 7.7 个百分点（p = 3×10⁻⁴，Holm 0.0034），Moneymaker 高 3.2 个百分点（不显著）。
- **只看 polyA-likely（185 个）。** p = 0.80。中位数：Heinz 1706 76.6%，M82 78.4%，Moneymaker 78.3%，Ailsa Craig 75.2%，Micro-Tom 78.3%，其他 76.7%。
- **在“协议 × 布局”层内排名。** Heinz 1706 的平均百分位是 0.24，6 组里最低；Ailsa Craig 0.64，M82 0.53，Moneymaker 0.52，其他 0.45，Micro-Tom 0.43（Kruskal-Wallis p = 0.0084）。
- **同研究对比。** 64 个研究里只有 2 个含两个以上具名品种，而且方向相反：GSE206365 里 M82（6 个）比 Moneymaker（9 个）高 8.7 个百分点（p = 4×10⁻⁴，但两组的协议和布局不同）；GSE255611 里 M82（6 个）比 Moneymaker（6 个）低 8.1 个百分点（p = 0.009，两组都是单端、rRNA-depleted 标签）。

**可以下的结论**：在这 260 个栽培番茄样本的整体比对率上，看不到 Heinz 1706 相对其他栽培品种的优势。**不能下的结论**：Heinz 4.0 参考没有偏倚。Heinz 1706 只有 4 个样本，品种与研究几乎重合，而比对率还受协议、平台和读长影响。

双亲泛转录组要解决的是 M82 与 LA0716 之间的差异：LA0716 是另一个种，带有 M82 没有的基因。这批样本里没有 LA0716，也没有 IL、BIL，所以量不出这一侧的情况，需要用真实数据单独验证。

### 3.4 AWS 成本外推

260 个样本的单样本墙钟时间：均值 540.6 秒，中位数 577 秒，p95 931 秒，最短 40 秒，最长 1,516 秒，合计 39.0 worker 小时。双端样本均值 745 秒，单端 275 秒。

外推口径来自 `scripts/cloud/02_run_pilot_batch.sh` 和 `reports/T04_aws_us_east_1_budget_quote.md`：单台 c6i.8xlarge，每个 worker 4 线程，常规样本 8 个并行，Spot $0.55/小时，按需 $1.36/小时。实例小时 = worker 小时 ÷ 8。

| 样本数 | 单样本时间取 | worker 小时 | 实例小时 | vCPU 小时 | Spot | 按需 |
|---|---|---|---|---|---|---|
| 260（实测） | 均值 | 39.0 | 4.9 | 156.2 | $2.68 | $6.64 |
| 1,000 | 均值 | 150.2 | 18.8 | 600.7 | $10.32 | $25.53 |
| 1,000 | p95 | 258.7 | 32.3 | 1,034.7 | $17.78 | $43.98 |
| 3,206 | 均值 | 481.4 | 60.2 | 1,925.7 | $33.10 | $81.84 |
| 3,206 | p95 | 829.3 | 103.7 | 3,317.3 | $57.02 | $140.99 |

- 260 个样本回代得到 4.9 实例小时、Spot $2.68，落在 T04 报价（$2.51–5.85）的下沿。
- 3,206 是清洗表里 `qc_status` 不是 EXCLUDE 的行数（PASS 3,156 + WARN 50），去重后是 3,099 个 GSM。
- 假设：样本数与耗时成线性，试运行的平台构成有代表性，不含存储、传输和参考搭建。中位数情形的数字在 `aws260_audit_summary.json` 里。

## 4. Fig 6

`tasks/inbox/T16_il_pan_and_260_audit/fig6_aws260_qc_protocol_and_refbias.{png,pdf,svg}`，由 `scripts/sandbox/viz/t16_make_fig6.py` 画出，数字全部读自审计结果和指纹表。

- A：叶绿体占比对 rRNA 占比（双对数坐标），按标签着色，两条虚线是 5% 规则，边缘是两个占比各自的分布。
- B：各品种的比对率（箱线图加散点），散点按标签着色。
- C：单样本墙钟时间的分布，以及 260 → 1,000 → 3,206 的实例小时与费用。

`width_check_fig6.json` 记录的是从写出的文件里量回来的结果：

| 文件 | 尺寸 | 宽度 |
|---|---|---|
| PNG | 2126 × 1440 px，300 dpi | 180.00 mm |
| PDF | 510.3 × 345.6 pt | 180.02 mm |
| SVG | 510.3 × 345.6 pt | 180.02 mm |

图上最小的文字是 7.0 pt。180 mm 按 300 dpi 是 2125.98 px，画布取整会少 1 个像素，所以画布多取了四分之一个像素。

## 5. 没有做的事

- 没有用真实的 M82、LA0716、IL、BIL 数据跑过这条流水线，也没有评估区段调用的阈值（0.15、0.85、5 个基因）在真实数据上是否合适。
- 没有评估 LA0716 一侧的参考偏倚：260 个样本全是栽培番茄。
- 12 个缺失样本里，GSM1673890 和 GSM3307878 的失败原因需要实例上的 `GSM*/logs/` 才能确认。

## 6. 复现

```bash
python scripts/sandbox/viz/t16_aws260_audit.py        # 标准库即可
python scripts/sandbox/viz/t16_make_fig6.py           # 需要 matplotlib 和 Pillow
python -m pytest tests/test_il_pan.py
```
