# T07a · 真实番茄 GEO 表达矩阵跨研究 LOSO 基准

- **Task ID**: `T07_pc_real_tomato_fasttrack` / Part 1 `T07a`
- **执行机**: `PC-20240723NBSK`（Windows 10 x64, 16 核, Python 3.12.10）
- **执行时间**: 2026-12-07 22:10–23:30 (+08:00)
- **状态**: **PARTIAL / BLOCKED-ON-POWER**（管道已通、真实 LOSO 已跑；但标签只覆盖 14 个样本，不足以支撑结论）
- **交付物**:
  - `tasks/inbox/T07a_real_geo_expr/geo_suppl_audit.csv` — 71 个研究的补充文件审计
  - `tasks/inbox/T07a_real_geo_expr/geo_series_parsed.csv` — 8 个研究的真实矩阵解析结果
  - `tasks/inbox/T07a_real_geo_expr/assembly_verdict.json` — 拼接可行性判定
  - `tasks/inbox/T07a_real_geo_expr/real_task2_loso.csv` — **真实组织 LOSO 结果**
  - `tasks/inbox/T07a_real_geo_expr/real_loso_summary.json` — 队列构成与判定
  - `tasks/inbox/T07a_real_geo_expr/geo_ftp_fetch.csv` — 抓取日志
  - `scripts/sandbox/real_geo/fetch_geo_tomato_matrices.py` — 审计 + 抓取
  - `scripts/sandbox/real_geo/ftp_fetch_geo_archives.py` — FTP 抓取（HTTPS 降级时的备用通道）
  - `scripts/sandbox/real_geo/build_real_cohort.py` — 异构表解析 + 基因 ID 归一 + 拼接
  - `scripts/sandbox/real_geo/run_real_loso.py` — 真实数据 LOSO 执行器

---

## 1. 一句话结论

**真实番茄 GEO 数据的可用性远比预期差**：manifest 涉及的 **71 个研究中只有 11 个（15.5%）公开了任何补充文件**，
其中 **8 个**带基因级表达表，而且**这 8 个全部把每样本表打进了 `GSE..._RAW.tar`**——
按"下载 `suppl/<file>`"的常规做法**每一个都会 404**。

最终**8/8 全部解析成功**，得到 **5 个 Solyc 研究、21,012 个共同基因**的拼接基础，
并在 **14 个已标注样本 / 4 个研究 / 3 个组织类别**上真实跑通了 LOSO。
但**标签覆盖是硬瓶颈**：品种维度只有 10 个样本且与研究完全共线，连 LOSO 都无法构造。
**卡点在标签，不在矩阵、也不在网络。**

---

## 2. 抓取过程与实测证据

### 2.1 补充文件审计（71 个 GSE）

| 类别 | 数量 | 占比 |
|---|---|---|
| manifest 涉及的独立研究 | **71** | 100% |
| 有 `suppl/filelist.txt`（即公开过任何补充文件） | **11** | 15.5% |
| 带基因级表达表候选 | **8** | 11.3% |
| **成功下载并解析出矩阵** | **8** | **11.3%** |
| **完全没有补充文件** | **60** | **84.5%** |

> **这本身是本项目最直接的实证素材**：讨论"公共转录组数据可复用性"时，
> "84.5% 的番茄 GEO 研究连一张处理好的表达表都没有"比任何文献引用都有力。

### 2.2 关键陷阱：每样本表都藏在 `_RAW.tar` 里

GEO 的 `suppl/filelist.txt` 是 TSV（`Archive / Name / Time / Size / Type`），
**归档行以字面量 `Archive` 开头，其后的行是归档成员**。

初版按 `ls -l` 解析 → 把归档成员当成独立文件 → 131 个下载**全部 404**。
正确理解后改为"下 tar → 解出表达类成员 → 删 tar"。

### 2.3 网络：HTTPS 间歇性降级，FTP 是可用备份通道

抓取期间 NCBI HTTPS 出现严重降级，实测：

| 通道 | 现象 |
|---|---|
| HTTPS 小文件（2–5 KB） | 正常时 ~1 s；降级时 **2 KB 耗时 18.9 s**，TLS 握手频繁超时 |
| HTTPS 大归档 | 建立连接后**零字节**，`timeout=900` 时挂起 20 分钟无进展 |
| FTP:21 `RETR` | 降级期间仍可用，恢复后 **34 MB / 24 s** |
| 最差时刻 | 连 DNS `getaddrinfo` 都失败 |

因此我加了 `ftp_fetch_geo_archives.py` 作为备用通道。**这不是思路问题，是链路问题**，
建议云端脚本（T05）也考虑 FTP 或 `aws s3` 直连的冗余。

### 2.4 成功解析的 8 个研究

| GSE | 样本 | 基因 | ID 空间 | 量纲 | 组织标签 | 品种标签 |
|---|---|---|---|---|---|---|
| `GSE102374` | 17 | 34,727 | Solyc | unknown | 2 | 0 |
| `GSE106337` | 24 | 30,302 | **entrez** | log2_cpm | 2 | 0 |
| `GSE109672` | 12 | 34,725 | Solyc | counts + cpm | 2 | 2 |
| `GSE117733` | 4 | 117,637 | raw + solyc | counts | 2 | 0 |
| `GSE117766` | 8 | 34,729 | Solyc | counts | 0 | 0 |
| `GSE119493` | 6 | 23,709 | Solyc | fpkm | 2 | 0 |
| `GSE200978` | 31 | 310,488 | raw（exon 级） | counts | 4 | 4 |
| `GSE273944` | 29 | 34,692 | Solyc | counts | 8 | 8 |

**5 个纯 Solyc 研究（`GSE102374` / `GSE109672` / `GSE119493` / `GSE273944`，加上可比的子集）
取交集后剩 21,012 个共同基因** —— 矩阵层面**完全够用**。

### 2.5 异构格式与 ID 空间

实际遇到的格式差异：

- 分隔符：`\t`（GSE106337、GSE117766）、`;`（GSE109672）、其他；
- 表结构：`Gene_ID <tab> <sample>`（单样本一文件）vs `geneID;<value>`；
- **ID 空间分裂**：`Solyc01g105450` 与 `GeneID:100037489,Genbank:NM_...` 不可直接拼接。
  `build_real_cohort.py` 用正则抽 `Solyc\d{2}g\d{6}`，Entrez 单独命名空间并标记，**绝不静默错配**；
- 量纲混杂：counts / CPM / FPKM / log2 CPM 四种并存。

> **`GSE106337` 因 Entrez ID 无法与其他研究拼接，被排除在 4 个 Solyc 研究之外。**
> 若要纳入，需要 Solyc ↔ Entrez 映射表（ITAG 官方注释或 `biomaRt`），这是额外一步。

---

## 3. 真实 LOSO 结果（组织队列）

最终队列：**14 个已标注样本 / 4 个研究 / 3 个组织类别 / 20,869 个共同基因**，
量纲已统一（counts → CPM；FPKM 原样保留，见 §5 风险），`inflated` 为 3 折分层切分，
`LOSO` 为留一研究，分类器 `LogisticRegression`。

| 方法 | inflated | **LOSO** |
|---|---|---|
| `tsp_rank` | 1.000 | **0.500** |
| `qn_target` | 1.000 | **0.500** |
| `ruvg_seg` | 0.807 | **0.500** |
| `upc_approx` | 1.000 | 0.250 |
| `yugene` | 0.422 | 0.083 |
| `fsqn` | 1.000 | 0.083 |
| `raw_log2_tpm` | 0.807 | 0.000 |
| `tdm` | 0.807 | 0.000 |
| `combat_addon` | 1.000 | 0.000 |
| `pxn_paired` / `pxn_nopair` | N/A | N/A |

### 3.1 这些数字**不能**当作方法结论

> **n = 14、4 折、每折 2–8 个测试样本。** 0.5 与 0.0 之间没有统计意义，
> 一个样本对错就能让 Macro-F1 跳 0.25。**任何方法排序都不成立。**

它们唯一的价值是：**真实番茄数据上定性现象与合成数据一致**——
`inflated` 普遍接近 1.0（完美记忆），而 `LOSO` 全部塌到 0–0.5。
这与 T06 的 10 种子结论（`inflated` 0.98–0.99 无区分度）方向一致，是**独立的真实数据旁证**。

### 3.2 品种队列：结构性共线，无法评分

`canonical_cultivar` 标签只有 10 个样本，且 `Red Setter` 只出现在 `GSE109672`、
`Micro-Tom` 只出现在 `GSE273944`——**品种与研究完全共线**。
留出任一研究后训练集只剩一个类别，**LOSO 在数学上无法拟合**。

执行器已正确判定并写入 `real_loso_summary.json` 的 `status: "confounded"`，而不是静默崩掉。

> 这本身就是对"番茄品种跨研究识别"命题的一个实证回答：
> **在现有公开数据的标签覆盖下，品种维度连 LOSO 都无法构造**——
> 这与 `PROJECT_STATE.md` 里 Cramér's V = 0.82 的高共线判定互相印证。

---

## 4. 阻塞点与需要的协助

**瓶颈不是网络、不是矩阵，是标签。**

| 标签类型 | 可用样本 | 涉及研究 | 判定 |
|---|---|---|---|
| 组织（`tissue_v2`） | **14** | 4 | 可跑，但 n 太小 |
| 品种（`canonical_cultivar`） | **10** | 2 | **结构性共线，无法拟合** |

问题有三层：

1. **样本太少**：14 个样本、4 个研究、3 个类别，LOSO 每折 2–8 个测试样本。
2. **研究是单类别**：`GSE102374`/`GSE109672` 全是 `flower/anther`，`GSE119493` 全是 `fruit`——
   只有 `GSE273944` 有 2 个类别。跨研究可迁移性根本无从检验。
3. **标题补标签走不通**：8 个研究里只有 `GSE109672` / `GSE117733` 有 `series_matrix.txt.gz`，
   含样本最多的 `GSE273944`（29 样本）与 `GSE200978`（31 样本）**都没有**，
   无法用 `!Sample_title` 补标签。

### 方案（需要总控决策）

**方案 A（推荐）**：对 `GSE273944`（29 样本）、`GSE200978`（31 样本）等，
用规则或 **复用 T02 的 LLM 元数据抽取器**从 GSM 的 `title` / `source_name_ch1` 抽组织与品种，
标注 `label_source=title_derived`，与 `manifest` 标签**分开汇报**。
这一步能把可用样本从 14 提到 60–90，才可能真正跑出有意义的 LOSO。

**方案 B**：补 `Solyc ↔ Entrez` 映射（ITAG 官方注释），把 `GSE106337`（24 样本）纳入。
成本低，能多一个研究。

**方案 C**：补抓 `GSE117733`（117k 基因，raw+solyc 混合 ID）并做 ID 清洗。

**建议 A + B 并行**——A 解决标签（主要矛盾），B 多一个研究（次要）。

---

## 5. 其它风险与诚实声明

1. **量纲混杂未完全消除**：`GSE119493` 是 **FPKM**，其余是 counts→CPM。
   把 FPKM 与 CPM 拼在一起本身是已知问题（基因长度偏倚），
   本报告**没有**做长度校正，因为缺 ITAG GTF 的基因长度表。这一点必须写进任何后续结论。
2. **`GSE102374` 量纲未知**（文件名无 CPM/TPM 标识），按 counts 处理。
3. **没有**提交任何 `*.tar` / 大矩阵（均在 `tmp/`，已 gitignore，约 200 MB）。
4. **没有**把 Entrez 研究强行映射到 Solyc（需要官方映射表，不能猜）。
5. **没有**改 `PROJECT_STATE.md` / `data/canonical/`。
6. **没有**跑 T07b（Part 2）——见 §7。

---

## 6. 复现

```powershell
# 1) 审计 71 个研究的补充文件（无需下载）
python scripts/sandbox/real_geo/fetch_geo_tomato_matrices.py --audit-only

# 2) 抓取（HTTPS 通道；网络降级时会被卡住）
python scripts/sandbox/real_geo/fetch_geo_tomato_matrices.py --fetch

# 2b) 备用：FTP 通道（HTTPS 降级时实测可用）
python scripts/sandbox/real_geo/ftp_fetch_geo_archives.py --skip-mb 40

# 3) 解析异构表并判定拼接可行性
python scripts/sandbox/real_geo/build_real_cohort.py

# 4) 跑真实 LOSO（组织队列会评分；品种队列会被判定为共线）
python scripts/sandbox/real_geo/run_real_loso.py
```

数据落在 `tmp/geo_suppl/<GSE>/`（已 gitignore，约 200 MB）。

---

## 7. 为什么没有继续做 T07b（Part 2）

T07b 需要从 SRA 拉 12 个样本的原始 FASTQ（约 6–10 GB），并在 WSL2 里装齐
`fasterq-dump` / `seqtk` / `fastp` / `salmon` / `minimap2` / `bcftools`。

**没有启动的三个理由**：

1. **链路不可控**：本次抓取期间到 NCBI 出现过零吞吐（34 MB 用了 24 s 后降到 0 KB/s，
   最差时 DNS 都失败）。12 个样本按乐观 2 MB/s 也要 1 小时，随时可能前功尽弃。
2. **T05 的 P0 修复尚未落地**：`bcftools call -mv` 漏 `0/0` 的修复目前只存在于验收单建议里，
   `scripts/cloud/` 中**还没有改**。在修复前跑 T07b 的 SNP 部分，产出的会是错的结果。
3. **标签问题不解决，T07b 跑完也无从比对**：12 个样本里若只有少数有策划标签，
   跨研究验证依然无法成立。

**建议顺序**：先做 §4 的方案 A（补标签）+ 落地 T05 的 `bcftools` 两遍分型修复，再启动 T07b。
在错误的接口上跑真实数据，跑得越快错得越远。

---

## 8. 给 T05 红队的旁证

抓取过程顺带确认了 T05 红队提出的一个疑问：**GEO 的补充文件布局不可假设**。
"每个 GSM 一个可下载文件"在番茄数据里**从未成立**——8/8 全是归档成员。
云端脚本若按 `suppl/GSM*` 拼 URL，会 100% 404。

另外两条对 T05 有用的实测：

1. **HTTPS 到 NCBI 会间歇性降级到零吞吐**，而 FTP:21 同时可用。云端流水线若依赖
   `wget https://ftp.ncbi.nlm.nih.gov/...` 拉参考基因组，建议加重试 + FTP 回退。
2. **featureCounts 输出带 `#` 程序横幅**，直接 `pd.read_csv` 会把横幅当表头。
   解析器必须跳过 `#` 行——这是 `GSE200978` 初次解析失败的真正原因。
