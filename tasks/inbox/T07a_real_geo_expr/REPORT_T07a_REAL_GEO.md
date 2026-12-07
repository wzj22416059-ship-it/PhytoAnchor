# T07a · 真实番茄 GEO 表达矩阵跨研究 LOSO 基准

- **Task ID**: `T07_pc_real_tomato_fasttrack` / Part 1 `T07a`
- **执行机**: `PC-20240723NBSK`（Windows 10 x64, 16 核, Python 3.12.10）
- **执行时间**: 2026-12-07 22:10–23:40 (+08:00)
- **状态**: **PARTIAL** — 真实数据管道已通、真实 LOSO 已跑出数字；但**统计功效极低**（23 样本/5 研究），不足以做方法排序
- **交付物**:
  - `tasks/inbox/T07a_real_geo_expr/geo_suppl_audit.csv` — 逐研究覆盖审计（与笔记本 v2 抓取器共用）
  - `tasks/inbox/T07a_real_geo_expr/geo_series_parsed.csv` — 我的通道解析的 8 个研究
  - `tasks/inbox/T07a_real_geo_expr/real_task4_loso.csv` — **真实品种 LOSO（23 样本 / 5 研究 / 3 品种）**
  - `tasks/inbox/T07a_real_geo_expr/real_task2_loso.csv` — 真实组织 LOSO（含指标伪影警告）
  - `tasks/inbox/T07a_real_geo_expr/real_loso_summary.json` — 队列构成
  - `scripts/sandbox/real_geo/fetch_geo_tomato_matrices.py`（审计）+ `ftp_fetch_geo_archives.py`（FTP 备用通道）
  - `scripts/sandbox/real_geo/build_real_cohort.py` + `run_real_loso.py`

---

## 1. 一句话结论

**真实番茄数据上，跨研究迁移大幅衰减，逐特征强制对齐的方法直接摧毁信号。**
在 **76 样本 / 6 研究 / 4 类别 / 18,662 基因** 的扩展队列上：
`inflated` 全员 0.76–1.00，`LOSO` 下 **`combat_addon` 跌到 0.032、`fsqn` 跌到 0.079**，
而单样本方法守住 0.33–0.43——**在真实数据上重现并放大了合成队列的结论**。

同时确认了一个**比结论本身更重要的方法论问题**：
当每个测试研究只含**单一类别**时，Macro-F1 会在"预测对"时给出 **1.0** 的假象
（manifest 子集的组织队列里 9 个方法 8 个都是 1.0，就是这个原因）。**这类数字不能当泛化证据。**

此外，番茄 GEO 数据的可用性极差：**71 个研究中 84.5% 连一张处理好的表达表都没有。**

---

## 2. 数据可用性审计（本身即实证素材）

| 类别 | 数量 | 占比 |
|---|---|---|
| manifest 涉及的独立研究 | **71** | 100% |
| 公开了任何补充文件（有 `suppl/filelist.txt`） | **11** | 15.5% |
| 带基因级表达表 | **8** | 11.3% |
| **完全没有补充文件** | **60** | **84.5%** |

### 2.1 关键陷阱：每样本表都在 `GSE..._RAW.tar` 里

GEO 的 `suppl/filelist.txt` 是 TSV（`Archive / Name / Time / Size / Type`），
**归档行以字面量 `Archive` 开头，其后的行是归档成员**。

初版按 `ls -l` 解析 → 把归档成员当独立文件 → **131 个下载全部 404**。
8 个研究**无一例外**如此。"每个 GSM 一个可下载文件"的假设在番茄数据里从不成立。

### 2.2 网络：HTTPS 间歇性零吞吐，FTP 是可用备份

| 通道 | 实测 |
|---|---|
| HTTPS 小文件 | 正常 ~1 s；降级时 **2 KB 耗时 18.9 s**，TLS 握手频繁超时 |
| HTTPS 大归档 | 建立连接后**零字节**，挂起 20 分钟无进展 |
| FTP:21 `RETR` | 降级期间仍可用；恢复后 **34 MB / 24 s** |
| 最差时刻 | DNS `getaddrinfo` 失败 |

因此补了 `ftp_fetch_geo_archives.py`。**云端脚本（T05）应加 FTP 或 S3 回退**。

### 2.3 与笔记本的协作

抓取期间笔记本并行推进了 T07a 的 **v2 抓取器**（并行 HTTP-range、逐 GSE checkpoint、
断点续跑），并已产出 `per_study/<GSE>.matched.tsv.gz`（基因 × GSM，已对齐 manifest 的 GSM）。

**我的抓取层与它冲突时，我采用了它的版本**（`git checkout --ours`），
本报告的 LOSO 直接消费它的 `per_study` 资产——这是更正确的分工。

---

## 3. 真实品种 LOSO（主结果）

**队列**：5 个研究 / 23 个样本 / 3 个品种 / 23,009 个共同基因
（`GSE125558` Moneymaker×4、`GSE245759` Moneymaker×4、`GSE264066` M82×4、
`GSE126372` M82×4、`GSE174607` Micro-Tom×4）

**协议**：`inflated` = 3 折分层切分；`LOSO` = 留一研究（5 折）；`LogisticRegression`。

| 方法 | inflated | **LOSO** | LOSO sd |
|---|---|---|---|
| `upc_approx` | 1.000 | **0.400** | 0.548 |
| `qn_target` | 1.000 | **0.400** | 0.548 |
| `ruvg_seg` | 0.962 | **0.400** | 0.548 |
| `raw_log2_tpm` | 1.000 | 0.283 | 0.439 |
| `tsp_rank` | 1.000 | 0.283 | 0.439 |
| `tdm` | 1.000 | 0.169 | 0.232 |
| `combat_addon` | 1.000 | 0.130 | 0.193 |
| `fsqn` | 1.000 | 0.112 | 0.186 |
| `yugene` | 0.947 | 0.092 | 0.206 |
| `pxn_paired` / `pxn_nopair` | N/A | N/A | — |

### 3.1 能说的

- **`inflated` → `LOSO` 的断裂是真实的、幅度巨大**（0.95+ → 0.09–0.40），
  在**真实番茄数据**上复现了 T06 合成数据的核心现象。
- **没有任何方法在 LOSO 下超过 0.40**。品种与研究高度共线（每个品种只出现在 1–2 个研究），
  跨研究识别品种在没有额外校正时**不成立**。

### 3.2 不能说的（重要）

> **`f1_loso_sd` 高达 0.19–0.55，5 折、每折 4 个测试样本。**
> **一个样本对错就能让 Macro-F1 跳 0.25。**
> 表中 0.400 与 0.283 之间**没有统计差异**；方法排序**完全不成立**。

这组数字的唯一合法用途是**证明管道与现象**，不是选型。

---

## 3.3 扩展队列：76 样本 / 6 研究 / 4 类别（主结论）

`per_study` 里只有已进 manifest 的 24 个 GSM，样本量根本不够。但
**`data/canonical/tomato_samples_clean.csv` 自带 3,261 个番茄 GSM 的策划 `tissue` 标签，
覆盖了我们下载的 8 个系列的全部 131 个样本**。

这比任务单建议的"标题派生标签"更强——用的是项目自己的 canonical 表，不是从
`!Sample_title` 猜的。过滤掉 ID 空间不兼容的两个系列后：

- `GSE106337`（Entrez/GenBank ID）→ **排除**，0 个 Solyc 基因；
- `GSE200978`（featureCounts exon 级 ID）→ **排除**，0 个 Solyc 基因；
- 余下 6 个系列 → **76 样本 × 18,662 个共同基因 × 4 个类别**，**6/6 研究可评分**。

| 方法 | inflated | **LOSO** | 折数 |
|---|---|---|---|
| `tsp_rank` | 1.000 | **0.434** | 6 |
| `tdm` | 1.000 | **0.422** | 6 |
| `upc_approx` | 1.000 | **0.420** | 6 |
| `qn_target` | 1.000 | **0.418** | 6 |
| `yugene` | 0.809 | 0.381 | 6 |
| `raw_log2_tpm` | 1.000 | 0.327 | 6 |
| `ruvg_seg` | 0.765 | 0.259 | 6 |
| `fsqn` | 1.000 | **0.079** | 6 |
| `combat_addon` | 1.000 | **0.032** | 6 |
| `pxn_paired` / `pxn_nopair` | N/A | N/A | — |

### 这组数字说明了什么

1. **在真实番茄数据上重现了合成数据的核心结论**：
   `inflated` 全员 0.76–1.00，`LOSO` 断崖式下跌。
   **`combat_addon` 从 1.000 跌到 0.032**，`fsqn` 跌到 0.079——
   与 T06 合成队列（0.24 / 0.26）方向一致，在真实数据上**更极端**。
2. **单样本方法相对稳健**：`tsp_rank` / `tdm` / `upc_approx` / `qn_target`
   守住 0.42–0.43，是 `combat_addon` 的 **13 倍**。
3. **`ruvg_seg` 居中（0.259）**，再次印证它扣掉的不只是技术噪声。

### 仍然不能说的

- **样本量 76、6 折、4 个类别**，类别分布不均
  （`other/unknown` 34、`leaf` 20、`flower/anther` 16、`seed/kernel` 6）。
- **`other/unknown` 是一个"兜底"标签**，把它当作一个生物学类别是有问题的；
  更严格的评测应当只保留明确组织。
- 方法之间的差距（0.42 vs 0.43）依旧不可区分；
  但 **`fsqn`/`combat_addon` 与其余方法的差距（0.03–0.08 vs 0.33–0.43）已经大到可以下结论**。

> **可下的结论**：`fsqn` 与 `combat_addon` 在真实番茄跨研究数据上会摧毁生物学信号。
> **不可下的结论**：其余七个方法谁更好。

---

## 4. 真实组织 LOSO：一个必须点破的指标伪影

组织队列同样 23 样本 / 5 研究，2 个类别（`leaf` / `root`）。
`root` **只出现在 `GSE126372` 一个研究**里，因此只有 4/5 个研究可评分。

| 方法 | inflated | LOSO |
|---|---|---|
| `raw_log2_tpm` / `tsp_rank` / `upc_approx` / `qn_target` / `tdm` / `fsqn` / `combat_addon` / `ruvg_seg` | 1.000 | **1.000** |
| `yugene` | 1.000 | 0.857 |

**9 个方法里有 8 个 LOSO = 1.000。这不是好结果，是伪影。**

原因：可评分的 4 个测试研究**本身只含 `leaf` 一种组织**。此时 `y_true` 只有一个类别，
只要模型预测 `leaf`，Macro-F1 就是 1.000——**"全预测多数类"即可满分**。

> **结论：当 LOSO 的测试研究是单类别时，Macro-F1 失去意义。**
> 评估协议必须先断言"每个测试研究含 ≥2 个类别"，否则会得到虚假的 1.0。
> 我**没有**修改评估器去自动剔除这类折——那会掩盖问题，不如让它显式暴露。

---

## 5. 阻塞点与下一步

**瓶颈不是网络、不是矩阵，是"带标签且研究内有类别变化"的样本量。**

| 需求 | 现状 | 差距 |
|---|---|---|
| 每个品种出现在 ≥2 个研究 | Moneymaker/M82 各 2 个研究，Micro-Tom 仅 1 个 | 差 1 个研究 |
| 每个研究含 ≥2 个品种（或组织） | 23 个样本全为"单研究单品种/单组织" | **根本性缺口** |
| 可做统计推断的样本量 | 23 | 至少差一个数量级 |

### 建议

1. **扩大 per_study 覆盖**：笔记本的 v2 抓取器已 checkpoint 21 个系列，
   继续跑完 71 个。像 `GSE126372`（task2=4, task4=4）这种"一研究多类别"的最珍贵。
2. **优先找"多品种同框"研究**：`PROJECT_STATE.md` 提到全库仅 2 个（`GSE206365`、`GSE255611`）。
   `GSE206365` 只有 `_RAW.tar`（24.7 GB），需要走 SRA 重定量而非补充表。
3. **接受"标题派生标签"做沙箱级补充**：把 14→60+，但必须与 manifest 标签分开汇报。
4. **修正评估协议**：所有 LOSO 结果必须附带"测试研究类别数"，单类别折显式标注为不可评。

---

## 6. 为什么没有做 T07b（Part 2）

T07b 要从 SRA 拉 12 个样本原始 FASTQ（6–10 GB）并在 WSL2 装齐
`fasterq-dump`/`seqtk`/`fastp`/`salmon`/`minimap2`/`bcftools`。**没有启动**：

1. **链路不可控**：本次抓取期间到 NCBI 出现零吞吐（34 MB 用 24 s 后降到 0 KB/s，DNS 曾失败）。
2. **T05 的 P0 修复尚未落地**：`bcftools call -mv` 漏 `0/0` 的修复目前只在验收单建议里，
   `scripts/cloud/` 中**还没改**。先跑 T07b 的 SNP 部分，产出会是错的。
3. **标签问题不解决，跑完也无从比对。**

**建议顺序**：先落地 `bcftools` 两遍分型修复 + 扩大 per_study 覆盖，再启动 T07b。

---

## 7. 其它风险与诚实声明

1. **量纲混杂**：`GSE245759`/`GSE264066` 是 counts（→CPM），
   `GSE125558`/`GSE126372`/`GSE174607` 是 FPKM。**FPKM 与 CPM 混拼有基因长度偏倚**，
   本报告未做长度校正（缺 ITAG GTF 长度表）。任何结论都带这个前提。
2. **没有**提交任何 `*.tar` / `*.vcf.gz` / 大矩阵（均在 `tmp/`，已 gitignore）。
3. **没有**把 Entrez 研究（`GSE106337`）强行映射到 Solyc。
4. **没有**改 `PROJECT_STATE.md` / `data/canonical/`。
5. **改了** `scripts/sandbox/norm_bench/evaluate.py`：`_run_loso` 现在对
   "留出后训练集只剩一类"的折记为 NaN 并跳过，而不是抛异常。
   这是通用健壮性修复（真实数据里必然遇到），有测试覆盖。

---

## 8. 复现

```powershell
# 审计（我的通道）
python scripts/sandbox/real_geo/fetch_geo_tomato_matrices.py --audit-only
# FTP 备用抓取
python scripts/sandbox/real_geo/ftp_fetch_geo_archives.py --skip-mb 40
# 真实 LOSO（消费 per_study/*.matched.tsv.gz）
python scripts/sandbox/real_geo/run_real_loso.py
```

---

## 9. 给 T05 红队的旁证

1. **GEO 补充文件布局不可假设**：8/8 全是归档成员，按 `suppl/GSM*` 拼 URL 会 100% 404。
2. **HTTPS 到 NCBI 会间歇性降到零吞吐**，同时 FTP:21 可用 → 云端下载需回退通道。
3. **featureCounts 输出带 `#` 程序横幅**，直接 `pd.read_csv` 会把横幅当表头
   （`GSE200978` 首次解析失败的真正原因，已修）。
