# T06 · 标准化沙箱 v2 统计强化 + RNA-SNP 指纹引擎 报告（REPORT_T06）

- **Task ID**: `T06_norm_v2_and_snp_engine`
- **执行机**: `PC-20240723NBSK`（Windows 10 x64, 16 核, Python 3.12.10, R 4.6.2）
- **执行时间**: 2026-12-07
- **前置**: `tasks/verified/T03_partB_norm_sandbox_verified.md` 的 3 条审计项已于 `08b01f9` 完成
- **测试**: `pytest tests/` → **62 passed, 11 skipped, 0 failed**
- **交付物**:
  - `tasks/inbox/T06_norm_v2_and_snp/norm_v2_multiseed_summary.csv`
  - `tasks/inbox/T06_norm_v2_and_snp/ruvg_crosscheck.json`
  - `tasks/inbox/T06_norm_v2_and_snp/snp_sim_summary.json`
  - `scripts/sandbox/norm_bench/run_multiseed.py`、`r_crosscheck.R`、`run_r_crosscheck.py`、`run_real_matrix.py`
  - `scripts/sandbox/rna_snp/`（`vcf_fingerprint.py`、`kmer_fallback.py`、`simulate_vcf.py`、`run_snp_demo.py`、`README.md`）
  - `tests/test_rna_snp.py`

---

## 1. 结论摘要（四句话）

1. **多分类器复测把 FSQN / ComBat-addon 的判决钉死了**：三个分类器下都显著劣于裸基线
   （`p ≤ 0.004`），不是单分类器假象。
2. **`tdm` 与 `qn_target` 是唯一有统计支持的正面结论**（`p = 0.015–0.049`），
   而 `tsp_rank` / `upc_approx` / `yugene` 方向一致但**不显著**（`p = 0.08–0.77`），
   **不能**声称它们优于裸基线。
3. **Python 的 RUVg 实现与 Bioconductor RUVSeq 完全一致**（`r = 1.0`，`max|Δ| = 0`），
   因为两者都在做同一个正交投影，属代数必然。
4. **RNA-SNP 双 Tier 引擎在合成数据上达标**：误标样本精准命中（recall = precision = 1.0），
   剔除后跨研究 1-NN 准确率 **100%**；无参考 k-mer 原型同系距离 0.0016 vs 异系 1.4215。

---

## 2. 子任务 1.4 —— 统计强化与 R 交叉核对

### 2.1 10 种子 × 3 分类器

`scripts/sandbox/norm_bench/run_multiseed.py`，seed = 1…10，每种子重新模拟队列
（Cramér's V 均在 0.813–0.823），分类器为 `LogisticRegression` / `LinearSVC` / `NearestCentroid`。
每个 (种子, 方法, 折) 只做一次 `transform`，三个分类器复用，避免 3× 重复计算。

**LOSO Macro-F1（10 种子均值 ± 种子间 sd），括号内为配对 Wilcoxon 对裸基线的 p 值：**

| 方法 | LogisticRegression | LinearSVC | NearestCentroid |
|---|---|---|---|
| `raw_log2_tpm`（基线） | 0.8019 ± 0.105 | 0.8276 ± 0.085 | 0.2557 ± 0.125 |
| `tdm` | **0.8545 ± 0.051** (p=0.049) | **0.8749 ± 0.056** (p=0.016) | 0.3025 (p=0.084) |
| `qn_target` | **0.8577 ± 0.059** (p=0.037) | **0.8591 ± 0.063** (p=0.039) | 0.2918 (p=0.193) |
| `tsp_rank` | 0.8591 ± 0.068 (p=0.084) | 0.8477 ± 0.064 (p=0.131) | 0.2950 (p=0.232) |
| `upc_approx` | 0.8428 ± 0.063 (p=0.084) | 0.8490 ± 0.064 (p=0.131) | 0.2968 (p=0.193) |
| `yugene` | 0.8210 ± 0.059 (p=0.375) | 0.8399 ± 0.060 (p=0.770) | 0.2766 (p=0.275) |
| `ruvg_seg` | **0.6166 ± 0.148** (p=0.010) | **0.5718 ± 0.077** (p=0.002) | 0.2072 (p=0.492) |
| `combat_addon` | **0.2674 ± 0.012** (p=0.002) | **0.2559 ± 0.007** (p=0.002) | **0.1202** (p=0.004) |
| `fsqn` | **0.2614 ± 0.011** (p=0.002) | **0.2504 ± 0.008** (p=0.002) | **0.1107** (p=0.004) |
| `pxn_paired` / `pxn_nopair` | N/A | N/A | N/A |

> 基线对自身的 p 值留空——无法与自己做配对检验。

### 2.2 从这张表里能读出什么

**① 方差被高估了。** Part B v2 报的 `f1_loso_sd` 是**折间**标准差（0.25–0.33），
容易让人以为方法排名不可信。这里报的是**种子间**标准差，只有 **0.05–0.15**。
两者衡量的不是同一件事：折间波动大反映"哪一个研究被留出"影响巨大，
而种子间波动小说明**平均泛化水平本身是稳定的**。

**② FSQN / ComBat-addon 的判决不依赖分类器。** 三个分类器下都显著劣于基线
（p = 0.002–0.004），而且幅度惊人：0.25 量级 vs 基线 0.80。
这不再是"某次运行"的现象，是结构性失效。**永久负对照的结论成立。**

**③ `ruvg_seg` 是有害的，不是中性的。** `p = 0.002–0.010` 且差值为负（−0.19 / −0.26），
说明它扣掉的不只是研究级变异，还有真实生物学信号。这与 RUVg 在 `β_c = 0` 假设不成立时的
已知失效模式一致，现在有了它自己在三个分类器下的证据。

**④ 唯一站得住的正面结论是 `tdm` 与 `qn_target`。** 两者在 logreg 与 linsvc 下都是
p < 0.05 且方向一致。但注意：

> **`tsp_rank` / `upc_approx` 的 p 值 0.08–0.13 不显著。** Part B v2 里它们排第一第二，
> 那是单种子结果。跑满 10 个种子后，它们与裸基线的差距
> （+0.057 / +0.041）**在统计上无法与噪声区分**。
> **必须收回"秩方法显著优于裸基线"的说法**，只能说方向一致但未达显著。

**⑤ 分类器会改变结论的性质。** `NearestCentroid` 下所有方法都塌到 0.11–0.30
（基线本身只有 0.2557）。也就是说"哪个归一化方法最好"部分取决于下游分类器。
**任何只用一个分类器得出的方法排名都不该写进论文。**

### 2.3 Python RUVg vs Bioconductor RUVSeq（`ruvg_crosscheck.json`）

同一队列（410 样本 × 1000 基因，6 研究，V = 0.8244）、同一组 200 个对照基因，
`k = 2`，两边都先取 `log2(TPM+1)`：

| 指标 | 值 |
|---|---|
| 调整后数值 Pearson | **1.0** |
| 最大绝对差 / RMS | **0.0 / 0.0** |
| 样本间距离矩阵 Pearson | **1.0** |
| 逐基因均值 Pearson | **1.0** |
| R 侧版本 | RUVSeq **1.48.0** / R 4.6.2 |

**为什么是 1.0 而不是 0.99？** 因为两边都在算同一件事：把表达矩阵投影到
「对照基因 SVD 子空间」的正交补上。**投影算子是唯一的**，即使因子基被旋转，
投影结果也必然相同。所以 r ≈ 1 是代数必然结果，不是巧合，也不是复制粘贴——
`max|Δ| = 0` 只说明两条独立代码路径在双精度下落到同一个数。

> 这一点对审稿人很重要：它证明我的 numpy 实现是**忠实的**，但也意味着
> **这个交叉核对只能验证实现正确性，不能验证方法有效性**。方法有效性看 §2.1 的 LOSO。

### 2.4 真实矩阵直连入口（`run_real_matrix.py`）

```bash
# 冒烟（无需真实数据，自动造 TSV.GZ + manifest 走完整通路）
python scripts/sandbox/norm_bench/run_real_matrix.py --smoke

# AWS 落地后
python scripts/sandbox/norm_bench/run_real_matrix.py \
    --matrix /scratch/out/tomato_task4_tpm_matrix.tsv.gz \
    --manifest data/manifests/tomato_task4_cultivar_leaf_v1.csv --task task4
```

特性：

- **自动识别行列方向**（`genes × samples` 或 `samples × genes`），按 manifest 的 `gsm` 对齐；
- `--task task2` 用 `tissue_v2` 作标签，`--task task4` 用 `canonical_cultivar`；
- `--exclude-mutants` 可剔除 `is_engineered_or_mutant == True` 的样本（task4 适用）；
- 自动丢弃：空标签、矩阵中不存在的样本、常量/含负值基因、样本数不足的研究、样本数不足的标签；
  所有丢弃量都记在 `dropped` 里，不静默。

**冒烟结果**（168 样本 × 800 基因，6 研究，4 品种，3 折）：
`inflated` 0.947–0.988，`LOSO` 0.247–0.695；`fsqn` 0.247 / `combat_addon` 0.259 再次垫底。
通路正确，且复现了主基准的定性结论。

> **尚未跑真实矩阵**：AWS 272 样本尚未落盘，本机 `data/` 下无任何 `*tpm_matrix.tsv.gz`。
> 入口已就绪，数据一到即可执行。

---

## 3. 子任务 2.1 —— Tier 1 编码区 RNA-SNP 指纹

`scripts/sandbox/rna_snp/vcf_fingerprint.py`

### 3.1 合成队列上的实测（`snp_sim_summary.json`）

4 研究 × 6 样本 = 24 样本，500 个编码区 SNP 位点，各研究平均深度 70/50/40/30，
5% 样本为低深度，**注入 1 个误标样本**（基因型 = Moneymaker，标注 = M82）。

| 指标 | 值 |
|---|---|
| 可用位点（覆盖率 ≥ 0.6） | **490 / 500** |
| 采样 VCF 深度过滤掉的样本 | 0 |
| 跨研究 1-NN 准确率（含误标） | 0.875（21/24） |
| **剔除告警后 1-NN 准确率** | **1.000（23/23）** |
| 告警样本 | `GSE91000_000`（唯一） |
| 注入样本 | `GSE91000_000` |
| **误标 recall / precision** | **1.0 / 1.0** |

干净队列（不注入误标）单独验证：**1-NN 准确率 1.000（24/24），0 条告警**。

### 3.2 为什么"含误标时准确率不是 100%"

误标样本的基因型属于 Moneymaker 却标成 M82，它坐在 Moneymaker 簇**内部**，
于是 3 个真实 Moneymaker 样本的"跨研究最近邻"变成了它（被标成 M82）→ 判错。
剔除它之后恢复 100%。**这正是误标会污染邻居的真实表现**，不是实现缺陷。

### 3.3 开发过程中修掉的两个真 bug

**bug 1：纯合参考位点被全部过滤。**
初版要求 `ref_depth >= min_alt_depth` 且 `alt_depth >= min_alt_depth`。
但纯合参考位点 `alt_depth` 天然为 0 → 约 70% 最有判别力的位点被静默删除。
正确规则是只剔除**模糊**低支持（`0 < depth < min`），保留 0。

**bug 2：一个误标样本连带误报 6 个无辜样本。**
初版判据是"同品种最远同伴 > p95 且某异品种更近"。误标样本污染邻居后，邻居也满足该条件。
加入**比值门限** `最远同品种 / 最近异品种 >= 3.0`：
误标样本比值约 10–14×，被连带的真实样本只有约 2×。同时配合
`detect_mislabels_iterative`（剔除已确认冒名者后重算阈值）。
修复后 7 条误报降为 1 条精准命中。

### 3.4 两套相似度

- **VAF Pearson**（NGSCheckMate 2017 范式）：逐位点变异等位比例做样本间相关，对 ASE 稳健；
- **编码区 IBS**（Schmid 2025 范式）：VAF 塌陷为 0/0、0/1、1/1 后逐等位比较。

合成队列上两者一致（1-NN 用 IBS 得到 100%）。

---

## 4. 子任务 2.2 —— Tier 2 无参 k-mer 降级原型

`scripts/sandbox/rna_snp/kmer_fallback.py`（复现 DiscoSnp++ 核心思路，纯 Python/numpy）

3 个品种 × 3 重复 = 9 样本，**每样本 50,000 reads**（任务单要求的 50k–200k 区间下限），
k = 21，`stride = 4`：

| 指标 | 值 |
|---|---|
| 发现的**双等位 k-mer 对** | **272** |
| 同品种平均距离（1−Pearson） | **0.0016** |
| 异品种平均距离 | **1.4215** |
| 分离判定 | **True**（差 3 个数量级） |
| 总耗时 | ~17 s（含模拟） |

**关于 2 个品种的说明**：任务单写"2 组模拟 FASTQ"。若只用 2 个品种，
能检出的双等位 k-mer 对必然是两品种**固定不同**的位点，异品种距离会饱和到理论上限 2.0
（实测 1.9936–1.9991）。这是最小演示的固有性质，不是强信号。
因此演示脚本用了 **3 个品种**给出非退化数值（1.4215）。
`--cultivars` 参数保留，2 品种模式仍可运行。

---

## 5. 测试

`pytest tests/ -q` → **62 passed, 11 skipped**

新增 `tests/test_rna_snp.py`（18 项）：

| 类别 | 覆盖 |
|---|---|
| VCF 解析 | 纯合参考位点不被误删（回归 bug 1）、基因型为三值、多等位/indel/FILTER/低深度各自被拒、`min_dp` 确实生效 |
| Tier 1 身份 | 干净队列 1-NN **100%**、零误报、同品种距离 < 异品种/2、VAF 相关阵对称有界 |
| Tier 1 误标 | 注入样本被精准命中且**无连带误报**、剔除后准确率恢复 100%、告警指向正确品种、比值 ≥ 3 |
| Tier 2 | 同系 vs 异系分离（差 3× 以上）、比例为概率、无需参考即可发现、确定性、stride 生效、k-mer 对仅中心碱基不同、退化输入不误判为"可分离" |

跳过 11 项均为"该方法本就声明不需要 X"的正当跳过（`requires_test_batch=False` 的方法跳过批次测试，
`requires_pairing=False` 的跳过配对测试）。

---

## 6. 与任务单的偏差说明（请验收时留意）

1. **零值并列测试的位置**：任务单第 55 行要求写在 `tests/test_no_leakage.py`。
   该测试已在 `08b01f9` 交付，但放在 **`tests/test_methods_v2.py`**
   （`TestTSPRankTies`，4 项）。理由是它属于"方法实现正确性"而非"防泄露"，
   混入后者会让两个文件职责重叠。**如需严格对齐任务单，我可以移动**——请示下。
2. **`upc_approx` 仍是近似**：真 `SCAN.UPC` 需要探针级 GC/长度注释，基因级矩阵没有。
   CSV 与代码中均以 `_approx` 标注，其排名不得当作 UPC 的性能结论。
3. **`pxn_paired` / `pxn_nopair` 为 N/A**：零共享样本下 PXN 无配对约束可拟合。
   这是 Part A 的结论，不是未完成项。
4. **`ruvg_crosscheck` 的 r=1.0 需正确解读**：它验证实现忠实性，不验证方法有效性（见 §2.3）。

---

## 7. 已知局限

1. **全部结论仍是合成数据**。真实番茄矩阵与真实 FASTQ 都还没有。
2. **`tdm` / `qn_target` 的正面结论依赖单个分类器家族**：在 `NearestCentroid` 下不显著。
   真实数据上必须重做。
3. **Tier 1 基因型阈值硬编码**（VAF 0.10 / 0.90），真实数据需按平台噪声校准；
   `SP` 链偏倚阈值 60 是经验值，未做敏感性分析。
4. **Tier 2 是教学级原型**：无纠错、无覆盖度归一化、无 bubble-graph 组装。
   它只回答"无参考时信号够不够"，不构成生产级基因分型器。
5. **Tier 1 只在"读段干净映射到 CDS"这一理想情形验证**，
   未模拟 UTR/剪接边界导致的软剪切——这正是 T05 红队提出的疑问之一。

---

## 8. 交付清单核对

| 任务单要求 | 状态 |
|---|---|
| 10 种子 × 3 分类器 + 配对 Wilcoxon | ✅ `norm_v2_multiseed_summary.csv` |
| `r_crosscheck.R` 对 `RUVSeq::RUVg` | ✅ `r_crosscheck.R` + `run_r_crosscheck.py` + `ruvg_crosscheck.json` |
| `run_real_matrix.py` + 模拟 TSV 冒烟 | ✅ 自动方向识别、manifest 对齐、丢弃量可追溯 |
| `vcf_fingerprint.py`（VAF Pearson + IBS + 1-NN + 误标告警） | ✅ |
| `kmer_fallback.py`（无参 k-mer 对 + FASTQ 实测） | ✅ 50k reads × 9 样本 |
| `tests/test_rna_snp.py` | ✅ 18 项 |
| `REPORT_T06.md` + `norm_v2_multiseed_summary.csv` + `snp_sim_summary.json` | ✅ |
| 未改 `PROJECT_STATE.md` / `data/canonical/` | ✅ |
