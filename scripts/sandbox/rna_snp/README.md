# `scripts/sandbox/rna_snp/` — RNA-SNP 遗传指纹引擎

T06 子任务 2 的实现。对接 `scripts/cloud/01_run_sample_worker.sh` 产出的每样本
`<GSM>_coding_snps.vcf.gz`（含 `FORMAT/AD`、`FORMAT/DP`）。

## 两个 Tier

| Tier | 模块 | 适用 | 输入 |
|---|---|---|---|
| **1** | `vcf_fingerprint.py` | 有参考基因组（番茄 ITAG4.0） | 每样本编码区 SNP VCF |
| **2** | `kmer_fallback.py` | **无参考**的小众物种 | 原始 FASTQ 读段 |

## Tier 1：`vcf_fingerprint.py`

```bash
python scripts/sandbox/rna_snp/vcf_fingerprint.py \
    --vcfs 'vcf/*.vcf.gz' \
    --meta data/manifests/tomato_task4_cultivar_leaf_v1.csv \
    --out tasks/inbox/T06_norm_v2_and_snp/snp_tier1
```

### 过滤规则

- 仅保留**双等位 SNP**（`REF`/`ALT` 均为单碱基，`ALT` 无逗号）；
- `FILTER` 必须为 `PASS`（可关）；
- `DP >= --min-dp`（默认 10；低深度敏感性用 5）；
- **低支持位点**：`0 < alt_depth < min_alt_depth` 或 `0 < ref_depth < min_alt_depth` 剔除。
  注意纯合参考位点（`alt_depth == 0`）**必须保留**——它们是最有判别力的基因型信息，
  早期版本误把它们全部过滤掉，是本次修掉的一个真实 bug；
- 若 `FORMAT` 含 `SP`（bcftools 链偏倚 PHRED），`SP > --max-strand-bias` 剔除；
- 位点覆盖率低于 `min_site_coverage`（默认 0.6）的位点丢弃；
- 整份 VCF 无可用位点时**优雅降级**（该样本记入 `dropped` 并告警），不中止整体运行。

### 两套相似度

1. **VAF Pearson 相关阵**（NGSCheckMate 2017 范式）：对每个位点的变异等位比例做样本间相关，
   对等位特异表达（ASE）稳健；
2. **编码区 IBS 遗传距离**（Schmid 2025 范式）：VAF 塌陷为 0/0、0/1、1/1 后逐等位比较，
   `d = 1 - Σ(2-|Δg|) / (2N)`。

### 三个产出

- **跨研究 1-NN 准确率**：对每个样本，只在**其他研究**里找最近邻，再比对品种标注。
  这是唯一有意义的指标——同研究内最近邻会被研究/批次效应污染。
- **误标告警**：满足全部四条才告警（详见 `detect_mislabels` docstring）：
  1. 同品种最远同伴超过该品种 p95 距离；
  2. 有另一品种的样本比它更近；
  3. 那个异品种邻居本身落在同品种带内（`< p95`）；
  4. `最远同品种 / 最近异品种 >= 3.0`。

  第 4 条是关键：误标样本坐在别的品种簇**内部**，比值约 10×；
  而被它连带的真实样本只有约 2×。早期版本没有这条比值门限，
  一个注入的误标样本会连带误报 6 个无辜样本。
- **`detect_mislabels_iterative`**：剔除已确认的冒名者后重算阈值，分离真误标与连带受害者。

## Tier 2：`kmer_fallback.py`

```bash
python scripts/sandbox/rna_snp/kmer_fallback.py --reads 50000
python scripts/sandbox/rna_snp/kmer_fallback.py --reads 50000 \
       --cultivars M82 Moneymaker Micro-Tom     # 3 品种才有非退化分离度
```

复现 `DiscoSnp++` 的核心思路：不做比对、不用参考——

1. 直接从读段数 k-mer（`--k` 默认 21，按 `stride=4` 抽样以保持 Python 可跑）；
2. 找**双等位 k-mer 对**：两个 k-mer 仅在**中心碱基**不同，且两等位在队列中都达到 `min_total`、
   次等位比例不极端；
3. 每样本算等位比例 `c(k1)/(c(k1)+c(k2))`；
4. 以 1−Pearson 作距离，比较**同品种 vs 异品种**均值。

> **注意**：只有 2 个品种时，能检出的双等位对必然是两个品种**固定不同**的位点，
> 异品种距离会饱和到最大值 2.0。要看到真实分离度请给 3 个以上品种。

## 局限（务必读）

1. **Tier 2 是教学级原型**：无纠错、无覆盖度归一化、无 bubble-graph 组装。
   它回答的只是"无参考时信号是否足够做粗分离"，**不是**生产级基因分型器。
2. **全部结论来自合成数据**，未处理任何真实 FASTQ/VCF。
3. Tier 1 的 VAF 阈值（0.10 / 0.90）是硬编码的基因型界限，真实数据需按平台噪声率校准。
4. `SP` 链偏倚阈值 60 是经验值，未做敏感性分析。

## 测试

```bash
pytest tests/test_rna_snp.py -v
```

覆盖：VCF 解析与各条过滤、纯合参考位点不被误删、多等位/indel/FILTER 拒绝、
干净队列 1-NN 100%、误标样本精准命中且无连带误报、剔除后准确率恢复、
k-mer 对仅中心碱基不同、无参考可发现、同系 vs 异系分离、确定性。
