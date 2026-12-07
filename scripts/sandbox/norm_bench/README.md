# `scripts/sandbox/norm_bench/` — 跨研究标准化统一沙箱

T03 Part B 的实现。所有方法实现同一接口，在同一套合成队列上跑
**同研究随机切分（inflated） vs 跨研究留一 LOSO（true generalization）** 两种协议，
用 Macro-F1 跌幅暴露"看起来很强、实际泛化崩掉"的方法。

报告：`tasks/inbox/T03_norm_sandbox/REPORT_NORM_SANDBOX.md`
指标：`tasks/inbox/T03_norm_sandbox/benchmark_sim_summary.csv`

## 快速开始

```bash
# 在仓库根目录
python scripts/sandbox/norm_bench/run_benchmark.py

# 全部测试（防泄露 33 项 + v2 回归 11 项）
pytest tests/ -v
```

## 接口

```python
class CrossStudyNormalizer:
    name: str
    requires_test_batch: bool   # True = 不能做 n=1 单样本推断
    requires_pairing: bool      # True = 需要跨研究配对样本

    def fit(self, X_train, meta_train): ...
    def transform(self, X_test, meta_test=None): ...
```

`X` 是 `(样本 × 基因)` 的正值表达矩阵；`meta` 至少含 `study` / `label` / `sample_id`。

**尺度约定（v2）**：B 组全部方法在 `log2(X + 1)` 上拟合与变换。
TPM 是重尾分布，线性尺度下极少数超高表达基因会主导均值/方差与 RUVg 的 SVD，
对 A 组（本身已在 log 或秩空间）不公平。见 `REPORT_NORM_SANDBOX.md` §10.2。

## 方法清单

### A 组：严格零泄露单样本（主线候选）

| 名称 | 类 | 机制 |
|---|---|---|
| `raw_log2_tpm` | `RawLog2TPM` | `log2(TPM+1)` 裸基准 |
| `yugene` | `YuGene` | 单样本累积分位占比 → [0,1] |
| `tsp_rank` | `TSPRank` | 单样本内部百分位秩 → [0,1] |
| `upc_approx` | `UPCApprox` | ***近似***：UPC 的秩尺度行为，非原版 |

### B 组：跨研究对齐压力测试基线

| 名称 | 类 | 需要测试批 | 需要配对 |
|---|---|---|---|
| `qn_target` | `QNTarget` | 否 | 否 |
| `tdm` | `TDM` | **是** | 否 |
| `fsqn` | `FSQN` | **是** | 否 |
| `combat_addon` | `ComBatAddon` | **是** | 否 |
| `ruvg_seg` | `RUVgSEG` | 否 | 否 |
| `pxn_paired` | `PXNPaired` | — | **是（本基准不可用）** |
| `pxn_nopair` | `PXNNoPair` | — | **是（本基准不可用）** |

`pxn_*` 会抛 `MethodUnavailable`：PXN 需要跨平台配对样本，而本队列零样本重叠。
这是 Part A 的结论，不是偷懒——见 `tasks/inbox/T03_pxn_verification/REPORT_PXN.md`。

## 模拟队列的几何

`simulate_cohort()` 构造：

- **Cramér's V 调参到 0.82**（番茄实测值），用二分搜索命中目标；
- **10% 的基因**带基因×研究特有的协议偏移（不可恢复，压低上限）；
- **10% 全局协议偏移**（`log2(1.1)`），在文库归一化**之后**施加——秩类单样本方法免疫，`log2` 裸基准不免疫；
- **零样本重叠**：各研究绝不共享样本，所以 LOSO 是真泛化测试；
- 每个基因型至少在 2 个研究出现，保证 LOSO 可评分。

## 两个已知局限

1. **`upc_approx` 不是真 UPC。** 原版 `SCAN.UPC` 需要探针级 GC/长度注释做双成分混合模型；
   公共基因级矩阵没有探针 GC。这里实现的是 UPC 被使用时的**秩尺度行为**（逐样本单调压到 (0,1)），
   报告中一律标注为近似，不与原版论文数值比较。
2. **`ruvg_seg` 是 numpy 实现**（对照基因的 SVD，即 RUVg 的核心步骤），
   未直接调用 `RUVSeq`。这样基准可离线、确定性运行；R 侧交叉验证见
   `r_crosscheck.R` + `run_r_crosscheck.py`（T06 已实测 `r = 1.0`）。

## R 交叉核对（T06）

```bash
python scripts/sandbox/norm_bench/run_r_crosscheck.py
```

同一队列、同一组对照基因，分别跑 numpy 版与 `RUVSeq::RUVg`，比较调整后矩阵。
结果 `r = 1.0`、`max|Δ| = 0`——两者都在做同一个正交投影，**投影算子唯一**，
所以是代数必然而非巧合。该核对验证**实现忠实性**，不验证**方法有效性**。

## 多分类器统计强化（T06）

```bash
python scripts/sandbox/norm_bench/run_multiseed.py            # 10 种子 x 3 分类器
```

输出 `norm_v2_multiseed_summary.csv`：每个 (方法, 分类器) 的 LOSO 均值/种子间 sd，
以及**配对 Wilcoxon** 对裸基线的 p 值。

> 区分两种 sd：Part B v2 报的是**折间** sd（0.25–0.33，"哪个研究被留出"影响大），
> 这里是**种子间** sd（0.05–0.15，平均泛化水平更稳定）。两者不是同一件事。

## 真实矩阵直连（T06）

```bash
python scripts/sandbox/norm_bench/run_real_matrix.py --smoke   # 自造 TSV.GZ 冒烟
python scripts/sandbox/norm_bench/run_real_matrix.py \
    --matrix /scratch/out/tomato_task4_tpm_matrix.tsv.gz \
    --manifest data/manifests/tomato_task4_cultivar_leaf_v1.csv --task task4
```

自动识别行列方向、按 manifest `gsm` 对齐；`--task task2` 用 `tissue_v2` 作标签、
`--task task4` 用 `canonical_cultivar`；`--exclude-mutants` 剔除工程/突变体样本。
所有被丢弃的样本与基因记入 `dropped`，不静默。

## 目录

```
norm_bench/
├── __init__.py           # 公共导出
├── base.py               # CrossStudyNormalizer 抽象基类
├── simulate.py           # 合成队列 + Cramér's V
├── methods_a.py          # A 组四种
├── methods_b.py          # B 组六种（含 PXN 不可用桩）
├── evaluate.py           # inflated / LOSO 协议 + 单样本不变性探针
├── run_benchmark.py      # 单种子基准，写 tasks/inbox/T03_norm_sandbox/
├── run_multiseed.py      # 10 种子 x 3 分类器 + Wilcoxon（T06）
├── r_crosscheck.R        # Bioconductor RUVg 参考实现（T06）
├── run_r_crosscheck.py   # 驱动 Python/R 对比（T06）
├── run_real_matrix.py    # 真实 TPM 矩阵直连（T06）
└── README.md
```
