# T03 任务单：PXN 验证产物归档 + 零重叠跨研究标准化沙箱（Literature-Aligned v2）

- **Task ID**: `T03_pxn_and_norm_sandbox`
- **Owner**: Secondary PC (`pc-20240723nbsk` — DeepSeek Harness / Qwen / Zcode)
- **Reviewer / Verifier**: Laptop Orchestrator (`laptop-4g54j6lm` — Antigravity)
- **前置参考**:
  - 71 篇核验文献调研报告：`docs/01_methodology_literature_survey_verified.md`
  - 核验 DOI 索引：`docs/verified_papers.json`
  - 清洗后番茄数据集与标签字典：`data/canonical/tomato_samples_clean.csv`、`data/canonical/tomato_label_map.tsv`

---

## Part A：立即归档已跑完的 PXN 验证结果（优先！）

你已经在另一台电脑的 DeepSeek Harness 里跑通了 **PXN (`10.64898/2026.05.11.724309`)** 验证。请先按黑板协议把已有成果整理入库并推送到 GitHub，让笔记本总控完成验真：

1. 创建目录：`tasks/inbox/T03_pxn_verification/`
2. 在该目录放入：
   - `REPORT_PXN.md`：包含以下必填核验项：
     1. **官方代码/数据来源核查**：是否找到官方 GitHub/Zenodo 仓库或公开代码，精确 URL 与 commit/版本；若为按论文复现，明确声明。
     2. **输入数据结构与硬约束**：是否要求跨平台/跨研究**配对样本**（或连通桥接链 `[AB, BC]`）？在**零共享样本 (`No pairing`)** 模式下实际报错还是静默降级？
     3. **Toy/实测复现指标**：给出 exact 命令、运行环境、耗时、与论文对照误差（MSE / Pearson r / 分类 Macro-F1），以及**有配对 vs 去配对 (`No pairing`)** 对比数值。
     4. **对 PhytoAnchor 的工程结论**：PXN 应定位为「负对照 / 有桥接对比基线」还是「主线可用组件」。
   - `summary.json`：机器可读的指标字典（供 `scripts/verify/` 自动检查）。
   - 可复现脚本（放入 `scripts/sandbox/pxn_verify/`，**不要**把 >20 MB 的大中间数据提交进 Git，大文件放 `.gitignore` 忽略目录或记录下载链接/SHA256）。
3. 提交并推送到 GitHub `main`（或独立分支 `feat/T03-pxn`）。

---

## Part B：跨研究标准化统一沙箱（按 71 篇核验文献修正版）

根据 `docs/01_methodology_literature_survey_verified.md`（Q1 & 交付物一）的严格数学结论，**我们修正了早期对 `Rank-In` 的误判**（`Rank-In` Step 3 依赖类均值减法与联合 SVD，不是真正的零泄露 `n = 1` 方法）。请在 `scripts/sandbox/norm_bench/` 下实现统一评测接口：

```python
class CrossStudyNormalizer:
    name: str
    requires_test_batch: bool   # True 表示不可做 n=1 单样本推断
    requires_pairing: bool      # True 表示需要跨研究配对样本

    def fit(self, X_train, meta_train): ...
    def transform(self, X_test, meta_test=None): ...
```

### 必须纳入的两组方法（严禁测试集标签泄露）

1. **A 组：数学严格可用的零泄露单样本 (`n = 1`) 方法（主线候选）**
   - `raw_log2_tpm`：`log2(TPM + 1)` 裸基准（`Van et al. 2024` 证明在高度异质多研究汇总中常跑赢复杂批次校正）
   - `yugene`：`YuGene`（2014，`10.1016/j.ygeno.2014.03.001`）单样本累积表达占比变换 `[0, 1]`
   - `tsp_rank`：单样本内部百分位秩 / Top-Scoring Pairs (TSP) 相对基因对特征
   - `upc_approx_or_r`：`UPC`（Bioconductor `SCAN.UPC` 2013，`10.1073/pnas.1305823110`）单样本 GC/长度双成分激活概率（若 R 环境已就绪优先调用原包）
2. **B 组：跨研究对齐压力测试基线（用于实证演示高 Cramér's V = 0.822 下的退化边界）**
   - `qn_target`：冻结训练集目标分位数映射（`QN-Target`）
   - `tdm`：`TDM`（2016，`10.7717/peerj.1621`）测试队列分布匹配
   - `fsqn`：`FSQN`（2018，`10.1093/bioinformatics/bty026`）逐特征分位数匹配
   - `combat_addon`：`bapred::combatbaaddon`（或 Python 等价冻结经验贝叶斯 addon，无 `mod`）
   - `ruvg_seg`：基于植物稳定基因子集（`Klepikova 2026` SEG 思路）的 `RUVg` 冻结投影对照
   - `pxn_nopair` / `pxn_paired`：Part A 验证的 PXN 基线

### 验收门槛（必须通过 `pytest`）

1. **防泄露单元测试 (`tests/test_no_leakage.py`)**：
   - 构造合成高混杂多研究矩阵（模拟番茄 `Cramér's V ≈ 0.82` + 10% 跨协议偏移 + 零重叠未见研究）；
   - 验证 A 组方法满足 **严格单样本不变性**：`transform(X_test[:1])` 与 `transform(X_test)[:1]` 数值差 `< 1e-12`；
   - 验证所有方法在 `fit()` 阶段绝不接触 `X_test` 与 `y_test`。
2. **模拟基准输出**：
   - 输出 `tasks/inbox/T03_norm_sandbox/benchmark_sim_summary.csv` 与 `REPORT_NORM_SANDBOX.md`，展示所有方法在 **同研究随机切分 (inflated)** vs **跨研究留一 LOSO (true generalization)** 下的 Macro-F1 跌幅。

---

## 交付清单

- `tasks/inbox/T03_pxn_verification/REPORT_PXN.md`
- `tasks/inbox/T03_pxn_verification/summary.json`
- `scripts/sandbox/norm_bench/` + `tests/test_no_leakage.py`
- `tasks/inbox/T03_norm_sandbox/benchmark_sim_summary.csv`
