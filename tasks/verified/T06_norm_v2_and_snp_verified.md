# T06 深度代码审计与验收单（VERIFIED）

- **验收方**：Laptop Orchestrator (`laptop-4g54j6lm`)
- **提交方**：DeepSeek Harness (`pc-20240723nbsk`, commit `aa85e86`)
- **验收时间**：2026-12-07
- **验收结论**：**PASS / VERIFIED（附 1 条云端接真实 VCF 前必须修复的关键接口问题）**

---

## 1. 逐文件审阅与核验要点

已核阅 `tasks/inbox/T06_norm_v2_and_snp/REPORT_T06.md`、`norm_v2_multiseed_summary.csv`、`ruvg_crosscheck.json`、`snp_sim_summary.json`，以及核心源码 `scripts/sandbox/rna_snp/vcf_fingerprint.py`、`scripts/sandbox/norm_bench/r_crosscheck.R`、`run_r_crosscheck.py`：

1. **10 种子 × 3 分类器统计强化（极其诚实、审稿人级严谨）**：
   - `FSQN` 与 `ComBat-addon` 在 `LogisticRegression` / `LinearSVC` / `NearestCentroid` 三个分类器下均显著劣于裸基线（`p = 0.002–0.004`），结构性失效判决彻底钉死。
   - `RUVgSEG` 在 LogReg/LinearSVC 下显著有害（`p = 0.002–0.010`，`−0.19` 到 `−0.26`），且 `r_crosscheck.R` 独立调用 Bioconductor `RUVSeq 1.48.0::RUVg(isLog=TRUE)` 测得 `r = 1.0, max|Δ| = 0.0`（正交投影代数必然），证实实现完全忠实。
   - **科学口径重要纠偏**：10 种子下 `tsp_rank` / `upc_approx` 未达显著（`p = 0.084–0.131`），仅 `tdm`（需整批）与 **`qn_target`（log2 尺度下支持 `n = 1` 单样本不变性！）**在 LogReg/LinearSVC 下显著优于裸基线（`p = 0.016–0.049`）——正式收回单种子下“秩方法显著优于裸基线”的提法，并将 **`qn_target` (log2 冻结分位数)** 纳入主线 `n = 1` 候选池！
2. **RNA-SNP 双 Tier 引擎验收通过（62 passed / 11 skipped）**：
   - 主动修复了 2 个真实高危 bug（纯合参考 `alt_depth=0` 误删 + 误标邻居连带误报加入比值门限 `≥ 3.0` + 迭代剔除），合成队列误标 recall = precision = 1.0，剔除后跨研究 1-NN 达 **100%**；
   - 无参 k-mer 降级原型（9 样本 × 50k reads，3 品种防退化）同系 0.0016 vs 异系 1.4215，验证了无参降级路线可行性。
3. **偏差说明认可**：`TestTSPRankTies` 保留在 `tests/test_methods_v2.py` 职责划分更清晰，无需挪动。

---

## 2. 深度审计揪出的 1 条真实数据接口关键陷阱（进真实 FASTQ/VCF 前必修！）

- **[P0 接口不匹配] `01_run_sample_worker.sh` 的 `bcftools call -mv` 不输出纯合参考 (`0/0`) 位点**：
  - 当前 `scripts/cloud/01_run_sample_worker.sh` 使用 `bcftools call -mv`（`-v` 仅输出与参考基因组的变异位点）。
  - 真实番茄数据中，若 M82 在位点 X 为 `1/1`（VCF 有记录），而 Moneymaker / Heinz 1706 为 `0/0`（`-mv` 静默不输出），`vcf_fingerprint.py` 的 `cover >= 0.6` 会把所有**品种特异诊断位点**当缺失（`NaN`）滤掉！
  - **修复方案（在 `T07b` 迷你实跑与 `T05` 上云前落实）**：
    - 方案 A（推荐）：`bcftools call -m` 改输出 **gVCF（`-g 10`）**，或对同批次所有样品先 `bcftools isec / concat` 汇总候选变异位点列表 `cohort_sites.tsv`，再用每样本 `cds.bam` 做一次极快的定向 `bcftools mpileup -T cohort_sites.tsv | bcftools call -m`（不加 `-v`），确保每个样本在所有候选多态位点上都完整输出 `0/0` / `0/1` / `1/1` 与真实 `AD/DP`！
    - 方案 B（补强 `vcf_fingerprint.py`）：兼容读取 gVCF 块或接受一个 `depth_at_sites.tsv` 辅助表，把“有深度覆盖 (`DP >= 10`) 但未报变异”的位点显式回填为 `0/0`。
