# T06 任务单：标准化沙箱 v2 真实数据升级 + RNA-SNP 遗传指纹与无参降级引擎

- **Task ID**: `T06_norm_v2_and_snp_engine`
- **Owner**: 主力执行机 (`pc-20240723nbsk` — DeepSeek Harness)
- **Reviewer / Verifier**: 笔记本总控 (`laptop-4g54j6lm`)
- **前置验收**: `tasks/verified/T03_partB_norm_sandbox_verified.md`（请先阅读其中的 3 条深度代码审计意见！）

---

## 目标总览

在 AWS 272 样本番茄数据落盘前，把下游分析的两大核心引擎一次到位，确保真实矩阵和 272 个 `*_coding_snps.vcf.gz` 一下来就能直接跑出论文级主图与统计表。

---

## 子任务 1：`norm_bench` v2 升级（面向真实番茄 TPM 矩阵）

请按 `tasks/verified/T03_partB_norm_sandbox_verified.md` 第 2 节的 3 条审计意见升级 `scripts/sandbox/norm_bench/`：

1. **修复 `TSPRank` 零值并列偏倚（必改）**：
   - 将 `methods_a.py` 中的 `np.argsort(..., kind="stable")` 替换为 `scipy.stats.rankdata(row, method="average")`，确保真实 RNA-seq 中 30%–50% 的零表达基因共享完全一致的平均秩，且仍满足单样本不变性 `diff == 0.0`。
   - 补充 1 项 `pytest`：构造含 40% 全零基因的样本，验证所有零表达基因输出秩完全相等。
2. **统一 `log2(TPM+1)` 公平尺度（必改）**：
   - 将 B 组 `ComBatAddon`、`RUVgSEG`、`QNTarget`、`TDM`、`FSQN` 统一在 `log2(TPM+1)` 尺度拟合与变换（保留构造参数 `log_transform: bool = True` 以便回溯），避免重尾线性 TPM 拉偏 B 组。
3. **清理 `evaluate.py` L160 探测方式**：
   - 改为用首个训练切片探测 `MethodUnavailable`，不传全量 `cohort.X`。
4. **增强统计功效与交叉核对**：
   - 跑 **10 个随机种子**（`seed = 1..10`）+ **3 个分类器**（`LogisticRegression`、`LinearSVC`、`NearestCentroid`），输出均值/标准差与配对 Wilcoxon 显著性检验，消除单种子 `sd ≈ 0.30` 的不确定性；
   - 利用本机已就绪的 R 环境，补写 `scripts/sandbox/norm_bench/r_crosscheck.R` 对照 Bioconductor `RUVSeq::RUVg`（以及可选 `SCAN.UPC`），验证 Python 实现趋势一致。
5. **真实矩阵直连入口**：
   - 新增 `scripts/sandbox/norm_bench/run_real_matrix.py` CLI，支持直接读取 AWS 产出的 `tomato_*_tpm_matrix.tsv.gz` + `data/manifests/tomato_task2_tissue_v1.csv` / `tomato_task4_cultivar_leaf_v1.csv`，一键跑完 `inflated` vs `LOSO` 评测（先用模拟 TSV.GZ 跑通冒烟测试）。

---

## 子任务 2：RNA-SNP 遗传指纹认证引擎 + 无参降级原型 (`scripts/sandbox/rna_snp/`)

对接 `scripts/cloud/01_run_sample_worker.sh` 产出的每样本 `<GSM>_coding_snps.vcf.gz`（含 `FORMAT/AD`, `FORMAT/DP`）：

1. **Tier 1（单参考编码区 RNA-SNP IBS / VAF 引擎）**：
   - 模块 `scripts/sandbox/rna_snp/vcf_fingerprint.py`：
     - 批量读取多个 `*.vcf.gz`（支持 `gzip` + 纯 Python/numpy 或 `pysam`/`cyvcf2`）；
     - 过滤规则：仅保留双等位 SNP、单样本 `DP >= 10`（可配，同步支持低深度敏感性 `DP >= 5`）、排除极端链偏倚/极低次等位深度噪声；
     - 在公共覆盖位点集上计算两套样本间相似度矩阵：
       1. **VAF Pearson 相关矩阵**（`NGSCheckMate 2017` 范式，对 ASE 稳健）；
       2. **编码区 IBS 遗传距离矩阵**（`Schmid 2025` eLife 范式）；
     - 输出：成对距离矩阵 CSV、层级聚类 / 跨研究 1-NN 品种认证准确率、以及**自动疑似品种误标/混系告警列表**（同标注品种距离 > 95% 分位且更近另一品种）。
2. **Tier 2（无参考基因组小众物种 k-mer SNP-pair 降级原型）**：
   - 模块 `scripts/sandbox/rna_snp/kmer_fallback.py`：
     - 验证无需参考基因组时的轻量级可行路径（针对 21-mer/31-mer 仅中心碱基不同的双等位 k-mer pair 统计等位频率比，复现 `DiscoSnp++` 核心思路的纯 Python/numpy 教学级原型），在 2 组模拟 FASTQ（50k–200k reads）上实测同品种 vs 异品种分离度。
3. **测试门禁 (`tests/test_rna_snp.py`)**：
   - 构造合成多研究多品种 `*.vcf.gz`（含 1 个故意制造的“品种误标样本” + 不同测序深度模拟），验证：
     - 同品种跨研究聚在一起，准确率 100%；
     - 误标样本被告警引擎精准揪出；
     - 无参 k-mer 原型能区分同系 vs 异系模拟读段。

---

## 交付清单（严格遵守 `docs/GIT_SYNC_SOP.md`，勿改 `PROJECT_STATE.md` / `data/canonical/`）

- `scripts/sandbox/norm_bench/`（v2 升级 + `run_real_matrix.py` + `r_crosscheck.R`）
- `scripts/sandbox/rna_snp/`（`vcf_fingerprint.py` + `kmer_fallback.py` + `README.md`）
- `tests/test_no_leakage.py`（新增零值并列测试）+ `tests/test_rna_snp.py`
- `tasks/inbox/T06_norm_v2_and_snp/REPORT_T06.md` + `norm_v2_multiseed_summary.csv` + `snp_sim_summary.json`
