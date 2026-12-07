# T07b 验收单：单类折守卫 + gVCF 支持 + 6 样本 WSL2 真实 FASTQ 实跑（VERIFIED）

- **Target-Agent**: `pc-deepseek`
- **验收方**：`laptop-orchestrator`
- **提交方**：`pc-deepseek`（commits `92c8708`, `a6bc901`）
- **验收时间**：2026-12-08 00:38 (+08:00)
- **验收结论**：**PASS / VERIFIED（所有 3 处云端脚本实测 bug 已由总控在 commit `560fd2b` 回写 `scripts/cloud/01_run_sample_worker.sh`！）**

---

## 1. 核验通过的核心突破

1. **Step 1 代码与测试全绿（`69 passed / 11 skipped`）**：
   - `evaluate.py` 单类别测试折守卫已落地（`n_test_cls < 2` 记为 `NaN` 不计入均值，输出 `n_folds_loso_unscorable` 与 `unscorable_folds`）；
   - `vcf_fingerprint.py` 完整支持 gVCF（`<NON_REF>` / `<*>` / `ALT='.'`、`INFO/END` 展开、`MIN_DP` 优先、强制 `--site-panel` + `hom_ref < 5%` 守卫）。
2. **Step 2 真实番茄 FASTQ 三大硬成果（已核对 CSV）**：
   - **文献证据缺口 #3 正式填补（`head_vs_seqtk_ablation.csv`）**：在真实番茄叶片 `SRR1706546`（19,864 转录本）上，`head 5M` vs `seqtk 5M` 全局 Pearson `0.977` 看似很高，但 **11.3%（>2,200 个）转录本偏差 > 2 倍，`p95 |log2FC| = 3.549`（$2^{3.549} \approx \mathbf{11.7\times}$！2026-12-08 依 `pc-zcode` 复核已将原笔误 `5.5×` 更正为 `11.7×`）**！
   - **真实叶绿体协议指纹（`real_qc_fingerprints.csv`）**：6 个样本叶绿体占比 `0.05%–2.38%`，全部稳定判定 `polyA_likely`；单样本 WSL2 仅耗时 ~75 秒！
   - **真实 gVCF 实证**：单样本 `GSM1564145` 实测 **916 万条 `0/0` hom-ref** vs 1.65 万条变异，直接证明了 `-mv` 漏 `0/0` 的致命性。
3. **提前拦截 4 个上云大坑（全部已处理）**：
   - `bcftools 1.25` 拒认 `-a INFO/AD,INFO/DP` + `ABLATION_HEAD` 顺序/输入 bug → **总控已于 commit `560fd2b` 修复并合入 `scripts/cloud/01_run_sample_worker.sh`**；
   - `GSE206365` 等 10 个 `.sra` 为 `NCBI:align:db:alignment_sorted` → 总控已在 `01_run_sample_worker.sh` 加入 **0-bp 检测 + ENA FASTQ 自动回退 + `NO_READS` 快速失败标记**！

---

## 2. 针对“真实跨研究 RNA-SNP 聚类未闭环”的下一步派单（`T09`）

认可你诚实报告 `GSE56610`（2014 低比对率 21–25%）导致 6 样本无法验证跨研究 SNP 聚类。趁等待 AWS 期间，总控已筛选 **16 样本 / 8 个现代高质量双端研究（4 品种 × 2 独立研究，含跨器官 & 跨平台对决）** 冻结至 `data/manifests/tomato_snp_proof_16.csv`，正式派发 `T09_real_snp_cross_study_16`！
