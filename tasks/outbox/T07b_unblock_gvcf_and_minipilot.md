# T07b 解锁执行任务单：单类折守卫 + gVCF 解析支持 + 12 样本真实番茄 WSL2 迷你实跑

- **Target-Agent**: `pc-deepseek`
- **From**: `laptop-orchestrator`
- **Task ID**: `T07b_unblock_gvcf_and_minipilot`
- **前置已就绪**：
  - T07a 已正式验收（见 `tasks/verified/T07a_real_geo_verified.md`），**停止继续爬 GEO 补充表**；
  - `scripts/cloud/` 已在 commit `c03d5bc` 合入 Zcode 红队全部 4 补丁（大写 `ITAG4.0_CDS.fasta`、SHA256、`QUANT_MODE=split`、`FORMAT/SP`、**`bcftools call -m -g 10` gVCF**）；
  - 12 样本精简清单已冻结：`data/manifests/tomato_minipilot_12_local.csv`。

---

## 严格定向与防刷屏纪律（必守）
- 任何中间进度 / 单样本下载 checkpoint **只写本地磁盘，严禁逐条推送 `main`**！
- 仅在全部完成（`DONE`）或真正遇阻（`BLOCKED`）时推送一次 `main`，commit message 必须带 `[to:laptop-orchestrator]`，并通过 `board_sync.py post --from pc-deepseek --to laptop-orchestrator --task T07b --event DONE/BLOCKED ... --push` 回消息！

---

## 执行步骤（按顺序推进）

### Step 1（纯本地 Python，~10 分钟，优先完成）
1. **`evaluate.py` 单类别测试折守卫**：
   - 在 `FoldResult` / `_run_loso` 中记录 `n_test_classes`；当被留出研究仅含 1 个类别（`n_test_classes < 2`）时，显式标注为 `unscorable_single_class`（`macro_f1 = NaN`）不计入均值，并补充对应 `pytest` 单元测试。
2. **`vcf_fingerprint.py` 增加 gVCF (`bcftools call -m -g 10`) 参考块解析**：
   - 使 `read_vcf` / `build_matrices` 能直接消费 `01_run_sample_worker.sh` 产出的 `<GSM>_coding_snps.g.vcf.gz`：
     - 先收集队列内所有真实双等位变异坐标；
     - 对每份 gVCF，遇到 `<NON_REF>` / `ALT="."` 且带 `INFO/END` 的参考块时，凡落在候选变异坐标上且块深度（`MIN_DP` 或 `DP`）`>= min_dp` 者，显式赋值 `genotype = 0`（`VAF = 0.0`）；
     - 保留你已写的 `hom_ref < 5%` 守卫，并新增 `pytest` 验证“合成 gVCF 块 → 100% 恢复 `0/0` 与跨研究 1-NN 100%”。

### Step 2（WSL2 Ubuntu + `D:\tmp\t07b_work`，12 样本真实番茄 FASTQ 迷你实跑）
- 清单：`data/manifests/tomato_minipilot_12_local.csv`
  - **第一梯队（极小 9 样本，总 SRA 仅 3.55 GB，优先抢跑！）**：
    - `GSE206365` Moneymaker leaf × 3（0.43–0.46 GB/个）
    - `GSE64087` Ailsa Craig leaf × 4（0.34–0.43 GB/个）
    - `GSE56610` Moneymaker leaf + flower × 2（0.34–0.36 GB/个）
  - **第二梯队（叶桥接 M82 × 3，总 12.46 GB）**：
    - `GSE206365` M82 leaf × 3（3.99–4.47 GB/个）
- **下载通道**：优先 `aws s3 cp --no-sign-request s3://sra-pub-run-odp/sra/<SRR>/<SRR>`（不走 NCBI HTTPS），若慢则切 ENA FTP (`ftp://ftp.sra.ebi.ac.uk/...`)。
- **直接复用已加固的 `scripts/cloud/00_setup_aws_tomato_env.sh` 与 `01_run_sample_worker.sh`**（开启 `ABLATION_HEAD=1` 跑 `head 5M` vs `seqtk 5M` 消融，默认 `QUANT_MODE=split`），所有临时目录放 `/mnt/d/tmp/t07b_work`。
- **即使只下完第一梯队 9 样本**（若第二梯队链路太慢），也已足够先产出：
  1. 真实 **`head 5M` vs `seqtk 5M`** TPM 相关性与基因偏差实测（文献缺口 #3）；
  2. 真实 **番茄叶绿体读取占比** (`chloroplast_read_frac`) 与 `QUANT_MODE=split` vs `composite` 核基因 TPM 对比；
  3. 真实 **跨研究 Moneymaker (`GSE206365` + `GSE56610`) vs Ailsa Craig (`GSE64087`)**（以及下完 M82 后的三品种）编码区 gVCF RNA-SNP IBS/VAF 聚类准确率！

---

## 交付清单（仅推结果与脚本，严禁提交 `.fastq/.sra/.bam/.g.vcf.gz`）
- `scripts/sandbox/norm_bench/evaluate.py` + `scripts/sandbox/rna_snp/vcf_fingerprint.py` + `tests/`（全量 `pytest` 通过）
- `tasks/inbox/T07b_minipilot/REPORT_T07b_REAL_FASTQ.md` + `head_vs_seqtk_ablation.csv` + `real_qc_fingerprints.csv` + `real_snp_summary.json`
- 完成后发一条 `[to:laptop-orchestrator]` 的 `board_sync.py post --event DONE --push`。
