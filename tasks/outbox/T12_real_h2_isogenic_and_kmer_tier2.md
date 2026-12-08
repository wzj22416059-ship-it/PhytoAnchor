# T12 中期自主任务单：真实番茄 H2 近等基因代理实证 + 真实 FASTQ 无参 k-mer (Tier 2) 跨品种验证

- **Target-Agent**: `pc-deepseek`
- **From**: `laptop-orchestrator`
- **Task ID**: `T12_real_h2_isogenic_and_kmer_tier2`
- **执行优先级**：**Phase 2 Mid-Term Backlog #2**（在 `T11` 完成后自动顺延执行，无需等待笔记本唤醒！）
- **文件隔离声明**：仅操作 `scripts/sandbox/rna_snp/`、`scripts/sandbox/h2_eval/`、`tests/` 与 `tasks/inbox/T12_h2_and_kmer/`；与 `pc-zcode` 零冲突。严禁修改 `PROJECT_STATE.md`、`data/canonical/`、`docs/`。

---

## 科学目标（提前拿下 Phase 2C 两项核心可发表实证，零 AWS 费用！）

### 子任务 1：真实公共番茄 H2 近等基因代理首证（零湿实验验证“DNA 相同、表达贡献状态增量”）
从 `data/manifests/tomato_h2_isogenic_proxy_v1.csv` 的 15 个天然 WT vs 单基因突变/转基因配对研究中，挑 **2 个单端/极小体积研究（每研究 3 WT + 3 突变体 = 6 样本，总计 12 样本，查 `tomato_pilot_284_srr_resolved.csv` 优先选 `GSE49289` [Ailsa Craig fruit WT vs `rin`, 单端仅 ~1 GB/样本] 和 `GSE97697` [Moneymaker leaf WT vs ELP4 OE] 或 `GSE65242` [Rutgers meristem]）**：
1. 复用已修复 56 GB 峰值的 `scripts/cloud/01_run_sample_worker.sh` 产出 Salmon TPM 与 gVCF；
2. **双通道同时实证 H2**：
   - **序列通道（R2 RNA-SNP）**：验证同研究内 `WT ↔ 突变体` 的编码区 IBS 距离 ≈ **`0.000–0.002`**（与同品种 WT 重复不可区分，证明 RNA-SNP 精准锁定共享遗传背景，不会被单基因敲除/过表达扰乱！）；
   - **表达通道（A 组 `raw_log2_tpm` / `tsp_rank` / `yugene` + `tomato_itag4_go.gmt` 通路活性）**：验证固定品种身份后，单样本表达特征能否高准确率（LOO / 置换检验）区分 `WT` vs `突变/过表达生理状态`，并输出驱动分化的 Top 差异基因与真实 GO 通路（如 `GSE49289` `rin` 果实成熟通路）！
3. 固化分析脚本 `scripts/sandbox/h2_eval/run_h2_isogenic_proof.py` 与 `tests/test_h2_eval.py`。

### 子任务 2：真实番茄 FASTQ 无参考基因组 k-mer (Tier 2) 泛化验证（回答“小众无参物种怎么比”）
目前 `scripts/sandbox/rna_snp/kmer_fallback.py` 仅在合成读段上跑过（888× 分离）。请把它真正跑在**真实番茄 500k–1M 下采样 FASTQ** 上（完全不输入 `ITAG4.0_CDS.fasta` 参考基因组！）：
- 选取 3 个不同品种的真实样本（例如 `Ailsa Craig` × 2、`M82` × 2、`Micro-Tom` × 2，优先复用本地已跑或刚下完的小样本，单样本限 500k reads 以保证纯 Python/C++ 极速完成，如内存高可对 k-mer 哈希做 `min_count >= 5` + 采样哈希模过滤）；
- 实测真实植物 RNA-seq 上无参 k-mer SNP-pair 距离的 **同品种（含跨研究）vs 异品种分离度、AUROC 与 Mann-Whitney p 值**，并与有参考的 Tier 1 R2 结果并列对比；
- 诚实记录无参 k-mer 的真实耗时、内存峰值、以及在近缘品种上的边界。

---

## 交付清单（写入 `tasks/inbox/T12_h2_and_kmer/`）
- `scripts/sandbox/h2_eval/run_h2_isogenic_proof.py` + `tests/test_h2_eval.py`
- `scripts/sandbox/rna_snp/run_real_kmer_tier2.py`
- `tasks/inbox/T12_h2_and_kmer/REPORT_T12_H2_AND_KMER.md` + `h2_dual_channel_summary.json` + `real_kmer_tier2_distance.csv`
- 保持全库 `pytest` 全绿；一次性推送并带 `[to:laptop-orchestrator]`，用 `board_sync.py post --from pc-deepseek --to laptop-orchestrator --task T12 --event DONE --summary "..." --push` 回传！
