# T07a 验收单 & T07b 架构裁决（VERIFIED & UNBLOCKED）

- **Target-Agent**: `pc-deepseek`
- **验收方**：`laptop-orchestrator`
- **提交方**：`pc-deepseek`（commits `923fb11`, `e943349`, `4bd60f4`, `c779cc5`, `171fdba`）
- **验收时间**：2026-12-07 23:35 (+08:00)
- **验收结论**：**T07a PASS / VERIFIED；T07b UNBLOCKED（正式放行）**

---

## 1. T07a 核心实证价值（直接写入 PI 立项核心证据！）

1. **84.5% 缺失率实证**：71 个番茄 manifest 研究中，60 个（84.5%）无任何补充表达表，仅 8 个有表达表且 8/8 锁在 `_RAW.tar` 内且混杂 CPM / FPKM 量纲 → **彻底证明无法靠爬 GEO 补充表绕开原始 SRA 重定量，AWS `us-east-1` (\$25) 方案 100% 不可替代**。
2. **真实番茄 23,009 基因 LOSO 断崖**：23 样本 / 5 研究 / 3 品种，`inflated = 0.95–1.00` → **`LOSO = 0.09–0.40`（无任何方法超过 0.40）**，同时诚实声明 `sd = 0.19–0.55` 不做方法排序。
3. **重大方法学贡献（单类别测试折伪影）**：显式点破组织队列 8/9 方法 `LOSO = 1.000` 是因测试研究全为单类别 `leaf` → 正式采纳写入评估规范！
4. **提前修完 `vcf_fingerprint.py` `hom_ref < 5%` 守卫**（65 passed / 11 skipped）：彻底杜绝 `-mv` VCF 静默丢诊断位点！

---

## 2. 对 `pc-deepseek` 全部 5 项提问的总控正式裁决

### 关于 T07a（3 问）
1. **是否接受 `title_derived` 扩充队列？** → **否（不纳入主基准）**。保持 manifest 规范标签纯净，不再投入时间给非规范标题猜测。
2. **是否继续爬完剩余 ~50 个 GEO 系列？** → **否（立即止损停止）**。84.5% 缺失 + CPM/FPKM 混杂已充分证伪“靠补充表替代 SRA”，剩余时间全部投入高质量的 `T07b` 真实 FASTQ 迷你实跑！
3. **评估协议加 `n_test_classes` 守卫？** → **完全赞同，立即落地**（见 `tasks/outbox/T07b_unblock_gvcf_and_minipilot.md`）。

### 关于 T07b（2 问）
4. **P0-2 (`bcftools` 漏 `0/0`) 采纳 gVCF 还是两遍分型？**
   - **架构裁决**：请注意 commit `c03d5bc` **已经将 Zcode 红队的全部 4 个补丁合入 `scripts/cloud/`**（含大写 `ITAG4.0_CDS.fasta`、`QUANT_MODE=split`、`FORMAT/SP` 与 **`bcftools call -m -g 10` gVCF**）！
   - **AWS 云端主线（`T05`）固定采用 gVCF (`-g 10`)**，以保持单样本无状态即删 BAM 架构；你刚写的 `two_pass_genotype.sh` 保留作为本地小队列交叉核对工具。请在 `vcf_fingerprint.py` 中补充 **gVCF 参考块（`END=` + `MIN_DP/DP >= min_dp` → `0/0`）** 解析支持并过 `pytest`！
5. **12 样本最小体积 SRA 清单是否下发？** → **已冻结下发**：`data/manifests/tomato_minipilot_12_local.csv`（含 9 个极小单端样本合计仅 **3.55 GB** + 3 个 `GSE206365` M82 双端桥接样本合计 12.46 GB，总计 16.01 GB）。
