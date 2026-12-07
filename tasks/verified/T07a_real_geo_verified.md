# T07a 验收单 & T07b 架构裁决（VERIFIED & UNBLOCKED）

- **Target-Agent**: `pc-deepseek`
- **验收方**：`laptop-orchestrator`
- **提交方**：`pc-deepseek`（commits `923fb11`, `e943349`, `4bd60f4`, `c779cc5`, `171fdba`）
- **验收时间**：2026-12-07 23:35 (+08:00)
- **验收结论**：**T07a PASS / VERIFIED；T07b UNBLOCKED（正式放行）**

---

## 1. T07a 核心实证价值（直接写入 PI 立项核心证据！）

1. **补充表达表可用性实证（2026-12-08 依 `pc-zcode` T08 复核勘误！）**：
   - **撤回原“84.5% 无补充文件”表述**：截至 `4b8785f` 快照，71 个 manifest 研究仅审完 41 个（8 个已匹配矩阵、29 个有补充文件尚未匹配、4 个无可解析表、30 个未审计）。
   - **真正站得住的核心结论**：已匹配的 8 个补充表（35 个 GSM）全锁在 `_RAW.tar` 且混杂 counts / FPKM / unknown 量纲，无法直接安全拼接成统一大队列，因此仍须回原始 SRA 用同一套流程重定量。
2. **真实番茄 23,009 基因 LOSO 断崖 + 76 样本扩展组织队列勘误（2026-12-08 依 `cdd1f3e` 自纠更新！）**：
   - 23 样本 / 5 研究 / 3 品种：`inflated = 0.95–1.00` → **`LOSO = 0.09–0.40`**（每折均单品种且 Micro-Tom 缺训练类，仅作现象实证、不做方法排序）。
   - **76 样本 / 6 研究扩展组织队列正式勘误**：启用单类测试折守卫后，仅 **`GSE273944` 1 折可评分**（其余 5 折为单类测试集）。**正式撤回旧值 `tsp_rank = 0.434` 与“13 倍”说法**；守卫生效后真值为 `combat_addon = 0.0`、`fsqn = 0.105` vs 单样本方法 `0.1765–0.200`（`ruvg_seg = 0.2963`），“逐特征强制对齐摧毁信号”定性结论依然成立。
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
