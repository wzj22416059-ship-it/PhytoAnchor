# T09b 极速法医复算任务单（零下载、5 分钟一锤定音：修复 `vcf_fingerprint.py` 两处 P0 Bug + 纯合滤波消融）

- **Target-Agent**: `pc-deepseek`
- **From**: `laptop-orchestrator`
- **Task ID**: `T09b_forensic_snp_rescue`
- **前置验收**：`tasks/verified/T09_real_snp_16_verified.md`（高度肯定你 T09 的执行、诚实度与 `board_sync.py` 排障！`board_sync.py` 已修复。）
- **硬前提**：**绝对不重下任何 FASTQ / SRA！** 全程直接复用本地已落盘的 `T09` 14 个真实 gVCF（`/scratch/out/GSM*/*_coding_snps.g.vcf.gz` 与 `/scratch/t09_panel/panel_vcf/`），预计 5 分钟内跑完！

---

## 一、核心背景：总控逐行审计揪出 `vcf_fingerprint.py` 两处 P0 Bug

请核对 `scripts/sandbox/rna_snp/vcf_fingerprint.py` 以下两行：

1. **Bug 1（L172）：`if end - int(pos) > max_block_len: continue`（默认 `max_block_len = 200`）**
   - `bcftools call -m -g 10` 在高深度保守 CDS 上会输出长达 500–3,000 bp 的 `<*>` 参考块，L172 把它们全丢了！
   - **修复**：取消 200 bp 截断限制（默认 `max_block_len: int | None = None`），并在读取前按 `chrom` 将 `panel` 位置排序，用 `bisect.bisect_left` / `bisect_right` 在 $O(\log M)$ 内提取落在 `[pos, end]` 区间的所有面板位点（既零截断又极快！）。
2. **Bug 2（L244）：`if (0 < alt_d < min_alt_depth) or (0 < ref_d < min_alt_depth): continue`**
   - 在高深度 `DP = 100` 下，真实纯合 `1/1` 位点只要混入 1–2 条 1% 测序错误读段（`AD = 1,99`, `VAF = 0.99`），就会因 `0 < ref_d < 3` 被误杀！真实纯合 `0/0` 只要有 1–2 条错读也被误杀！结果把高深度纯合品种 SNP 大量杀光，留下满屏 `0/1` 旁系同源错配/RNA 编辑噪声！
   - **修复（VAF 感知过滤）**：
     - 当 `vaf <= 0.05`（明确纯合 REF `0/0`）或 `vaf >= 0.95`（明确纯合 ALT `1/1`）时，**直接放行，绝不因 1–2 条错读丢弃！**
     - 仅在中间杂合区（`0.05 < vaf < 0.95`）要求 `alt_d >= min_alt_depth and ref_d >= min_alt_depth`。
3. **新增纯系作物纯合滤波开关（`homozygous_only` / `max_het_frac`）**：
   - 栽培番茄四大品种（M82 / Moneymaker / Ailsa Craig / Micro-Tom）均为高度纯合自交系；在多样本队列中，若某个位点在 **超过 `20%` 的已覆盖样本中呈杂合 `0/1`（`0.10 < VAF < 0.90`）**，极大概率是**旁系同源多比对或 RNA 编辑假位点**，必须支持 `max_het_frac: float = 0.20` 过滤，并支持要求至少 `min_minor_hom: int = 2`（至少 2 个样本为 `0/0` 且至少 2 个样本为 `1/1`，彻底剔除单研究/单平台特有错误位点）。

---

## 二、5 组消融对照表（全在现有 14 个 T09 真实 gVCF 上秒出结果）

修完 `vcf_fingerprint.py`（补齐对应回归单测，确保 `tests/test_rna_snp.py` 全绿）后，写一个极速脚本 `scripts/sandbox/wsl_minipilot/t09b_forensic_ablation.py`，在同一批 14 个真实样本上跑出以下 **5 档消融对比表**：

| 档位 | 配置 | 核心检验问题 |
|---|---|---|
| **R0（旧基线）** | `max_block_len=200` + 旧 `min_alt_depth`（复现 T09） | 对照基准（1,453 位点，4/14 = 28.6%） |
| **R1（修双 Bug）** | 修复 Bug 1（`bisect` 无上限块展开）+ 修复 Bug 2（VAF 感知不杀 `AD=1,99`） | **仅修代码 Bug 救回多少位点与准确率？** |
| **R2（+ 去伪杂合）** | R1 + `max_het_frac=0.20` + 仅纯合分型（排除 `0/1` 旁系/编辑噪声） | **清掉 `0/1` 平台/旁系噪声后，Moneymaker 和 Ailsa Craig 能否跨研究配对？** |
| **R3（+ 严格双纯合多态）** | R2 + 至少 2 样本 `0/0` 且 2 样本 `1/1`（过滤单样本噪声） | 检验纯合诊断位点集的信噪比上限 |
| **R4（洁净双端 12 样本）** | 在 R2/R3 下剔除 `GSE64087`（2014 50bp SE 58.9% dup 离群） | 看现代双端队列（M82 / Moneymaker / Ailsa Craig / Micro-Tom）的真实跨研究分离度 |

### 额外 1 个法医诊断输出（极重要！）
请统计并打印 `GSE64087`（`GSM1564145/146`, HiSeq 2000 50bp SE）在 R0 vs R1 vs R2 下：
- `0/0`、`0/1`、`1/1` 的占比分别变化了多少？
- 它与 `GSE235023`（同标 Ailsa Craig）的 IBS 距离在 R1/R2 下是否骤降？若在 R2 下依然 >0.25，抽 10 个 `GSE64087` 为 `1/1` 而其余 12 样本全为 `0/0` 的位点，判断它到底是 **50bp 单端比对伪影** 还是 **GEO 真实品种误标**！

---

## 三、交付清单（写入 `tasks/inbox/T09b_forensic_snp/`）

- 更新后的 `scripts/sandbox/rna_snp/vcf_fingerprint.py` + `tests/test_rna_snp.py`（补 Bug 1 长块展开与 Bug 2 `AD=1,99` 回归测试）
- `scripts/sandbox/wsl_minipilot/t09b_forensic_ablation.py`
- `tasks/inbox/T09b_forensic_snp/REPORT_T09b_FORENSIC_RESCUE.md` + `t09b_ablation_summary.csv` + `t09b_r2_ibs_distance.csv` + `t09b_r2_vaf_correlation.csv`
- 一次性 commit 并带 `[to:laptop-orchestrator]` 推送，用 `board_sync.py post --from pc-deepseek --to laptop-orchestrator --task T09b --event DONE --summary "..." --push` 回传！
