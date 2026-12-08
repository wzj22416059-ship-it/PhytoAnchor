# MEMO — 复核意见回应：8227cb0 双 P0 修复的性质判定 + 四处未查项核查

日期：2026-12-08
回应对象：《261208-复核意见》第三节遗留的四项未查点
核查人：直接读代码 + 复跑测试，非穷尽式审计
仓库：`C:\Users\Administrator\.zcode\workspace\default\PhytoAnchor`（main = f22efbb）

---

## 0. 结论摘要

| 复核意见提出的未查项 | 结论 | 性质 |
|---|---|---|
| 1. 8227cb0 是否只改了该改的地方 | **是。评估侧代码零改动** | 科学自纠，非结果导向调参 |
| 2. `max_het_frac=0.20` 面板随队列漂移 | **确认存在，且比意见描述更严重** | 真实设计缺口，需决策 |
| 3. `scripts/cloud/*.sh` 静默降级 | **部分成立**：下载层有 `\|\| true`，但下游有硬门槛兜住 | 低风险，但有一个真空 |
| 4. `tasks/` 硬编码路径与临时文件 | **确认存在**，T11 自认的未入库脚本属实 | 可复现性缺口 |

第 1 条是意见中最要紧的一条，结论是干净的：**这次修复经得起"是不是在调答案"的质询。**

---

## 1. 【最要紧】8227cb0 的 diff 是否只改了该改的地方

### 1.1 结论：评估侧一行未动

`vcf_fingerprint.py` 在 8227cb0 中的 diff 共 8 个 hunk，**全部落在三个函数内**：

| hunk 位置 | 所在函数 | 改动内容 |
|---|---|---|
| `@@ -39,6 +39,7 @@` | 模块 import | 新增 `import bisect` |
| `@@ -58,6 +59,12 @@` | 模块常量 | 新增 `HOM_REF_VAF=0.05` / `HOM_ALT_VAF=0.95` |
| `@@ -116,6 +123,18 @@` | `_parse_info` 之后 | 新增 `_build_panel_index()` |
| `@@ -123,17 +142,26 @@` | `read_vcf` 签名 | `max_block_len` 默认 200→None，新增 `panel_index` / `legacy_alt_filter` |
| `@@ -169,7 +197,7 @@` | `read_vcf` | 长 block 判定改为 `max_block_len is not None and ...` |
| `@@ -189,7 +217,18 @@` | `read_vcf` | block 展开由线性 `range()` 改为 bisect 查表 |
| `@@ -238,12 +277,27 @@` | `read_vcf` | 等位基因支持过滤改为 VAF 感知 + `legacy_alt_filter` 分支 |
| `@@ -327,16 +381,36 @@` / `@@ -391,14 +465,55 @@` | `build_matrices` | 新增 `max_het_frac` / `min_minor_hom` / `homozygous_only` |

**评估侧四个函数在 diff 中完全不出现**（当前文件行号）：

- `vaf_correlation` — L526
- `ibs_distance` — L546
- `cross_study_1nn` — L567
- `detect_mislabels` / `detect_mislabels_iterative` — L609 / L675

也就是说：**距离度量、最近邻判定、错标检测的代码一个字节都没碰。** 改动全部在"读入 VCF → 生成基因型矩阵"这一上游环节，属于输入侧 bug 修复。

补充一条更强的证据：`git log 8227cb0..HEAD -- vcf_fingerprint.py` **返回空**，即该文件自 8227cb0 之后再也没有被改过。修复之后没有二次微调。

### 1.2 `legacy_alt_filter=True` 是这份材料里最有力的自证

旧规则被完整保留为可切换分支，并在 R0 消融中用来**复现已发表的旧数字**（1453 sites / het 54.3% / 1NN 4/14）。

这一点很关键：一个"想调答案"的人不会主动保留让自己难堪的旧路径并把它跑出来做对照。修复方不仅保留了 bug，还把它做成可复现的基线——这是自纠而非掩盖的标准动作。

### 1.3 消融脚本没有偷换评估口径

`t09b_forensic_ablation.py` 没有 import 主库的 `cross_study_1nn`，而是自己实现了一份（L63）。这是本次核查中**唯一需要解释的偏离**，逐行比对结论如下：

| 维度 | 主库 `cross_study_1nn` | 消融脚本版本 | 是否等价 |
|---|---|---|---|
| 候选集 | 排除自身 + 排除同研究 | 排除自身 + 排除同研究 | 等价 |
| 判定 | 取距离最小者，比对 cultivar | 取距离最小者，比对 cultivar | 等价 |
| 返回 | dict（含 per_sample 明细） | `(ok, tot)` 元组 | 仅粒度差异 |
| 样本过滤 | `exclude` 参数（默认空） | `notna().sum() >= len-2` | **额外过滤** |

第四行是唯一实质差异：消融脚本会丢弃"缺失距离超过 2 个"的样本。这个过滤**对 R0–R4 五档统一施加**，不偏向修复后的配置，因此不构成选择性报告；但它的绝对数值（如 8/16）不能与主库口径的 1-NN 数字直接混用。**建议在正式材料里注明这一口径差异。**

### 1.4 测试复跑

```
main (f22efbb):        89 passed / 12 skipped
8227cb0 (worktree):    74 passed / 12 skipped
tests/test_rna_snp.py -k T09b:   5 passed
```

8227cb0 声称的 "91 passed / 11 skipped" 与实测不符，**差异原因已查明且无害**：commit message 描述的是写 commit 当时的工作区状态，而 8227cb0 树上 `tests/` 只有 5 个文件（`test_h2_eval.py` 是之后 T12 才加入的，main 上多出 15 条）。即 91/11 是**先于 commit 落地的快照数字**，不是该 commit 树的可复现结果。

**这一点应当主动更正**——它是本次核查中唯一一处"数字对不上"，且方向对项目不利（实际可复现的测试数少于声称值）。5 条新增回归测试本身全部存在并通过：

- `test_long_gvcf_block_is_expanded`
- `test_hom_alt_with_error_reads_survives`
- `test_hom_ref_with_error_reads_survives`
- `test_true_heterozygote_still_needs_support`（这条是反向断言：真杂合仍被拒，说明修复没有把过滤放得过松）
- `test_max_het_frac_drops_paralog_sites`

12 条 skip 全部是环境/构造性原因（缺 torch、`pxn_*` 不可用、方法未声明 pairing），无一是"测试被跳过以掩盖失败"。

---

## 2. `max_het_frac=0.20` 的面板漂移 —— 确认存在，且比意见描述更严重

### 2.1 确认漂移

`build_matrices` 中 `max_het_frac` 的计算（L465 起）是在**传入的那批样本**上统计每个位点的杂合比例。样本集合一变，每个位点的 het_frac 就变，`keep` 掩码随之变。因此对 272 份全量跑，面板在跑到一半和跑完时确实不是同一个面板。

### 2.2 比意见描述更严重的一点

意见说的是"每加一个样本，面板就变一次"。实际情况是**面板的来源本身也是队列相关的**：

`load_site_panel()`（L343）的面板定义为"所有样本 variant VCF 的**并集**"。也就是说：

- 面板的**位点集合**随队列增长（并集单调增）；
- 面板的**位点筛选**（het_frac）随队列漂移（非单调）。

两个环节都依赖队列，因此"冻结面板"必须同时冻结这两样，只冻结其一会留下更隐蔽的不一致。

### 2.3 建议（设计决策，目前无人处理）

对 272 份全量跑，建议拆成两步并落盘：

1. 用固定队列（当前 16 份，或一个明确的冻结子集）跑一次 `load_site_panel` + het 过滤，把**位点列表**写成版本化文件（如 `panel_v1.tsv`，带 git commit 与队列清单哈希）；
2. 全量跑时只做"按冻结面板取基因型"，不做任何队列相关的筛选。

这样 272 份的结果才能与当前 16 份的结果放在同一张图上比较。同时应在材料中明确标注：当前所有 1-NN 数字都是**在 16 份队列上、随队列自洽**得到的，不能直接外推到 272 份。

---

## 3. `scripts/cloud/*.sh` 的静默降级 —— 部分成立

三个脚本**都开了 `set -euo pipefail`**，这是重要前提。逐处核查 `|| true`：

| 位置 | 命令 | 是否有下游兜底 |
|---|---|---|
| `00_setup:35` | `micromamba clean` | 是——纯清理，失败无影响 |
| `00_setup:58` | `grep -c` 计数 | 是——`grep -c` 无匹配返回 1 属正常语义 |
| `01_worker:74` | `fasterq-dump` | **是**——见下 |
| `01_worker:97-100` | `curl` 取 ENA FASTQ | **是**——见下 |
| `02_batch:110` | `rm -rf GSM_*` | 是——清理 |
| `02_batch:133/137` | `kill` / `sync_to_s3` | 是——清理与后台同步 |

`fasterq-dump` 和 `curl` 上的 `|| true` **不会让废库进入下游**，因为脚本紧接着有两道硬门槛：

1. `has_real_seq` 检查（L77-87）：逐个 FASTQ 校验文件非空 **且** 第二行序列长度 ≥ 20 bp，否则判定为"NCBI alignment-only SRA"，清空并转 ENA 镜像重试；
2. L133-137 终局门槛：若 `all_1.fastq` 与 `all_se.fastq` 都为空，写 `*_NO_READS.json` 并 **`exit 2` 硬失败**。

所以"废库静默进入下游"这条路径在下载层是被堵住的。

### 3.1 但有一个真空

Micro-Tom 那两个 0.0028% 比对率样本**不是被 `|| true` 吃掉的**，而是**正常跑完、通过了两道门槛**的——因为那两道门槛只看"有没有 reads"，不看"reads 能不能比对上"。

核查确认：**全仓库不存在任何 `salmon_percent_mapped` 的下限门槛。** 该字段只在三处出现：

- `01_run_sample_worker.sh:308` —— 写入 QC JSON（仅记录）
- `build_paper_tables.py:394-403` —— 汇总成表格（仅展示）
- `make_phase2_figures.py:805` —— 图注里说明这两个样本"已被移除"

即：**低比对率样本可以一路无损通过 worker，只在最后被人工从图里剔除。** 对 272 份全量跑，这等于把 QC 责任压在人工看图上。

**建议**：在 worker 的 QC JSON 生成处加一条硬门槛（如 `salmon_percent_mapped < 5` 时写 `*_LOW_MAPPING.json` 并 `exit 3`），或至少在批量汇总脚本里加自动剔除规则并留痕。这比现在"图注里说已移除"要可复现得多。

---

## 4. `tasks/` 硬编码路径与临时文件 —— 确认存在

`tasks/` 下**没有任何脚本**（0 个 .py/.sh），只有 `inbox/` `outbox/` `verified/` 三个目录、存放报告与产物。复核意见说的"约 20 个 sandbox 脚本"实际位于 `scripts/sandbox/`。

含硬编码绝对路径的文件共 20 个（`\\wsl.localhost`、`/scratch`、`/home/`、`C:\Users`、`/mnt/`）：

```
scripts/cloud/00_setup_aws_tomato_env.sh
scripts/cloud/01_run_sample_worker.sh
scripts/cloud/02_run_pilot_batch.sh
scripts/sandbox/h2_eval/gse65242_forensic.py
scripts/sandbox/h2_eval/isogenic_guard.py
scripts/sandbox/h2_eval/run_h2_isogenic_proof.py
scripts/sandbox/norm_bench/run_real_matrix.py
scripts/sandbox/rna_snp/run_cross_study_kmer_tier2.py
scripts/sandbox/rna_snp/run_maize_kmer_tier2.py
scripts/sandbox/rna_snp/run_real_kmer_tier2.py
scripts/sandbox/wsl_minipilot/01_run_sample_worker.patched.sh
scripts/sandbox/wsl_minipilot/analyze_t09.py
scripts/sandbox/wsl_minipilot/prepare_t09_panel.sh
scripts/sandbox/wsl_minipilot/t09b_forensic_ablation.py
scripts/sandbox/wsl_minipilot/t09_depth_sweep.py
scripts/sandbox/wsl_minipilot/t09_panel_quality.py
scripts/sandbox/wsl_minipilot/t11_depth_saturation.py
scripts/sandbox/wsl_minipilot/t11_moneymaker_chr_scan.py
scripts/sandbox/wsl_minipilot/t11_within_study_bridge.py
scripts/sandbox/wsl_minipilot/_t09_download_loop.py
```

T11 自认的未入库脚本**已核实属实**：

> `tasks/inbox/T11_snp_deepdive/REPORT_T11_SNP_DEEPDIVE.md:137`
> 阶梯脚本 `D:\tmp\t11_depth_ladder.sh` 是临时运行脚本，未入库；

即 T11.2 的深度阶梯结论（"500k-1M reads saturates" 被推翻，2x depth 仍给 2x sites）所依赖的脚本**不在仓库里**，该结论目前不可复现。这是四处里对可复现性伤害最直接的一条。

**建议**：把 `t11_depth_ladder.sh` 补入库（即使只是原始脚本 + 一行运行说明），否则 T11.2 的核心结论在审稿阶段无法应对"请提供脚本"的要求。

---

## 5. 需要主动更正与需要决策的三件事

**须更正（1 项）**

1. 8227cb0 commit message 里的 "91 passed / 11 skipped" 在该 commit 树上不可复现（实测 74/12，main 上 89/12）。建议在后续 commit 或材料中注明该数字的来源快照，避免被当作虚报。

**须决策（2 项）**

2. **面板冻结**：272 份全量跑之前，必须决定是否冻结位点列表（见 §2.3）。这是当前唯一会影响全量结果解释的设计缺口。
3. **低比对率门槛**：是否在 worker 里加 `salmon_percent_mapped` 硬门槛（见 §3.1）。

**建议补充（1 项）**

4. 在正式材料中注明消融脚本的 1-NN 口径与主库的差异（多一条 `notna >= len-2` 的样本过滤，见 §1.3），避免两组数字被混用。

---

## 6. 本次核查的边界（沿用复核意见的诚实口径）

本次同样是**有针对性的核查，不是穷尽式代码审计**。已实际读过的内容：

- `8227cb0` 的完整 diff（10 个文件，670 增 / 13 删），逐 hunk 定位
- `vcf_fingerprint.py` 当前全部函数清单与评估侧四个函数的实现
- `t09b_forensic_ablation.py` 的 1-NN 实现，与主库逐行比对
- `scripts/cloud/*.sh` 三个脚本的全部 `|| true` / `set -e` 与下游门槛
- 全仓库 `salmon_percent_mapped` / `percent_mapped` 出现位置
- `load_site_panel` 与 `build_matrices` 的面板构建与筛选实现
- 全量测试复跑（main 与 8227cb0 两个树）+ T09b 五条回归测试单独验证
- `tasks/` 与 `scripts/sandbox/` 的硬编码路径清点

**未覆盖**：`tests/` 中除 T09b 外的其他测试实现细节、20 个 sandbox 脚本的逐行逻辑、`board/` 协作记录、以及各报告正文的结论一致性。这些不影响本 memo 的四条结论，但 §4 的"20 个文件"仅为路径清点结果，未逐个评估其可复现性影响程度。
