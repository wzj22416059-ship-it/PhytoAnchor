# T18 v2（Red-Team 审计修订）· M3 零方差修复 + Matched-K 三轴 + GSE151451 独立复现 + `tissue_v2` 零泄漏 LOSO

- **Task ID**: `T18_joint_767_m4_coexpression`（**v2 — SUPERSEDES v1**）
- **执行机**: `pc-deepseek`
- **执行日期**: 2026-12-15
- **输入（零下载）**: `data/pilot_260/tomato_full_tpm_matrix.tsv.gz`、`data/pilot_260/tomato_full_qc_fingerprints.csv`、`data/pilot_260/GSE151451_processed_ind-count.tsv.gz`、`data/canonical/tomato_samples_clean.csv`、`data/reference/tomato_itag4_go.gmt`
- **状态**: 全部完成；`pytest` **220 passed / 11 skipped**；`preflight_selfaudit.py --report` **零告警**
- **合规**: **没有**把 AWS-260 与 GSE151451 合并成一个全局 M2 矩阵。v1 的联合矩阵分析（`run_t18_joint.py`、`joint767_*`、`carotenoid_ripening_top50_candidates.csv`）已全部删除，未提交。GSE151451 只作为独立外部复现集。

---

## 0. 先给结论

1. **M3 零方差修复（`nan_mask`）已实现并设为默认**：对每个基因对，只在该研究内**两个基因都非零方差**时纳入 Fisher-z，严格重归一化权重，并要求 `n_valid_studies >= 2`，否则 NaN；`zero_var_mode="legacy_zero_fill"` 保留旧行为用于直接对照。
2. **修复不是“各项都变好”**：在 421 条 GO 通路上，GO 中位 AUROC 略降（M3 legacy 0.62893 → fix 0.62488，n=421 通路；配对 Wilcoxon p=0.000865）。但**低表达/组织特异模块明显改善**：ASAT2/3/4 平均百分位 0.95758 → 0.97737，12 基因类胡萝卜素/成熟模块 0.64066 → 0.64260（baits=3 / 12；见 §2）。这是“修掉了假 r=0 稀释、恢复了低表达基因强边”的代价与收益，不应只说好的一面。
3. **Matched-K（K=23,878 / 10,000）三轴**：Axis A（仅 protocol + chloroplast + rRNA，无 study）与 Axis B（study + 上述技术协变量，**inter-study attenuation，含组织-研究混杂，绝不叫“纯技术假阳性率”**）分开报告。M4b w50 的 GO 中位 AUROC 0.64286（n=421 通路），Axis B 强边衰减率 10.72%（K=23,878；study 混杂已标注）；M3_fix 的 Axis B 为 29.02%（同 K）。
4. **GSE151451 独立复现率很低**：冻结的 AWS-260 top-K 强边，在 507 个 ≥50k 读数的 GSE151451 样本中，符号一致率约 65.6–67.4%，复现率（同号且 |r_ext|≥0.3）只有约 **0.32–0.58%**（n_tested 5,600–19,443 条边）。12 基因类胡萝卜素模块内部 66 条边有 9 条复现（13.6%），ASAT 内部 3 条边 0 条复现。必须按 GEO 注记解释：`ind-count` 是 breaker `skin tissue` 上 **~4% 双亲 shared-read 子集**，不是全表达谱；这一低复现率不能简单外推为“AWS 边都是假的”。
5. **零泄漏 `tissue_v2` LOSO**：17 个多组织研究 / 76 个样本 / 64 个研究总数；42 个 fruit 样本（其中仅 8 个位于可评分的多组织研究内）；表达过滤与 top-variance 特征选择全部在训练折内完成。17 折、76 样本的 Group A 与 Group B 平衡准确率/macro-F1 见 §5。

**统一 RNA-SNP 注记**：本研究组统一 RNA-SNP 分析的 study-level permutation 检验结果为 **p = 0.01905**（按 v2 派发/PI 注记引用；本任务未重新计算该数值；它是样本身份/基因型层面的统计证据，不是共表达分数）。

---

## 1. 数据与代码改动

| 项目 | 数值 |
|---|---|
| AWS-260 TPM | 33,950 基因 × 260 样本；64 个 study |
| AWS 表达过滤（TPM≥1 且 ≥10 样本） | **25,922 基因**（T15/T17 同一口径） |
| GSE151451 `ind-count` | 34,761 基因 × 523 样本；507 个样本总计数 ≥50,000 |
| GSE 读数深度（507 样本） | 最小 56,078；中位 335,285；最大 5,096,237；≥500k 有 100 个；≥1M 有 16 个 |
| AWS 与 GSE 的 base Solyc 交集 | **26,766** |
| 其中属于 AWS-expressed 的共享基因 | **21,653**（因此从 25,922 基因池冻结的边会被交集过滤） |
| 被 GSE 深度阈值淘汰的样本 | 16 个（总计数 <50,000） |
| GSE CPM | 在保留的 507 个样本、全部 34,761 基因上算 CPM，再取 shared base 基因；`ind-count` 的 ~4% shared-read 警告见 §4 |

**关键口径**：AWS 用 TPM，GSE151451 用 `ind-count` CPM；两者不仅单位不同，GSE 的 `ind-count` 还是 ~4% 双亲 shared-read 子集且全部为 breaker skin tissue。因此本任务**不合并**两个矩阵，也不做跨队列全局 M2。

代码改动：
- `scripts/sandbox/coexpr/coexpr_engine.py`：`corr_within_study` 新增 `zero_var_mode`（默认 `nan_mask`；可选 `legacy_zero_fill`）与 `min_valid_studies=2`；`fisher_aggregate` 新增 `min_studies`；`full_pair_matrix` 的 M3/M3b 路径同步支持零方差掩码；保留 T18 v1 的 `study_weight` / weighting 选项（v2 默认 `linear_df`，不影响 T15/T17 结果）。
- `scripts/sandbox/coexpr/run_t18_audit.py`：v2 主审计脚本（subtasks 1–3）。
- `scripts/sandbox/coexpr/run_real260_loso.py`：重写为 in-fold 特征选择 + `tissue_v2` 的零泄漏 LOSO（subtask 4）。
- `tests/test_coexpr_engine.py`：新增 NaN-mask M3 重归一化、matched-K、独立复现指标、in-fold LOSO 零泄漏测试（全套 220 passed / 11 skipped）。

---

## 2. Subtask 1：M3 零方差修复（legacy vs `nan_mask`）

**零方差规模**：44 个满足 `n>=4` 的研究中，每个研究零方差基因比例 **中位 13.22%**（均值 13.09%，范围 5.85–22.83%）——与审计给出的 13.22% 一致。`nan_mask` 下 499,977 条随机对中 2,135 条因有效研究数 <2 而为 NaN，其余 497,842 条有估计。M3 的 `|r|>=0.5` 强边数从 legacy 23,878（与 T17 完全一致）增加到 fix 34,211——修复让低表达基因不再被 fake r=0 稀释，top-23,878 边的中位 |r| 从 0.5753 升到 0.6204。

### 2.1 421 条 GO 通路（paired Wilcoxon vs 同方法 legacy）

| 方法 | n 通路 | median AUROC | mean AUROC | paired Wilcoxon p vs legacy |
|---|---:|---:|---:|---:|
| M2 | 421 | 0.64000 | 0.65957 | — |
| M3_legacy | 421 | 0.62893 | 0.64579 | — |
| M3_fix（`nan_mask`） | 421 | 0.62488 | 0.64427 | 0.000865 |
| M4b_w25_legacy | 421 | 0.64444 | 0.65744 | — |
| M4b_w25_fix | 421 | 0.64163 | 0.65620 | 0.000844 |
| M4b_w50_legacy | 421 | 0.64271 | 0.66263 | — |
| M4b_w50_fix | 421 | 0.64286 | 0.66238 | 0.005733 |
| M4b_w75_legacy | 421 | 0.64000 | 0.66284 | — |
| M4b_w75_fix | 421 | 0.64000 | 0.66303 | 0.072529 |

**解读**：零方差修复使 GO median/mean 出现小幅、统计显著的下降（M3 中位差 −0.00361、均值差 −0.00152；M4b w50 中位差 −0.00230、均值差 −0.00024）。这不是“修复失败”；它说明 fake r=0 的稀释曾给部分 GO 通路带来更乐观的排序，而修复优先恢复了低表达/组织特异基因的真实强相关。因此**不能**用 GO AUROC 单独判断修复好坏，必须同时看下表的模块回收。

### 2.2 低表达/组织特异模块：ASAT2/3/4 与 12 基因类胡萝卜素/成熟模块

**平均排名百分位**（越高越好；ASAT 为 3 个 baits，类胡萝卜素为 12 个 baits；排名池为 25,923 基因 = 25,922 + 强制纳入的 ASAT4）：

| 方法 | ASAT mean percentile | ASAT mean mutual rank | 类胡萝卜素 mean percentile | 类胡萝卜素 mean mutual rank |
|---|---:|---:|---:|---:|
| M2 | 0.98789 | 315.0 | 0.63686 | 9414.3 |
| M3_legacy | 0.95758 | 1100.5 | 0.64066 | 9315.8 |
| M3_fix | 0.97737 | 587.7 | 0.64260 | 9265.6 |
| M4b_w25_legacy | 0.97683 | 601.5 | 0.64902 | 9099.2 |
| M4b_w25_fix | 0.98568 | 372.2 | 0.65232 | 9013.6 |
| M4b_w50_legacy | 0.98534 | 381.0 | 0.64696 | 9152.6 |
| M4b_w50_fix | 0.99061 | 244.5 | 0.65325 | 8989.5 |
| M4b_w75_legacy | 0.98814 | 308.3 | 0.64247 | 9268.9 |
| M4b_w75_fix | 0.99236 | 199.0 | 0.64668 | 9159.8 |

**解读**：与 GO 相反，修复在低表达模块上是清晰的改善：ASAT M3 0.95758→0.97737、M4b w50 0.98534→0.99061；类胡萝卜素 M3 0.64066→0.64260、M4b w50 0.64696→0.65325。mutual rank 同步下降（例如 M4b w50 ASAT 381.0→244.5）。**结论**：零方差修复是统计上更正确的处理，但会让 GO 指标略降、低表达模块明显提升；最终稿件必须照实写出这个 trade-off。

---

## 3. Subtask 2：Matched-K 三轴比较（AWS-260）

在同一 499,977 条随机对上，对每个方法取 |score| 最高的 K 条边；K 用 **23,878**（T17 中 legacy M3 的 `|r|>=0.5` 边数，作为审计指定的固定 K）和 **10,000**。M3_fix 与所有 M4b 方法在 499,977 对中有 2,135 对有效研究数 <2 而为 NaN（497,842 finite），top-K 只在 finite 对中选择；M2 全部 499,977 对 finite。Axis A = 仅 `protocol + chloroplast_read_frac + rrna_read_frac`（无 study_id）；Axis B = `study_id + protocol + chloroplast_read_frac + rrna_read_frac`，是 **inter-study attenuation**，包含 tissue-study 混杂，**不是**“纯技术假阳性率”。

### 3.1 Axis A / Axis B 强边衰减

| 方法 | K | n_edges | median \|r\| | Axis A median atten | Axis A frac >0.5 | Axis B median atten | Axis B frac >0.5 |
|---|---:|---:|---:|---:|---:|---:|---:|
| M2 | 23,878 | 23,878 | 0.6816 | 0.0516 | 0.0006 | 0.3341 | 0.2071 |
| M2 | 10,000 | 10,000 | 0.7422 | 0.0414 | 0.0001 | 0.2995 | 0.1248 |
| M3_fix | 23,878 | 23,878 | 0.6204 | 0.1808 | 0.2962 | 0.2701 | 0.2902 |
| M3_fix | 10,000 | 10,000 | 0.7066 | 0.2419 | 0.3682 | 0.2986 | 0.3574 |
| M4b_w25_fix | 23,878 | 23,878 | 0.6088 | 0.0303 | 0.1435 | 0.2079 | 0.1727 |
| M4b_w25_fix | 10,000 | 10,000 | 0.6835 | 0.0488 | 0.1880 | 0.2012 | 0.2011 |
| M4b_w50_fix | 23,878 | 23,878 | 0.6179 | −0.0179 | 0.0469 | 0.2176 | 0.1072 |
| M4b_w50_fix | 10,000 | 10,000 | 0.6865 | −0.0114 | 0.0649 | 0.1944 | 0.0943 |
| M4b_w75_fix | 23,878 | 23,878 | 0.6441 | 0.0022 | 0.0075 | 0.2685 | 0.1222 |
| M4b_w75_fix | 10,000 | 10,000 | 0.7080 | −0.0013 | 0.0077 | 0.2360 | 0.0661 |

注：Axis A 的 `frac >0.5` 是技术-only 衰减；Axis B 的 `frac >0.5` 是 **inter-study** 衰减（含研究/组织混杂），两者不可互相替代。M3_fix 的 Axis B 在匹配 K 后为 29.02%，与 T17 legacy M3 的 8.49% 差异来自零方差修复后 top-K 边集合改变（legacy 的强边数 23,878，fix 为 34,211；见 §2），不是随机波动。

### 3.2 GO AUROC 与 Axis C（外部复现）

GO 在 421 条通路上的中位/均值/全局 AUROC：

| 方法 | median AUROC (n=421) | mean AUROC (n=421) | global AUROC (n=421) |
|---|---:|---:|---:|
| M2 | 0.64000 | 0.65957 | 0.61033 |
| M3_fix | 0.62488 | 0.64427 | 0.60350 |
| M4b_w25_fix | 0.64163 | 0.65620 | 0.61069 |
| M4b_w50_fix | 0.64286 | 0.66238 | 0.61439 |
| M4b_w75_fix | 0.64000 | 0.66303 | 0.61424 |

**口径警告**：421 条 GO 通路共享基因，不是 421 个独立试验；GO AUROC 只能作为排序诊断，不能把配对 Wilcoxon p 当作独立重复证据。

---

## 4. Subtask 3：GSE151451 独立外部复现（不合并矩阵）

**冻结规则**：在 AWS-260（25,922 表达基因）里选 top-K 强边并冻结符号；只保留两个端点都落在 base Solyc 交集（26,766；其中属于表达集的为 21,653）中的边；在 GSE151451 的 507 个 ≥50k 样本、CPM 矩阵上独立算 Spearman。若 GSE 中某基因零方差则 `r_ext=NaN` 并排除（`n_tested` 会小于 `n_shared_edges`）。

### 4.1 随机对 top-K 强边

| 方法 | K | n_frozen | n_shared | n_tested | 符号一致率 | 复现率 | 复现边 median \|r_ext\| | 全部边 median \|r_ext\| | median \|r_aws\| |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| M2 | 23,878 | 23,878 | 20,350 | 19,443 | 0.66193 | 0.00319 | 0.3434 | 0.0496 | 0.6816 |
| M2 | 10,000 | 10,000 | 8,626 | 8,298 | 0.67643 | 0.00458 | 0.3461 | 0.0512 | 0.7422 |
| M3_fix | 23,878 | 23,878 | 18,654 | 14,923 | 0.65590 | 0.00402 | 0.3605 | 0.0489 | 0.6204 |
| M3_fix | 10,000 | 10,000 | 7,591 | 5,600 | 0.66018 | 0.00571 | 0.3722 | 0.0493 | 0.7066 |
| M4b_w25_fix | 23,878 | 23,878 | 19,435 | 16,855 | 0.66135 | 0.00398 | 0.3588 | 0.0498 | 0.6088 |
| M4b_w25_fix | 10,000 | 10,000 | 8,065 | 6,735 | 0.67082 | 0.00579 | 0.3665 | 0.0511 | 0.6835 |
| M4b_w50_fix | 23,878 | 23,878 | 20,063 | 18,447 | 0.66379 | 0.00385 | 0.3428 | 0.0502 | 0.6179 |
| M4b_w50_fix | 10,000 | 10,000 | 8,412 | 7,684 | 0.67100 | 0.00573 | 0.3523 | 0.0520 | 0.6865 |
| M4b_w75_fix | 23,878 | 23,878 | 20,361 | 19,303 | 0.66352 | 0.00352 | 0.3461 | 0.0502 | 0.6441 |
| M4b_w75_fix | 10,000 | 10,000 | 8,584 | 8,157 | 0.67390 | 0.00539 | 0.3576 | 0.0518 | 0.7080 |

**解读**：所有方法的符号一致率都在 65.6–67.4% 左右，复现率仅 0.32–0.58%；并且 `n_shared < K`（约 15–24% 的 top-K 边因某端点不在 GSE shared base 基因中而被过滤）。在这个外部集上，M4b w50 没有显示出比 M3_fix 更高的复现率；所有方法都远谈不上“复现良好”。这一结果与 GSE `ind-count` 的 ~4% shared-read 子集属性相容，也提示 cross-cohort/cross-tissue 的强边迁移性很弱。

### 4.2 模块边：top-50 候选边与内部边

| 模块/边集 | 方法 | n_frozen | n_shared | n_tested | 符号一致率 | 复现率 | 复现边 median \|r_ext\| |
|---|---|---:|---:|---:|---:|---:|---:|
| ASAT top-50 | M2 | 50 | 50 | 38 | 0.18421 | 0.02632 | 0.4022 |
| ASAT top-50 | M3_fix | 50 | 50 | 23 | 0.04348 | 0.00000 | — |
| ASAT top-50 | M4b_w25_fix | 50 | 50 | 21 | 0.09524 | 0.00000 | — |
| ASAT top-50 | M4b_w50_fix | 50 | 50 | 21 | 0.09524 | 0.00000 | — |
| ASAT internal (3 边) | M2 / M3_fix / M4b_w25_fix / M4b_w50_fix | 3 | 3 | 3 | 0.00000 | 0.00000 | — |
| 类胡萝卜素 top-50 | M2 | 50 | 50 | 50 | 0.76000 | 0.00000 | — |
| 类胡萝卜素 top-50 | M3_fix | 50 | 50 | 14 | 0.50000 | 0.00000 | — |
| 类胡萝卜素 top-50 | M4b_w25_fix | 50 | 50 | 14 | 0.50000 | 0.00000 | — |
| 类胡萝卜素 top-50 | M4b_w50_fix | 50 | 50 | 25 | 0.64000 | 0.04000 | 0.3088 |
| 类胡萝卜素 internal (66 边) | M2 / M3_fix / M4b_w25_fix / M4b_w50_fix | 66 | 66 | 66 | 0.63636–0.68182 | 0.13636 | 0.4098 |

**模块细节**：
- 12 基因类胡萝卜素/成熟模块（PSY1、PDS、ZDS、CRTISO、LCYE、CYCB、CCD4B、RIN、NOR、FUL1、TAGL1、SlDML2）内部 66 条边中 **9 条（13.6%）** 在 GSE151451 中同号且 |r_ext|≥0.3；复现边的外部 |r| 中位 0.4098。符号一致率约 63.6–68.2%（方法间略变）。这是本次复现里最像“可重复模块”的部分，但仍然只是少数边。
- ASAT2/3/4 内部 3 条边在 GSE151451 中符号一致率 0%、复现率 0%；ASAT top-50 候选边大多在 GSE 中零方差或复现率 0–3.4%。这与 ASAT 在 fruit/pericarp 中低表达一致，不应外推为“ASAT 模块不存在”；GSE 的 shared-read 子集和 breaker skin tissue 也限制了检测。
- **缺失基因**：SGR1（`Solyc08g080090`）与 Z-ISO（`Solyc12g098710`）不在 GSE151451 的 `ind-count` 与 AWS 矩阵交集中，未伪造；ASAT1（`Solyc12g006330`）在 ITAG4.0 CDS 中不存在（T17 已审计）。

### 4.3 外部复现的强制性 caveat（必须随结果一起引用）

> GEO 对 `GSM4578408`、`GSM4578442` 的说明显示：`ind-count` 是 **breaker `skin tissue` 上 ~4% 双亲 shared-read 子集**，不是全表达谱。再加上 GSE151451 使用 ITAG3.x 而非 AWS 的 ITAG4.0、CPM 而非 TPM、基因型/组织单一，本节的低符号一致率、低复现率**只能**说明“在这份 shared-read 外部数据上强边不可稳定复现”，不能直接证明 AWS-260 的强边是技术假阳性，也不能据此否定 M3/M4b 在 AWS 多组织数据上的统计性质。

---

## 5. Subtask 4：零泄漏 `tissue_v2` LOSO

**设置**：
- 260 个样本、64 个 study；`tissue_v2` 共 7 类：leaf 132、fruit 42、stem/shoot 28、root 24、flower/anther 22、meristem 6、seed/embryo 6。
- 多组织研究（测试 study 含 ≥2 类）：**17 个 / 76 个样本**；整体 42 个 fruit 样本中只有 8 个落在可评分多组织研究里。
- 每个 held-out study 的**训练折**内才做：TPM≥1 且 ≥10 个训练样本的表达过滤，然后按 raw TPM 方差取 top 200 / top 2,000 基因；测试 study 不参与表达过滤、方差排序、方法拟合或 classifier scaling。
- 64 个 study 都跑了；47 个单组织 study 记为不可评分（`scorable=False`）。所有 17 个可评分折的测试集都恰为 2 类。**uncovered classes 只出现在不可评分的折叠中**：`GSE246016` 的 `seed/embryo`（仅该 study 有）和 `GSE65242` 的 `meristem`（仅该 study 有）；17 个可评分折的 `classes_uncovered` 为空。

### 5.1 可评分 17 折：每折样本量、组织类与 in-fold 特征（以 `raw_log2`、`n_features=2000` 显示）

| study | n_test | classes_test | classes_uncovered | n_features_selected | n_expressed_training | balanced accuracy | macro-F1 |
|---|---:|---|---|---:|---:|---:|---:|
| GSE117185 | 4 | flower/anther;leaf | — | 2000 | 25,833 | 1.0000 | 1.0000 |
| GSE126372 | 7 | leaf;root | — | 2000 | 25,870 | 0.5000 | 0.3333 |
| GSE167407 | 4 | root;stem/shoot | — | 2000 | 25,882 | 0.5000 | 0.3333 |
| GSE186754 | 4 | root;stem/shoot | — | 2000 | 25,857 | 0.5000 | 0.3333 |
| GSE195546 | 4 | root;stem/shoot | — | 2000 | 25,857 | 0.5000 | 0.3333 |
| GSE196887 | 4 | root;stem/shoot | — | 2000 | 25,848 | 0.5000 | 0.3333 |
| GSE217631 | 4 | leaf;root | — | 2000 | 25,853 | 1.0000 | 1.0000 |
| GSE220056 | 4 | leaf;root | — | 2000 | 25,885 | 1.0000 | 1.0000 |
| GSE232676 | 8 | flower/anther;leaf | — | 2000 | 25,762 | 0.7500 | 0.5556 |
| GSE235023 | 4 | fruit;leaf | — | 2000 | 25,898 | 1.0000 | 1.0000 |
| GSE245512 | 4 | fruit;leaf | — | 2000 | 25,867 | 1.0000 | 1.0000 |
| GSE267088 | 4 | leaf;stem/shoot | — | 2000 | 25,910 | 1.0000 | 1.0000 |
| GSE273944 | 8 | fruit;leaf | — | 2000 | 25,875 | 1.0000 | 1.0000 |
| GSE320482 | 4 | fruit;leaf | — | 2000 | 25,863 | 1.0000 | 1.0000 |
| GSE341900 | 4 | leaf;root | — | 2000 | 25,871 | 1.0000 | 1.0000 |
| GSE56610 | 2 | flower/anther;leaf | — | 2000 | 25,876 | 1.0000 | 1.0000 |
| GSE68500 | 3 | flower/anther;leaf | — | 2000 | 25,874 | 1.0000 | 1.0000 |

说明：`n_expressed_training` 逐折不同（25,762–25,910），直接证明表达过滤在训练折内重算，没有用测试 study。所有可评分折的 `classes_uncovered` 均为空。

### 5.2 方法级：Group A vs Group B（17 个 scorable folds，n=76）

| n_features | group | method | scorable folds | samples | BA mean (sd) | macro-F1 mean (sd) |
|---:|---|---|---:|---:|---:|---:|
| 200 | A | raw_log2 | 17 | 76 | 0.8235 (0.2299) | 0.7621 (0.3091) |
| 200 | A | yugene | 17 | 76 | 0.8137 (0.2254) | 0.7441 (0.3092) |
| 200 | A | upc_approx | 17 | 76 | 0.8235 (0.2463) | 0.7699 (0.3218) |
| 200 | A | tsp_rank | 17 | 76 | 0.8333 (0.2301) | 0.7668 (0.3063) |
| 200 | B | combat_addon | 17 | 76 | 0.7794 (0.2103) | 0.6675 (0.2876) |
| 200 | B | fsqn | 17 | 76 | 0.6127 (0.3306) | 0.5155 (0.3654) |
| 200 | B | qn_target | 17 | 76 | 0.8333 (0.2465) | 0.7734 (0.3027) |
| 2000 | A | raw_log2 | 17 | 76 | 0.8382 (0.2329) | 0.7778 (0.3143) |
| 2000 | A | yugene | 17 | 76 | 0.7990 (0.2321) | 0.7236 (0.3198) |
| 2000 | A | upc_approx | 17 | 76 | 0.8284 (0.2402) | 0.7703 (0.3213) |
| 2000 | A | tsp_rank | 17 | 76 | 0.8284 (0.2402) | 0.7703 (0.3213) |
| 2000 | B | combat_addon | 17 | 76 | 0.8480 (0.2150) | 0.7695 (0.2960) |
| 2000 | B | fsqn | 17 | 76 | 0.6961 (0.2533) | 0.5781 (0.3152) |
| 2000 | B | qn_target | 17 | 76 | 0.8284 (0.2329) | 0.7531 (0.3131) |

**组均值**：`n_features=200` 时 Group A BA 0.8235 / macro-F1 0.7607，Group B BA 0.7418 / macro-F1 0.6521（17 折、n=76）；`n_features=2000` 时 Group A BA 0.8235 / macro-F1 0.7605，Group B BA 0.7908 / macro-F1 0.7002（17 折、n=76）。`fsqn` 在 200 维时有 1 个折只预测单一类别；`fsqn` 在全部设置下都低于其余方法。

### 5.3 每类平均 recall（`n_features=2000`；17 折、n=76 中该类出现的折求均值）

| method | flower/anther | fruit | leaf | root | stem/shoot |
|---|---:|---:|---:|---:|---:|
| raw_log2 | 1.000 | 1.000 | 0.8846 | 1.000 | 0.2 |
| yugene | 1.000 | 1.000 | 0.8205 | 0.9375 | 0.2 |
| upc_approx | 1.000 | 1.000 | 0.8590 | 1.000 | 0.2 |
| tsp_rank | 1.000 | 1.000 | 0.8590 | 1.000 | 0.2 |
| combat_addon | 0.875 | 1.000 | 0.9872 | 1.000 | 0.1 |
| fsqn | 0.000 | 1.000 | 0.9744 | 0.8125 | 0.1 |
| qn_target | 1.000 | 1.000 | 0.8590 | 1.000 | 0.2 |

`stem/shoot` 的均值低，是因为它只在含 `root;stem/shoot` 的折里被预测，模型几乎总判为 root；不是特征泄漏。`seed/embryo` 与 `meristem` 在可评分折叠中没有支持样本（仅单个 study 各 6 个样本），所以表中无这两列；每折的完整 per-class recall 在 `real260_tissue_v2_loso_folds.csv`。

---

## 6. Unified RNA-SNP note

统一 RNA-SNP 注记：**study-level permutation p = 0.01905**（按 v2 派发/PI 注记引用，本次未重新计算）。该 p 值应和 RNA-SNP 样本身份/基因型结论一起报告，不能与共表达 AUROC 或技术协变量衰减混为一谈。

---

## 7. 交付物与复现

`tasks/inbox/T18_joint_767_coexpr/` 中：
- `REPORT_T18_AUDIT_FIX_AND_REPLICATION.md`（本文件）
- `m3_zerovar_fix_comparison.csv`
- `matched_k_three_axis_eval.csv`
- `gse151451_independent_replication.csv`
- `gse151451_replication_summary.json`
- `real260_tissue_v2_loso_noleak.csv`
- `real260_tissue_v2_loso_folds.csv`
- 补充：`t18_audit_summary.json`、`gse151451_module_edge_replication_detail.csv`、`real260_tissue_v2_loso_noleak_summary.json`

复现命令（`D:\plantbio-venv\Scripts\python.exe`）：

```text
python scripts/sandbox/coexpr/run_t18_audit.py
python scripts/sandbox/coexpr/run_real260_loso.py
python -m pytest -q
python scripts/sandbox/qc/preflight_selfaudit.py --report tasks/inbox/T18_joint_767_coexpr/REPORT_T18_AUDIT_FIX_AND_REPLICATION.md
```

`pytest` 在本 commit 上：**220 passed / 11 skipped**；`preflight_selfaudit.py --report` 返回 `ok=true`（0 problems）。未触碰 `PROJECT_STATE.md`、`data/canonical/`、`docs/`、`scripts/sandbox/il_pan/`、`scripts/sandbox/viz/`、`tests/test_il_pan.py`、`tasks/inbox/T16_*`。
