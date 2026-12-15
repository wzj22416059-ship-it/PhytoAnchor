# T17 · M4 双模式共表达 + `SlASAT1` ITAG4.0 位点审计 + 表皮毛/IL-BIL/果皮队列清单

- **Task ID**: `T17_m4_coexpr_asat1_and_trichome_cohort`
- **执行机**: `pc-20240723nbsk`
- **执行时间**: 2026-12-15 21:44–22:35 (+08:00)
- **输入**: `data/pilot_260/`、`data/canonical/tomato_samples_clean.csv`、`data/reference/tomato_itag4_go.gmt`、T15 引擎（零下载）
- **状态**: 全部完成；`pytest` 193 passed / 11 skipped；`preflight_selfaudit.py` 零告警

---

## 0. 先给结论

**M4b 双共识（`0.5·z(M2) + 0.5·z(M3)`）达到了 T17 的显式目标；但没有一个 M4 变体在统计上严格帕累托支配 M2 与 M3 两者。**

| 结果 | 数值 |
|---|---|
| **M4b w50**：GO 中位 AUROC（n=421 通路） | **0.64271**，≥ M2 0.64000，≥ M3 0.62893 |
| **M4b w50**：GO 均值 AUROC（n=421 通路） | **0.66263**，≥ M2 0.65957，≥ M3 0.64579 |
| **M4b w50**：技术伪边（n=499,977 随机对） | **8.71%**，远低于 M2 29.68%，约等于 M3 8.49% |
| M4b w50 vs M2 配对 Wilcoxon（n=421 通路） | 中位差 +0.00054，p=0.185 → **不显著**（212 更好 / 199 更差） |
| M4b w50 vs M3 配对 Wilcoxon（n=421 通路） | 中位差 +0.01459，p=5.25×10⁻¹⁵ → 显著优于 M3 |

**准确表述**：M4b w50 保住了 M2 的 GO 水平（点估计，配对检验不显著），同时把技术伪边从 M2 的 29.68% 压到 8.71%（约 3.4 倍），代价是相对 M3 的伪边高 0.22 个百分点、换回 +1.46 pp 中位 GO / +1.68 pp 均值 GO。

**靶心口径下**：按 T17 指定"GO ≥ M2 的 0.640 且伪边 ≤ 10–12%"，通过者为 **M4b w50 与 M4b w25**（n=421 通路、n=499,977 随机对）。通过靶心的两种方法中，w50 是唯一在 **median 与 mean 两种 GO 聚合口径都 ≥ M2** 的方法（w25 的均值 GO 0.65744 < M2 0.65957，仅在 median 口径达标）；w75 虽然 median/mean 也 ≥ M2，但伪边 17.06% 超出靶心。

**没有严格支配**：median+伪边的前沿只有 `M4b_dual_consensus_w25`；mean+伪边的前沿是 `w25 / w50 / w75`。不存在同时支配 M2 与 M3（在两种 GO 聚合口径上都成立）的方法——详见 §5。

**M4a**（只回归 5 个技术协变量）：GO 中位 0.62959（n=421 通路），与 M3 0.62893 同量级（配对 p=0.165，n=421 通路）；伪边 8.63%，与 M3 8.49% 同量级；**没有达到 M2 的 GO**，但它是 ASAT 模块回收最好的 M4（见 §7）。

**M4c 器官分层**：leaf 0.59845、fruit 0.56494（n=421 通路），比 M3 还差——**不推荐**（原因：器官内样本太少，leaf 23 studies/112 samples，fruit 4 studies/22 samples）。

**SlASAT1**：`Solyc12g006330` 在 ITAG4.0 CDS（`grep` 计数 0）、33,950 基因矩阵、GMT 中都不存在，也不在 125 个被 salmon 合并的转录本里。`Solyc12g006*` 带内 103 个基因中只有 1 个在 GO:0016747（`Solyc12g006820`），仅标 `CANDIDATE_PENDING_BLAST`（**不猜**）。

**队列清单**：canonical 的 3,206 个 clean 行里 **0 个 IL/BIL/S. pennellii/LA0716 样本**；357 个样本提到 `M82`，但它们只是 M82 亲本/轮回亲本，不是渐渗系。真实 IL/BIL 来自 DAT01 元数据（859 个唯一 GSM，7 个 GSE），已以 `source=DAT01_metadata` 并入清单并在报告中标明。

---

## 1. 数据与方法

- **矩阵**：33,950 转录本 → 过滤（TPM≥1 且 ≥10 个样本）后 **25,922 表达基因 × 260 样本**；64 个研究。
- **组织（`tissue_v2`）分布**：leaf 132 / fruit 42 / stem-shoot 28 / root 24 / flower-anther 22 / meristem 6 / seed-embryo 6。
  > 注：T15 的 LOSO 用的是粗分 `tissue` 列，把 42 个 fruit 归到了 other/unknown；T17 在 `load_metadata` 中补了 `tissue_v2` 与 `fastp_gc_content` 两列（不改变 T15 的既有输出）。下次 tissue LOSO 应该改用 `tissue_v2`。
- **T15 复现**：相同 seed 2026、相同抽样代码，GO 抽样 151,696 对（421 条通路 ≥5 个表达基因），伪边抽样 499,977 对随机基因对。T15 的三个参照值精确复现：M0 中位 0.62216、M2 0.64、M3 0.62893。

### 1.1 三个 M4 家族

| 代号 | 定义 | 参数/计数 |
|---|---|---|
| `M4a_tech_residual` | 对 `log2(TPM+1)` **只回归** protocol 哑变量 + chloroplast_read_frac + rrna_read_frac + salmon_percent_mapped + fastp_gc_content（**不含 study / 器官**），再取残差的全局 Spearman | 设计矩阵 6 列（截距+1 协议+4 数值） |
| `M4b_dual_consensus` | `tanh(w·atanh(r_M2) + (1−w)·atanh(r_M3))` | w = 0.25 / 0.50 / 0.75；另做 min-percentile 排名共识 |
| `M4c_organ_stratified_m3` | 组织内（`tissue_v2` = leaf 或 fruit）再做 M3 的 study 内 Fisher-z | leaf: 23 studies / 112 samples；fruit: 4 studies / 22 samples |

`M4b_rank_consensus`（min-percentile）是**排序分数不是相关系数**：GO AUROC 有效（0.63093，n=421 通路），但 |r|≥0.5 的伪边衰减指标不适用，已从伪边/Pareto 表中排除。

---

## 2. GO 通路基准（421 条通路，151,696 对）

| method | GO 中位 AUROC（n=421 通路） | GO 均值 AUROC（n=421 通路） | 全局 AUROC（n=151,696 对） | 技术伪边（n=499,977 对） | 强边数 |
|---|---|---|---|---|---|
| M0_naive_tpm_pearson | 0.62216 | 0.64733 | 0.60302 | 0.1492 | 28,658 |
| M1_log2_pearson | 0.63774 | 0.65625 | 0.60841 | 0.3646 | 64,902 |
| M2_global_spearman | 0.64000 | 0.65957 | 0.61033 | 0.2968 | 54,296 |
| M3_phytoanchor_within_study_meta | 0.62893 | 0.64579 | 0.60170 | 0.0849 | 23,878 |
| M3b_protocol_clean | 0.61086 | 0.63155 | 0.59396 | 0.2667 | 29,398 |
| M4a_tech_residual | 0.62959 | 0.64970 | 0.60923 | 0.0863 | 20,890 |
| **M4b_dual_consensus_w50** | **0.64271** | **0.66263** | **0.61260** | **0.0871** | 32,663 |
| **M4b_dual_consensus_w25** | **0.64444** | **0.65744** | 0.60899 | **0.0652** | 26,533 |
| M4b_dual_consensus_w75 | 0.64000 | 0.66284 | 0.61273 | 0.1706 | 42,177 |
| M4b_rank_consensus | 0.63093 | 0.65467 | 0.60739 | 不适用 | 不适用 |
| M4c_organ_leaf | 0.59845 | 0.62432 | 0.58735 | 0.2889 | 38,386 |
| M4c_organ_fruit | 0.56494 | 0.57708 | 0.55224 | 0.4204 | 61,542 |

### 2.1 配对 Wilcoxon（同一批 421 条通路，双侧）

| 对比（n=421 通路） | 中位差 | 均值差 | p（双侧） | 前者更好 / 更差 |
|---|---|---|---|---|
| M4b w50 vs M2 | +0.00054 | +0.00306 | 0.185 | 212 / 199 |
| M4b w50 vs M3 | +0.01459 | +0.01684 | 5.25×10⁻¹⁵ | 289 / 122 |
| M4b w25 vs M2 | −0.00486 | −0.00213 | 0.0535 | 180 / 226 |
| M4b w25 vs M3 | +0.00926 | +0.01165 | 1.10×10⁻¹⁸ | 296 / 112 |
| M4b w75 vs M2 | +0.00227 | +0.00327 | 0.000172 | 235 / 169 |
| M4b w75 vs M3 | +0.01704 | +0.01705 | 5.96×10⁻¹¹ | 276 / 137 |
| M4a vs M2 | −0.00255 | −0.00986 | 0.000629 | 187 / 224 |
| M4a vs M3 | +0.00314 | +0.00392 | 0.165 | 216 / 200 |
| M4a vs M0 | +0.00227 | +0.00238 | 0.644 | 214 / 203 |
| M4b w50 vs M3b | +0.02587 | +0.03107 | 3.95×10⁻²⁰ | 296 / 121 |

**必须说明的陷阱（Simpson 式）**：w25 的边缘中位 AUROC 是全场最高 0.64444（n=421 通路），但它与 M2 的**配对差值中位数是 −0.00486**（180 条通路更好 / 226 条更差，p=0.0535，n=421 通路）。边缘中位数 ≠ 配对差中位数。因此不能拿"边缘中位最高"去宣称 w25 优于 M2——只能说它在 median 口径上"达标"。

---

## 3. 技术伪边泄漏（定义同 T15）

在 499,977 个随机基因对中取每种方法判为"共表达"的强边（|r|≥0.5），用 `log2(TPM+1)` 对 **protocol + chloroplast + rRNA + study 哑变量**做回归取残差（T15 的偏相关参照），衰减 = 1 − |r_partial| / |r_raw|；**技术伪边** = 衰减 > 0.5。

| method | 强边数 | 中位衰减 | 技术伪边占比 | 完全消失（|r_part|<0.3）占比 |
|---|---|---|---|---|
| M0 | 28,658 | 0.2599 | 0.1492 | 0.1674 |
| M1 | 64,902 | 0.4148 | 0.3646 | 0.3457 |
| M2 | 54,296 | 0.3711 | 0.2968 | 0.3056 |
| M3 | 23,878 | 0.1830 | 0.0849 | 0.1091 |
| M3b | 29,398 | 0.3181 | 0.2667 | 0.2821 |
| M4a | 20,890 | 0.1633 | 0.0863 | 0.1099 |
| M4b w50 | 32,663 | 0.2178 | **0.0871** | 0.1124 |
| M4b w25 | 26,533 | 0.1775 | **0.0652** | 0.0877 |
| M4b w75 | 42,177 | 0.2895 | 0.1706 | 0.1987 |
| M4c leaf | 38,386 | 0.3661 | 0.2889 | 0.2985 |
| M4c fruit | 61,542 | 0.4217 | 0.4204 | 0.3940 |

**技术伪边最少**：M4b w25（6.52%）< M3（8.49%）< M4a（8.63%）≈ M4b w50（8.71%）≪ M2（29.68%）。

---

## 4. Pareto 判定（严格，两种 GO 聚合分别算）

目标：GO 越高越好、伪边越低越好。

| 口径 | 前沿方法 | 说明 |
|---|---|---|
| GO 中位 + 伪边 | `M4b_dual_consensus_w25` | w25 中位 0.64444、伪边 6.52%，支配 w50（0.64271/8.71%）、w75、M2、M3 |
| GO 均值 + 伪边 | `M4b_dual_consensus_w25`、`M4b_dual_consensus_w50`、`M4b_dual_consensus_w75` | w50 均值 0.66263 高于 M2、伪边 8.71%；w75 均值最高 0.66284 但伪边 17.06%；w25 均值 0.65744 最低但伪边最低 6.52% |

**T17 指定靶心**（GO 中位 ≥ M2 的 0.640，伪边 ≤ 0.12）：**通过 = M4b w50、M4b w25**（均为 n=421 通路、n=499,977 随机对）。

| 判断 | w50 | w25 |
|---|---|---|
| GO 中位 ≥ M2 0.640（n=421 通路） | 是（0.64271） | 是（0.64444） |
| GO 均值 ≥ M2 0.65957（n=421 通路） | 是（0.66263） | **否**（0.65744） |
| 伪边 ≤ 12%（n=499,977 对） | 是（8.71%） | 是（6.52%） |
| 相对 M2 配对 Wilcoxon（n=421 通路） | 不显著（p=0.185） | 不显著（p=0.0535，配对中位 −0.00486） |
| 相对 M3 配对 Wilcoxon（n=421 通路） | 显著更好（p=5.25×10⁻¹⁵） | 显著更好（p=1.10×10⁻¹⁸） |
| 支配 M2（中位/均值口径） | 中位与均值都 ≥，伪边低 → **支配** | 中位 ≥、均值 < → 不支配（均值口径） |
| 支配 M3（中位/均值口径） | 中位与均值 ≥，但伪边 8.71% > 8.49% → **不支配** | 两种口径都 ≥ 且伪边低 → **支配** |

**一句话**：**没有单一 M4 同时严格支配 M2 与 M3**；M4b w50 是"保住 M2 的 GO、并把伪边压到接近 M3"的折中；M4b w25 则走"伪边更低、但均值 GO 略低于 M2"的另一侧。两者都在 T17 的 target（GO ≥ M2 median、伪边 ≤ 10–12%）内。

---

## 5. SlASAT1 ITAG4.0 位点审计

| 项 | 结果 |
|---|---|
| 目标 `Solyc12g006330` 在 33,950 基因矩阵中 | **不存在** |
| 在 ITAG4.0 CDS FASTA 中（`grep -c`） | **0**（文件有 34,075 条序列） |
| 在 salmon 合并的 125 条中 | **不存在**（仅 `Solyc12g006313.1.1`、`Solyc12g010755.1.1` 属 12g 带） |
| 在 GO GMT 中 | **不存在** |
| `Solyc12g006*` 带内基因数（矩阵） | 103 |
| 带内 GO:0016747（酰基转移酶，转移非氨基酰基）基因数 | **1**：`Solyc12g006820` |

**唯一候选** `Solyc12g006820`（`CANDIDATE_PENDING_BLAST`）：

- 表达：TPM>0 于 46/260 样本；TPM≥1 于 7/260；均值 0.57；最大 89.68（很稀疏）
- GO：`GO:0016747|acyltransferase activity, transferring groups other than amino-acyl groups`；`GO:0006633|fatty acid biosynthetic process`

> **不能认定它是 SlASAT1。** 它离 `Solyc12g006330` 位点较远（006820 vs 006330），且同带其他邻位基因（006320、006340、006350、006370、006380）都没有 GO:0016747 注释。要确认必须做序列比对（BLAST ASAT1 蛋白/CDS 对 ITAG4.0 蛋白组），本轮不做猜测。完整 103 个带内基因的表见 `slasat1_itag4_locus_audit.csv`。

日志：`Solyc12g006*` 全部 103 个基因的表达、GO 注释、是否在 GO:0016747 都已在 `slasat1_itag4_locus_audit.csv`。

---

## 6. ASAT1-4 模块在 M4 下的重评

bait 仍是 T15 的 3 个在矩阵中的基因：`Solyc04g012020`（ASAT2）、`Solyc11g067270`（ASAT3）、`Solyc01g105580`（ASAT4，强制纳入）；ASAT1 缺失（见 §5）。

### 6.1 回收（排序池 25,923 个基因）

| method | 平均百分位 | ASAT2 排名 | ASAT3 排名 | ASAT4 排名 |
|---|---|---|---|---|
| M1_log2_pearson | 0.99798 | 56.0 | 74.5 | 29.5 |
| **M4a_tech_residual** | **0.99625** | **30.5** | **119.5** | **144.5** |
| M2_global_spearman | 0.98789 | 495.5 | 367.5 | 82.0 |
| M0_naive_tpm_pearson | 0.98661 | 316.0 | 397.0 | 331.5 |
| M4b_dual_consensus_w50 | 0.98534 | 700.5 | 366.5 | 76.0 |
| M3_phytoanchor_within_study_meta | 0.95758 | 2164.5 | 880.5 | 256.5 |
| M4c_organ_leaf | 0.93128 | 3615.5 | 595.0 | 1137.0 |
| M3b_protocol_clean | 0.65807 | 13823.5 | 10831.0 | 1939.0 |
| M4c_organ_fruit | 0.28696 | 19579.5 | 19340.0 | 16533.5 |

**M4a 是 M4 中回收最好的，且接近 M1**：ASAT2/3/4 排名 30.5/119.5/144.5（池 25,923 基因）。M4b w50 在 ASAT 回收上不如 M4a（平均百分位 0.98534 vs 0.99625）——GO 最优的 M4b 在 ASAT 上不是最优的，说明**共表达基准的排名会随评价任务（GO vs ASAT）变化**，不要用单一指标把方法定死。

### 6.2 Top-50 候选（M4a，`asat_m4_top50_candidates.csv`）

- 前 3：`Solyc12g100190`（平均排名 18.7）、`Solyc07g043630`（25.3）、`Solyc07g043680`（40.7，GO:0003860 3-羟基异丁酰-CoA 水解酶）
- 相对 M0 排名增益 >1000 的基因：**3/50**（T15 的 M3 列表里是 24/50）
- 说明：M4a 排名更接近 M0（因为 M4a 只去技术协变量，不放大），所以"被 M4a 从 1000 名外救回"的数量自然少；该清单是**假设生成**，没有独立验证。

---

## 7. 队列清单 `data/manifests/tomato_trichome_il_coexpr_v1.csv`

### 7.1 输入事实

- canonical 总行数 3,261（含 107 个跨 GSE 的重复 GSM）；**`qc_status != EXCLUDE` 的行数 = 3,206**（PASS 3156 + WARN 50，正好等于任务单说的"3,206 clean tomato samples"）；去重后 3,099 unique GSM；pilot_260 含 260 个 GSM。
- 关键词扫描列：`title, source, chars, tissue_raw, tissue_v2, label, treatment, stage`（小写）。
- **严格 IL/BIL 关键词（IL/BIL/pennellii/LA0716）在 canonical 命中 0**——canonical 完全没有渐渗系样本。
- canonical 提到 `M82` 的 357 个样本（20 个研究）是 M82 亲本/轮回亲本品种样本，**不是 IL/BIL 渐渗系**。
- 真实 IL/BIL 来自 DAT01 元数据（`M82_LA0716_RNAseq_runs.csv`）：`material_class ∈ {IL, BIL}` 共 2,587 run，去重后 **859 个唯一 GSM（7 个 GSE）**，不在 canonical 中。

### 7.2 汇总表（按类别与来源）

| category | source | 样本数 | 研究数 | 不在 pilot_260 的新样本数（新研究数） |
|---|---|---|---|---|
| trichome | canonical | 40 | 4 | 34（4） |
| pericarp_ripening | canonical | 282 | 26 | 265（25） |
| il_bil | canonical（M82 parent only） | 357 | 20 | 298（未单独计） |
| il_bil | DAT01_metadata（true IL/BIL） | 859 | 7 | 859（7） |
| **il_bil 合计** | — | **1,216** | **27** | **1,157（26）** |
| **全部** | — | **1,538 行 / 1,516 unique GSM** | — | **1,456 行新样本（1,440 unique GSM）** |

（8 个样本同时命中 trichome 与 M82，14 个同时命中 pericarp 与 M82，所以 1,538 行对应 1,516 unique GSM；pilot_260 重叠 82 行。）

**关键拆分**（`il_bil_breakdown`）：

| il_bil 来源 | 样本数 |
|---|---|
| canonical strict IL/BIL/pennellii/LA0716 | **0** |
| canonical M82 keyword（parent cultivar only） | 357 |
| DAT01 true IL/BIL（7 GSE） | 859 |

**7 个 DAT01 IL/BIL GSE**：`GSE151451`、`GSE245472`、`GSE23562`、`GSE338566`、`GSE87162`、`GSE97206`、`GSE128409`。
**4 个 trichome GSE**：`GSE117766`、`GSE118065`、`GSE123543`、`GSE159050`。
**26 个 pericarp/ripening GSE**：见 `cohort_manifest_summary.json`。

### 7.3 字段与标记

清单列：`gsm, gse, tissue_v2, canonical_cultivar, category, already_in_pilot260, source, match_basis, line_name, line_class`。

- canonical 行 `source=canonical`、`match_basis` 记录命中的关键词（如 `trichome;glandular`、`pericarp;breaker`），或注明 `M82_parent_cultivar_only`。
- DAT01 行 `source=DAT01_metadata`、`match_basis` 为 `IL line (IL7-5)` 之类、`line_class=IL/BIL`；`tissue_v2` 由 `tissue_text` 启发式映射（Root/Roots→root，Skin fruit tissue/Pericarp→fruit，leaf→leaf，young seedlings aerial tissue/aerial part→whole_plant/seedling）；`canonical_cultivar` 记 "M82 x S. pennellii LA0716"。
- **保留所有命中样本并给 `already_in_pilot260` 真值**；任务单说 "excluding samples already completed in pilot_260"，本清单的**扩展集 = `already_in_pilot260 == False` 的 1,456 行（1,440 unique GSM）**。若你希望直接删掉 pilot 样本，再告诉我即可。

---

## 8. 限制

1. **GO 差异很小**：M4b w50 对 M2 的中位差 +0.00054（n=421 通路）、均值差 +0.00306，配对 Wilcoxon p=0.185；不能声称显著优于 M2。
2. **M4a 只去除了 5 个可测技术协变量**；未测的批次、RNA 降解等仍未去除；因此 M4a 的伪边 8.63% 仍与 M3 的 8.49% 同量级，没有显著更好。
3. **M4c 器官分层样本量极小**（fruit 只有 4 studies / 22 samples；leaf 23 studies / 112 samples）；器官内 Fisher-z 聚合丢失了跨研究共享的共表达信号，故差。
4. **`M4b_rank_consensus`** 不是相关系数，不能用 |r|≥0.5 的伪边指标评价；本报告只报告它的 GO AUROC（n=421 通路）。
5. **`SlASAT1` 仍无法确定**：唯一 GO:0016747 候选 `Solyc12g006820` 需要 BLAST 验证；ASAT2/3/4 本身表达很低（TPM≥1 于 12/42/5 个样本），阳性对照功效天生不足。
6. **IL/BIL 数据来自 DAT01 元数据而非 canonical**：DAT01 的 IL/BIL 有 859 unique GSM（7 GSE）在 canonical 里一个都没有；本轮把它并入清单是跨源补充，已在 manifest 中显式标 source，请 PI 决定是否采用。`tissue_v2` 与 `canonical_cultivar` 对 DAT01 行是启发式映射/占位，需要进一步核查。
7. T15/T17 的 GO 与伪边采样均为单一 seed（2026）；本报告没有做多 seed 稳定性检查。

---

## 9. 交付物

`tasks/inbox/T17_coexpr_m4_and_cohort/`：

| 文件 | 内容 |
|---|---|
| `REPORT_T17_M4_AND_COHORT.md` | 本报告 |
| `m4_coexpr_pareto_summary.json` | 全部数字、421 通路逐方法、配对 Wilcoxon、Pareto 前沿、各方法标志 |
| `m4_go_pathway_auroc.csv` | 421 通路 × 12 方法 AUROC |
| `m4_artifact_leakage.csv` | 伪边衰减指标（n=499,977 随机对） |
| `asat_m4_top50_candidates.csv` | Top-50 候选（M4a 排名、M0/M3 对比、GO 注释） |
| `asat_m4_bait_recovery.csv` | 9 种方法 × 3 个 bait 的回收/排名/百分位 |
| `slasat1_itag4_locus_audit.csv` | `Solyc12g006*` 103 个基因的表达与 GO 注释 |
| `cohort_manifest_summary.json` | 队列类别/来源/研究数汇总 |

主清单：`data/manifests/tomato_trichome_il_coexpr_v1.csv`。
代码：`scripts/sandbox/coexpr/m4_engine.py`、`run_m4_benchmarks.py`、`build_trichome_cohort.py`；`coexpr_engine.load_metadata` 增加 `tissue_v2` 与 `fastp_gc_content` 两列。测试：`tests/test_coexpr_engine.py` 61 项全部通过（全套 193 passed / 11 skipped）。
