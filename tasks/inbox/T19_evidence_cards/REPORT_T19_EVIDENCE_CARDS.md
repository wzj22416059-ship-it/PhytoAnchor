# T19 · Multi-GSE 研究去重 + 结构化共表达证据卡 + `SlASAT1` 序列实锤

- **Task ID**: `T19_evidence_cards_gse_dedup_and_asat1`
- **执行机**: `pc-deepseek`
- **执行日期**: 2026-12-16
- **输入（零大文件下载）**: `data/pilot_260/tomato_full_tpm_matrix.tsv.gz`、`data/pilot_260/tomato_full_qc_fingerprints.csv`、`data/canonical/tomato_samples_clean.csv`、`data/manifests/tomato_pilot_284_srr_resolved.csv`、`data/reference/tomato_itag4_go.gmt`、本机 WSL 参考目录中的 `ITAG4.0_cds.fasta`（SHA256 校验通过，34,075 条 CDS）
- **状态**: 全部完成；T19 测试 13 passed；整套 `pytest` **254 passed / 11 skipped**（Windows 主机需将 Git Bash 放在 PATH 前部，见 §4）；`preflight_selfaudit.py --report` **0 problems**
- **合规**: 未修改 `PROJECT_STATE.md`、`README.md`、`data/canonical/`、`docs/`、`scripts/sandbox/il_pan/`、`scripts/sandbox/viz/`、`tests/test_il_pan.py`、`tasks/inbox/T16_*`。

---

## 0. 先给结论

1. **35 个 multi-GSE GSM 已完成确定性去重**：260 个 pilot GSM 在 canonical + manifest 中合并出 **71 个 GSE**；以共享 GSE 建连通分量后得到 **64 个 canonical studies**（首行去重也是 64，尾行去重是 65；首/尾均不是确定性规范）。六个多 GSE 分量的 35 个 GSM 全部保持在同一 canonical study 中。10 次元数据行乱序后 canonical 映射、study 数、study 分区、M3 签名和 LOSO fold 分区 **全部 100% 相同**。
2. **17 折零泄漏 `tissue_v2` LOSO 与 T18 数值完全一致**：17 个可评分 study、76 个样本、64 个总 study；T19 的 14 行 × 12 列方法级汇总与 T18 已验证结果逐列相等（不是“接近”，是 `DataFrame.equals` 为 True）。
3. **结构化证据卡已落地**：逐基因对输出 `r_global`、`r_within`（M3 `nan_mask`）、`r_leaf_within`、`r_fruit_within`、`n_valid_studies`、`n_valid_samples`、`missing_reason`、`N_eff`、DerSimonian-Laird `tau2`/`I2`、`simpson_conflict`、drop-1 上/下界与 `sign_stable_drop1`、以及嵌套技术敏感性 `delta_r_proto_rrna` / `delta_r_plus_chloro`。共导出 LCYE/PSY1/RIN 与 ASAT2/3/4/Solyc12g006820 的 7 × 50 张证据卡。
4. **`SlASAT1` 序列实锤：ITAG4.0 CDS 中真正缺失**。NCBI RefSeq `NM_001329403.1`（1281 nt，翻译为 426 aa，与 UniProt `A0A3Q7JRD5` 完全一致）在 34,075 条 ITAG4.0 CDS 中无任何精确 CDS 匹配、无任何精确蛋白匹配；`Solyc12g006330` header 不存在。此前候选 `Solyc12g006820` 的 ITAG4.0 蛋白为 500 aa，与 SlASAT1 的 8-mer 交集 **0/419**；它不是 SlASAT1。最接近的 ITAG4.0 蛋白也只共享 5/419 个 8-mer（约 1.2%），只是 BAHD 家族背景，不足以支持任何替代位点。

---

## 1. Subtask 1：35 个多 GSE GSM 与 canonical study

### 1.1 审计与算法

- `multi_gse_audit_260.csv` 列出 **35** 个 `n_gse > 1` 的 GSM（全部 `n_gse = 2`），每行包含完整 `gse_memberships`、`canonical_study`、`canonical_study_gses`，以及当前 canonical 首行/尾行标签（用于审计 64 vs 65 的来源）。
- `study_dedup.py` 的 canonical 规则：
  1. 对每个 GSM 取 canonical 与 manifest 的 GSE **并集**（集合化，重复行不改变结果）。
  2. 以 GSE 为节点、以“同一 GSM 同时属于两个 GSE”为边建图；用连通分量把会跨 SuperSeries/SubSeries 重叠的 GSE 合并。
  3. 每个分量取“覆盖本分量 GSM 数最多的 GSE”作为 canonical study ID（若并列则取字典序最小 GSE）；每个分量包含的所有 GSM 都获得该 ID。
- 结果：260 GSM → **71 个 GSE** → **64 个 canonical studies**；35 个 multi-GSE GSM 分布在 6 个多 GSE 分量中。

| canonical study | 多-GSE GSM 数 | 分量内全部 GSE |
|---|---:|---|
| GSE119493 | 2 | GSE119493; GSE119565 |
| GSE148526 | 2 | GSE148526; GSE148527 |
| GSE206365 | 15 | GSE206362; GSE206363; GSE206365 |
| GSE210589 | 6 | GSE210589; GSE210590 |
| GSE246016 | 6 | GSE246016; GSE246018 |
| GSE303938 | 4 | GSE303938; GSE303939 |

`canonical_study_map_260.csv` 给出全部 260 个 GSM 的 canonical 归属。

### 1.2 10 次行乱序不变性（canonical + M3 + fold 分区）

- `study_dedup_shuffle_invariance.json`：10 次对 canonical 与 manifest 行独立 `permutation` 后：
  - `identical_mapping = True`
  - `identical_study_count = True`（始终 64）
  - `identical_partition = True`
  - 映射指纹 `e9e2060f2babab5ad70f12647b721ae03c14e429a706d09c87a52b7a0b25f447`
  - 分区指纹 `76c51fa40865605ace047f28b99be51f1b305f746196f99f6733b91843daf0e8`
- `study_dedup_score_invariance.json`：另外对 10 次乱序后的 GSE 标签在真实表达矩阵的 400 基因 / 198 对子集上重算 M3（`zero_var_mode="nan_mask"`，min_n=4）：
  - `all_mapping_equal = True`
  - `all_m3_equal = True`（逐元素，`equal_nan=True`）
  - `all_m3_used_equal = True`
  - `all_fold_partition_equal = True`
  - M3 签名 `0ec578eca9b389b1fc21fdd8bb6c0ce50898f3e0b6b1832d8b7da89aa82ed751`
- 结论：10 次乱序不会改变任何 canonical study 归属、研究数，也不会改变 M3 分数或 LOSO 的测试折组成。

### 1.3 用 canonical study 重跑 `run_real260_loso.py`

`run_real260_loso.py` 现在在 `load_metadata` 后调用 `attach_canonical_studies()`，将 `meta["study"]` 替换为 canonical study（原始 GSE 标签保留在 `study_original_gse`）。输出已写入 T19 目录：`real260_loso_canonical_study.csv`（方法级汇总）与 `real260_loso_canonical_study_folds.csv`（逐折）。核心稳定性：

- 17 个可评分 folds、76 个样本、64 个研究总数；17 折中每折测试集仍为 2 个组织类。
- 与 T18 已验证的 `real260_tissue_v2_loso_noleak.csv` 比较：**14 行 × 12 列完全相等**（`n_features`、`group`、`method`、`n_folds_total`、`n_folds_scorable`、`n_samples_scorable`、`balanced_accuracy_mean/sd`、`macro_f1_mean/sd`、`folds_predicting_one_class` 及逐类 recall 全部一致；`DataFrame.equals` 为 True）。首行 canonical 与 T19 canonical 只在 label 上改变了 10 个非可评分 study 的 GSE 名，study 分组不变。
- 方法级汇总（`n_features` 200 / 2000；每个值均为 17 个可评分 folds、n=76 的均值）：

| n_features | Group A BA | Group A macro-F1 | Group B BA | Group B macro-F1 |
|---:|---:|---:|---:|---:|
| 200 | 0.8235 | 0.7607 | 0.7418 | 0.6521 |
| 2000 | 0.8235 | 0.7605 | 0.7908 | 0.7002 |

结论：**Group A 约 0.82 的 LOSO 结果完全稳定**；canonical 去重没有引入任何数值变化，只消除了 meta 行序决定的标签歧义。

---

## 2. Subtask 2：结构化共表达证据卡

### 2.1 字段与定义

- 研究标签：canonical 64 studies；主分析使用 44 个 n≥4 的 study（222 个样本），leaf 使用 23 个 study（112 个样本），fruit 使用 4 个 study（22 个样本）。
- `r_global`：M2（260 样本 global Spearman）。
- `r_within`：M3，逐 study 做 rank/standardize，`zero_var_mode="nan_mask"`，权重 `w_s = n_s - 3`，要求有效 study ≥2；仅在该研究内两个基因都非零方差时计入。
- `r_leaf_within` / `r_fruit_within`：在 `tissue_v2 == leaf/fruit` 的样本子集内分别做相同的逐 study M3；有效 study 数 <2 时为 NaN（另输出 organ 级有效 study/sample 数）。
- `N_eff`：`(Σ w_s)^2 / Σ w_s^2`，严格只对该基因对的有效 studies 求和；权重为 M3 的 `n_s - 3`。测试中的 `[0.90] + [0.01]*10` 返回 **1.2330**（≈1.23）。
- `tau2` / `I2`：对有效 studies 的 Fisher-z 做 DerSimonian-Laird 随机效应异质性；`tau2` 在 Fisher-z 尺度，`I2` 同时输出比例（0–1）与百分数 `I2_percent`。测试中 `z=[0,2,4]`、等权得到 `tau2=3.0`、`I2=0.75`。
- `simpson_conflict`：`sign(r_global) != sign(r_within)` 且 `min(|r_global|, |r_within|) >= 0.25` 时为 True；测试中的 `+0.8 / -0.8` 为 True。
- drop-1：逐个删除有效 study 后重算 Fisher-z 池，`r_within_min_drop1` / `r_within_max_drop1` / `sign_stable_drop1`（只要某个可计算的 drop-1 与完整 r_within 异号即为 False）；`n_drop1_valid` 记录可计算 drop-1 的 study 数。
- 技术敏感性（不是“false-positive rate”）：把 `log2(TPM+1)` 分别对两组嵌套设计做 OLS 残差，再对残差秩做 Spearman，得到 `r_resid_proto_rrna`（仅 protocol + rrna_read_frac + salmon_percent_mapped）与 `r_resid_plus_chloro`（再加 chloroplast_read_frac）；`delta_r_* = r_global - r_resid_*`。未调用任何“纯技术假阳性率”标签。
- Top-50 选择：优先层为 `missing_reason == OK`（≥2 有效 study）且 `sign_stable_drop1 == True` 且 `n_valid_studies >= 5`，层内按 `|r_within|` 再按 `|r_global|` 排序；不足 50 时才从更低层补足。导出的 7 × 50 行全部处于首选层（`missing_reason` 全为 OK，`n_valid_studies` 5–44，sign_stable_drop1 全为 True，`n_drop1_valid` 5–44）。

### 2.2 全候选空间诊断（每个 bait 25,923 个候选，排除自身）

| bait | `missing_reason=OK` | `INSUFFICIENT_STUDIES` | Simpson conflict | 首选层 stable 且 n≥5 |
|---|---:|---:|---:|---:|
| LCYE | 25,905 | 18 | 64 | 20,163 |
| PSY1 | 25,905 | 18 | 388 | 18,861 |
| RIN | 25,859 | 64 | 78 | 15,039 |
| ASAT2 | 25,896 | 27 | 1 | 17,583 |
| ASAT3 | 25,892 | 31 | 14 | 18,282 |
| ASAT4 | 25,654 | 269 | 1 | 12,747 |
| Solyc12g006820 | 25,710 | 213 | 0 | 13,383 |

`ZERO_VAR_ALL` 在七个 bait 中没有出现；主要缺失原因是有效 study 数不足（尤其 ASAT4 与 Solyc12g006820 低表达）。Simpson 冲突确实存在，说明单看 w50 会丢失方向生物学：例如 PSY1 与 `Solyc01g099400` 的 `r_global=+0.386`、`r_within=-0.391`（n=44，N_eff=20.56；leaf=-0.526、fruit=+0.377），LCYE 与 `Solyc09g025210` 为 `r_global=-0.386`、`r_within=+0.698`（n=11，N_eff=7.90；fruit=+0.971）。两者都会被 `simpson_conflict=True` 明确标记而不是取平均归零。

### 2.3 导出的 Top-3（完整 50 行在 CSV 中，按上面规则排序）

| bait | 第1候选（r_within, n_valid） | 第2候选 | 第3候选 |
|---|---|---|---|
| LCYE | Solyc04g055130 (−0.936, 7) | Solyc07g009020 (−0.910, 6) | Solyc07g020735 (−0.910, 6) |
| PSY1 | Solyc11g028165 (−0.974, 5) | Solyc07g008980 (−0.914, 6) | Solyc09g091580 (+0.883, 44) |
| RIN | Solyc08g048395 (+0.999, 8) | Solyc06g005930 (+0.993, 5) | Solyc04g009070 (+0.918, 8) |
| ASAT2 | Solyc01g017790 (+0.798, 6) | Solyc01g079560 (+0.782, 7) | Solyc06g008650 (−0.780, 6) |
| ASAT3 | Solyc09g055717 (+0.933, 5) | Solyc07g009020 (−0.889, 5) | Solyc07g020735 (−0.889, 5) |
| ASAT4 | Solyc07g056704 (+0.963, 5) | Solyc06g150115 (+0.954, 6) | Solyc10g055210 (+0.947, 6) |
| Solyc12g006820 | Solyc02g078100 (+0.985, 6) | Solyc12g042370 (+0.983, 9) | Solyc12g098200 (+0.981, 5) |

这些 Top-50 全部是首选层；其中 ASAT 模块的强候选（如 ASAT3 与 `Solyc07g009020`/`Solyc07g020735` 负相关）在 leaf/fruit 上会显示方向差异，这正是证据卡要保留的信息。

### 2.4 已知模块对示例（完整字段在 CSV 中）

| pair | r_global | r_within | n_valid | N_eff | leaf / fruit | tau2 / I2 | drop-1 范围 | stable | Simpson | delta proto / +chloro |
|---|---:|---:|---:|---:|---|---:|---|---|---|---|
| LCYE–PSY1 | 0.251 | 0.294 | 43 | 19.66 | 0.507 / −0.491 | 1.569 / 0.755 | 0.243..0.359 | True | False | 0.140 / 0.144 |
| LCYE–RIN | −0.276 | −0.075 | 28 | 13.06 | −0.014 / 0.087 | 0.384 / 0.472 | −0.113..0.022 | False | False | 0.092 / 0.054 |
| PSY1–RIN | 0.277 | 0.222 | 28 | 13.06 | 0.093 / 0.744 | 0.222 / 0.340 | 0.154..0.286 | True | False | −0.014 / −0.027 |
| ASAT2–ASAT3 | 0.380 | 0.373 | 30 | 14.24 | 0.481 / −0.311 | 0.891 / 0.673 | 0.192..0.427 | True | False | −0.065 / −0.065 |
| ASAT2–ASAT4 | 0.282 | 0.442 | 15 | 5.69 | 0.369 / NaN | 0.526 / 0.541 | 0.340..0.526 | True | False | −0.064 / −0.045 |
| ASAT3–ASAT4 | 0.445 | 0.689 | 14 | 5.41 | 0.714 / NaN | 1.007 / 0.700 | 0.624..0.779 | True | False | 0.014 / −0.001 |
| Solyc12g006820–ASAT2 | −0.094 | −0.280 | 16 | 7.29 | −0.277 / NaN | 0.0 / 0.0 | −0.342..−0.224 | True | False | 0.023 / 0.059 |

说明：LCYE–PSY1 的 within-study 相关为 +0.294（n=43）且 drop-1 符号稳定，但 leaf/fruit 分别约为 +0.507 / −0.491，说明跨器官方向相反；这正是证据卡拆解的价值。LCYE–RIN 的 drop-1 范围跨越 0（−0.113..0.022），因此 `sign_stable_drop1=False`；不能把它当作稳定共表达。

### 2.5 CLI

- 生成两个模块 Top-50：`python scripts/sandbox/coexpr/evidence_cards.py`
- 任意 bait 查询：`python scripts/sandbox/coexpr/query_coexpr_card.py --bait Solyc12g008980 --top 50`（可加 `--out` 写 CSV）。脚本自动加入/复用 canonical study 标签，并对低表达 bait 强制纳入 bait 所在基因。

---

## 3. Subtask 3：`SlASAT1` 序列验证

- **参考序列来源（在线获取成功）**：
  - 文献：Fan et al. 2016 *PNAS* 113(2):E239–E248, doi:10.1073/pnas.1517930113。
  - UniProt `A0A3Q7JRD5`（gene `ASAT1`，Ensembl Plants `Solyc12g006330.1.1`，426 aa）。
  - NCBI RefSeq `NP_001316332.1` / mRNA `NM_001329403.1`（CDS 1281 nt，翻译蛋白与 UniProt 完全一致）。
- **本地 ITAG4.0 参考**：`ITAG4.0_cds.fasta`，34,075 条 CDS，SHA256 `8ad9a0f858a940f78d0ff74eab11244a6718ab51d739bf6be1d53fb07ae23248`，与 `REFERENCE_SHA256SUMS.txt` 中的预期值一致。
- **检索方法**：对全部 34,075 条 ITAG4.0 CDS 做精确 CDS 匹配、精确翻译蛋白匹配、以及 8-aa 翻译 k-mer 扫描（目标蛋白共 419 个 8-mer）。
- **结果**：
  - `Solyc12g006330` header：**不存在**。
  - 精确 CDS 匹配：**0**；精确蛋白匹配：**0**。
  - `Solyc12g006820.1.1` 存在，翻译为 500 aa；与 SlASAT1 的 8-mer 交集 **0/419**。它**不是** `SlASAT1`。
  - 全库最高 8-mer 命中仅 5/419（约 1.2%，`Solyc07g043700.3.1`，429 aa），属于 BAHD 家族背景，不构成 `SlASAT1` 注释证据。
- **结论**：`SlASAT1 (Solyc12g006330)` **真正缺失于 ITAG4.0 CDS 注释**；没有任何 ITAG4.0 基因达到可以作为 `SlASAT1` 的序列证据。T17 的 `Solyc12g006820 CANDIDATE_PENDING_BLAST` 现在应撤销为“非 SlASAT1”。

完整可审计信息见 `slasat1_sequence_verification.json`（包含参考 CDS/蛋白序列、SHA256、检索方法与 top hits）。

---

## 4. 测试、预检与交付物

- `tests/test_evidence_cards.py` 新增 13 个测试，覆盖：
  - SuperSeries/SubSeries 连通分量合并；
  - 真实 260 元数据的 35 个 multi-GSE GSM、64 studies、10 次乱序映射/学习数/分区不变；
  - `N_eff([0.90]+[0.01]*10) ≈ 1.23`；
  - `simpson_conflict(+0.8, -0.8)=True` 及边界；
  - DerSimonian-Laird `tau2=3.0, I2=0.75`（`z=[0,2,4]`，等权）；
  - drop-1 符号翻转、稳定正相关、以及 NaN 研究不被错误计入 drop-1。
- 整套 `pytest` 结果：**254 passed / 11 skipped**。需要说明：Windows 主机默认 `bash` 指向 WSL bash，而 T16 的 shell-runner 测试传入 `C:/...` 路径，只接受 Git Bash；将 Git Bash 放到 PATH 前部后全套通过（T16 文件不在 T19 允许修改范围内，本次未改）。
- `preflight_selfaudit.py --report tasks/inbox/T19_evidence_cards/REPORT_T19_EVIDENCE_CARDS.md`：**0 problems**。
- 交付物（均在 `tasks/inbox/T19_evidence_cards/`）：
  - `REPORT_T19_EVIDENCE_CARDS.md`
  - `multi_gse_audit_260.csv`
  - `real260_loso_canonical_study.csv`（另含 `real260_loso_canonical_study_folds.csv`、`real260_loso_canonical_study_summary.json`、`canonical_study_map_260.csv`、`study_dedup_shuffle_invariance.json`、`study_dedup_score_invariance.json`）
  - `lcye_psy1_rin_evidence_cards.csv`
  - `asat_evidence_cards.csv`
  - `slasat1_sequence_verification.json`
- 代码：
  - `scripts/sandbox/coexpr/study_dedup.py`
  - `scripts/sandbox/coexpr/evidence_cards.py`
  - `scripts/sandbox/coexpr/query_coexpr_card.py`
  - `scripts/sandbox/coexpr/run_real260_loso.py`（canonical study 与 T19 输出）
  - `scripts/sandbox/coexpr/verify_t19_scores.py`
  - `tests/test_evidence_cards.py`

**局限**：`r_leaf_within` / `r_fruit_within` 每个 organ 内仍要求单个 study 至少 4 个 organ 样本，因此 fruit 只有 4 个 study 可用，部分候选 fruit 值为 NaN；证据卡 Top-50 是基于 `|r_within|` 的证据层排序，不是对因果关系的声明；`tau2`/`I2` 只描述跨 study 异质性，不证明生物学机制。
