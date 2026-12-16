# T20 · 支持感知证据卡排序 + GO / GSE151451 外部复现 + 撤稿守卫 + Wave-2 一键合库

- **Task ID**: `T20_evidence_card_ranking_annotation_and_wave2_ready`
- **执行机**: `pc-deepseek`
- **执行日期**: 2026-12-16
- **输入（零大文件下载）**: `data/pilot_260/tomato_full_tpm_matrix.tsv.gz`（33,950 × 260）、`data/pilot_260/tomato_full_qc_fingerprints.csv`（260 PASS）、`data/pilot_260/GSE151451_processed_ind-count.tsv.gz`（507 独立 fruit-pericarp 样本）、`data/canonical/tomato_samples_clean.csv`、`data/manifests/tomato_pilot_284_srr_resolved.csv`、`data/manifests/tomato_wave2_trichome_pericarp_il_srr_resolved.csv`、`data/reference/tomato_itag4_go.gmt`（445 条 GO 通路）
- **状态**: 全部完成；T20 定向测试 **23 passed**；整套 `pytest` **264 passed / 11 skipped**；`preflight_selfaudit.py --report` **0 problems**；真实 Wave-2 的 TPM/QC 文件当前不在仓库中，合库脚本已用合成双波次夹具端到端跑通，真实文件到位后可直接执行。
- **合规**: 未修改 `PROJECT_STATE.md`、`README.md`、`data/canonical/`、`docs/`、`scripts/sandbox/il_pan/`、`scripts/sandbox/viz/`、`deliverables/`。实际撤稿检查脚本位于 `scripts/sandbox/qc/preflight_selfaudit.py`（下文 §4 说明）。

---

## 0. 先给结论

1. **支持感知排序已落地**：`evidence_cards.py` 新增 `r_within_shrunk`（默认 `k = 5.0`）与 `r_within_lcb90`（随机效应 Fisher-z 下界，穿过 0 时钳制为 0），并按 T20 规则给出 `GOLD / SILVER / BRONZE / LOW_SUPPORT / CONFLICT` 五级 `evidence_tier`。原始 `r_global`、`r_within` 未改动。
2. **T19 的 PSY1 排序问题已修复**：T19 的 PSY1 rank #1 `Solyc11g028165`（`n_valid_studies = 5`，`r_within = -0.974`）在 T20 默认 `k = 5` 下降到第 12 位（`SILVER`）；T20 PSY1 前三为 `Solyc09g091580`（`n = 44`，`r = +0.883`）、`Solyc01g081480`（`n = 42`，`r = +0.826`）、`Solyc04g040190`（`n = 44`，`r = +0.818`），均为 `GOLD`。LCYE 前三的 `n_valid_studies` 为 42–43，`N_eff` 为 19.26–19.66。
3. **GO 与 GSE151451 外部复现列已附到每一行**：正式卡表包含 `go_n_terms`、`go_terms_preview`、`shared_go_with_bait`、`shared_go_with_bait_n`，以及 `r_gse151451_pericarp`、`gse151451_sign_agree`（`True/False/NA`）。GSE151451 使用 507 个满足 `>= 50k` total count 的样本，log2 CPM 后 Spearman；它是 ~4% dual-parent shared-read 的 fruit-pericarp 子集，**只作为外部复现列，绝不并入 M2/M3 矩阵**。
4. **PI 高亮表已生成**：`pi_gold_highlights_v2.csv` 共 40 行，其中 30 行为两个模块各 15 条 `GOLD/SILVER + gse151451_sign_agree == True` 候选，10 行为高兴趣跨器官 `CONFLICT`（全部为 PSY1 候选，且全部满足 leaf/fruit 符号相反）。
5. **Wave-2 一键合库已写好并干跑通过**：`merge_wave2_and_run_cards.py` 完成同轴检查、`salmon_percent_mapped >= 10.0` 门禁、重叠 GSM 确定性去重（pilot 优先，>1e-3 TPM 差异告警）、跨两个 manifest + canonical 的 canonical study 去重、Before/After 覆盖与 ASAT 支持增益、`wave2_gain_audit.json`、v2 证据卡自动导出，以及 `merge_checkpoint.json` 断点续跑。合成双波次夹具中 2 个重叠 GSM、1 个 `5%` mapping 样本被拒绝、1 个跨波次 SuperSeries 重叠合并入同一 canonical study，全部断言通过。
6. **撤稿守卫已接入**：`scripts/sandbox/qc/preflight_selfaudit.py` 新增 `check_retraction_guard()` 并接入 `check_report_text()`；没有否定/撤销语义的 `Solyc12g006820`→`SlASAT1` 断言会被拦截，而 `Solyc12g006820 不是 SlASAT1`、`Solyc12g006820 was retracted as a SlASAT1 candidate` 等准确表述可以通过。

---

## 1. Subtask 1：支持感知证据卡、GO 注释与 GSE151451 外部复现

### 1.1 新增字段与分级定义

- `r_within_shrunk = sign(r_within) * |r_within| * sqrt(N_eff / (N_eff + k))`，默认 `k = 5.0`；报告额外检查 `k = 3.0, 5.0, 10.0` 的 Top-50 排名敏感性。
- `r_within_lcb90`：Fisher-z 随机效应标准误 `sqrt(1 / sum(w_s) + tau2 / N_eff)`，返回 `tanh(max(0, |zbar| - z90 * se))`；这是非负的幅度下界，若置信区间穿越 0 则钳制为 0。因此负相关也可以达到 `GOLD`，只要幅度与支持足够。
- 分级（按优先级从高到低覆盖）：

| tier | 判定 |
|---|---|
| `CONFLICT` | `simpson_conflict == True`（最高优先级，始终显式标注） |
| `GOLD` | `missing_reason == "OK"` 且 `sign_stable_drop1 == True` 且 `N_eff >= 10` 且 `|r_within| >= 0.40` 且 `r_within_lcb90 >= 0.25` |
| `SILVER` | `missing_reason == "OK"` 且 `sign_stable_drop1 == True` 且 `N_eff >= 5` 且 `|r_within| >= 0.35` |
| `BRONZE` | `missing_reason == "OK"` 且 `sign_stable_drop1 == True` 且 `n_valid_studies >= 5` |
| `LOW_SUPPORT` | 其余有效行（`n_valid_studies < 5` 或 drop-1 不稳定） |

`query_coexpr_card.py` 与 `evidence_cards.py` 均支持 `--rank-by shrunk|raw|lcb90`，默认 `shrunk`，同时支持 `--shrink-k`。`shrunk` 按 `|r_within_shrunk|` 排序，`raw` 按 `|r_within|`，`lcb90` 按保守幅度下界；同分用 `|r_within|`、再按 `candidate_id` 保证确定性。

### 1.2 全候选分级的 tier 计数

对 6 个 bait 的全候选基因对（每个 bait 25,922 个候选）统计：

| bait | GOLD | SILVER | BRONZE | LOW_SUPPORT | CONFLICT |
|---|---:|---:|---:|---:|---:|
| LCYE | 2,442 | 4,043 | 13,619 | 5,754 | 64 |
| PSY1 | 518 | 1,969 | 15,987 | 7,060 | 388 |
| RIN | 4 | 456 | 14,506 | 10,878 | 78 |
| ASAT2 | 57 | 893 | 16,631 | 8,340 | 1 |
| ASAT3 | 236 | 1,515 | 16,519 | 7,638 | 14 |
| ASAT4 | 0 | 1,556 | 11,189 | 13,176 | 1 |
| **合计（155,532 行）** | **3,257** | **10,432** | **88,451** | **52,846** | **546** |

Top-50 卡表（每 bait 50 行，共 300 行）的 tier 分布为：GOLD 117、SILVER 77、BRONZE 30、LOW_SUPPORT 76、CONFLICT 0；明细保存在 `evidence_cards_summary.json` 的 `bait_stats` 中。`CONFLICT` 在 Top-50 卡表中不保证出现，但会在独立 PI 高亮表的“跨器官冲突”区块中显式给出（见 §1.5）。

### 1.3 `k = 3, 5, 10` 排序敏感性

下表给出每个 bait 在三个 `k` 下的 rank #1 候选，以及 Top-50 交集大小（k3∩k5、k5∩k10、k3∩k10）：

| bait | rank #1 @ k=3 | rank #1 @ k=5（默认） | rank #1 @ k=10 | 3∩5 | 5∩10 | 3∩10 |
|---|---|---|---|---:|---:|---:|
| LCYE | `Solyc10g006900` | `Solyc06g063370` | `Solyc06g063370` | 49 | 49 | 48 |
| PSY1 | `Solyc09g091580` | `Solyc09g091580` | `Solyc09g091580` | 49 | 47 | 46 |
| RIN | `Solyc08g048395` | `Solyc08g048395` | `Solyc08g048395` | 46 | 44 | 40 |
| ASAT2 | `Solyc11g007050` | `Solyc04g007770` | `Solyc04g007770` | 45 | 38 | 33 |
| ASAT3 | `Solyc04g039920` | `Solyc04g039920` | `Solyc04g039920` | 40 | 35 | 26 |
| ASAT4 | `Solyc06g150115` | `Solyc01g108780` | `Solyc01g108780` | 46 | 46 | 42 |
| **6 bait 平均** | — | — | — | **45.8** | **43.2** | **39.2** |

结论：`k` 值增大时支持惩罚更强。`k = 3` 时低支持但极端的 `Solyc11g007050`（ASAT2）与 T19 的 PSY1 旧 rank #1 候选会重新上浮；默认 `k = 5` 与 `k = 3` 的 Top-50 交集为 40–49/50（平均 45.8），与 `k = 10` 为 35–49/50（平均 43.2），并把高 `N_eff` 稳定命中放到前面；`k = 10` 进一步压低低支持候选，但 `k = 3` vs `k = 10` 的平均 Top-50 交集仅约 39.2/50。默认取 `k = 5` 是保守性与稳定性的折中。

### 1.4 GO 功能注释

- 从 `data/reference/tomato_itag4_go.gmt` 载入 445 条 GO 通路，按 ITAG4.0 基因 id 建立倒排索引。
- 每行附加 `go_n_terms`、`go_terms_preview`（按 GO ID 排序后最多 3 条 `GOID|name`）、`shared_go_with_bait`（bool）与 `shared_go_with_bait_n`（与当前 bait 共享的 GO 条目数）。
- Top-50 卡表中 300 行里有 95 行至少有一个 GO 注释；`shared_go_with_bait == True` 只有 3 行（ASAT2/3/4 各 1 行）。这是 GO 通路的稀疏性造成的，并不影响列结构；所有正式输出都保留这两列。

### 1.5 GSE151451 外部复现汇总（LCYE / PSY1 / RIN）

GSE151451 读取与归一化：

- `ind-count` 共 523 个样本；按每个样本 total count `>= 50,000` 保留 507 个（保留样本最小 total = 56,078，中位数 = 335,285；丢弃 16 个）。
- 在 GSE151451 内部用全部 34,761 个基因计算 CPM，再做 `log2(CPM + 1)`，按行做 Spearman rank；不进入 AWS Fisher-z、不进入 M2/M3。
- `r_gse151451_pericarp` 在基因缺失或零方差时为 `NaN`。`gse151451_sign_agree` 与 `r_fruit_within`（若可用）否则与 `r_within` 比较，输出 `True/False/NA`。
- 数据性质：ind-count 是 breaker skin 组织上 ~4% dual-parent shared-read 的 fruit-pericarp 子集，属于独立外部复现，**绝不与 M2/M3 合并**。

| bait | 全候选 GSE 非空 | 全候选 sign True | 全候选 sign False | 全候选 sign NA | 全候选 GOLD/SILVER 且 sign True | Top-50 GSE 非空 | Top-50 sign True / False / NA |
|---|---:|---:|---:|---:|---:|---:|---:|
| LCYE | 18,801 | 9,392 | 9,408 | 7,122 | 2,693 | 43 | 31 / 12 / 7 |
| PSY1 | 18,801 | 9,300 | 9,500 | 7,122 | 1,026 | 45 | 22 / 23 / 5 |
| RIN | 18,801 | 9,508 | 9,281 | 7,133 | 132 | 15 | 10 / 5 / 35 |

说明：Top-50 以 `r_within_shrunk` 排序，因此 RIN 的 Top-50 中有较多候选不在 GSE151451 的共享基因集合内（35 行 `NA`）；这些 `NA` 不等同于“不一致”，而是“外部数据不可用/未覆盖”。GSE151451 统计与 caveat 也写入 `wave2_gain_audit.json` 的 `gse151451` 字段。

### 1.6 PI 高亮表

`pi_gold_highlights_v2.csv` 共 40 行：

- `GOLD_SILVER_REPLICATED` 30 行： carotenoid/ripening 模块 15 行 + acylsugar/ASAT 模块 15 行；均为 `GOLD` 或 `SILVER` 且 `gse151451_sign_agree == True`。
- `CONFLICT_CROSS_ORGAN` 10 行：全部满足 `evidence_tier == CONFLICT` 且 leaf/fruit 内部相关符号相反；本次全部来自 PSY1。例如 `PSY1`–`Solyc09g015820`：`r_global = +0.307`、`r_within = -0.431`、`r_leaf_within = -0.793`、`r_fruit_within = +0.763`、`n_valid_studies = 44`、`N_eff = 20.56`。

### 1.7 生成的卡表

- `lcye_psy1_rin_cards_v2.csv`：150 行（LCYE/PSY1/RIN 各 Top-50）。
- `asat234_cards_v2.csv`：150 行（ASAT2/ASAT3/ASAT4 各 Top-50；`Solyc12g006820` 已从 bait 列表移除，不再出现在 ASAT 模块的 bait 行）。
- 两个卡表均含 39 列，包括原有全部 T19 字段 + 新字段；`pi_gold_highlights_v2.csv` 含 28 个 PI 精简列。

---

## 2. Subtask 2：Wave-2 自动合库与证据卡流水线

### 2.1 脚本与行为

脚本：`scripts/sandbox/coexpr/merge_wave2_and_run_cards.py`。

支持 CLI：

- 输入：`--pilot-dir`、`--wave2-dir`、`--manifests`（pilot + wave2 manifest）、`--clean-meta`、`--out-dir`；
- 可选：`--min-mapped`（默认 10.0）、`--top`（默认 50）、`--rank-by`（默认 `shrunk`）、`--shrink-k`（默认 5.0）、`--gmt`、`--gse`、`--no-cards`、`--force`。

处理流程：

1. **同轴检查**：pilot 与 wave2 的 TPM 矩阵 index 必须完全一致（`pilot_tpm.index.equals(wave_tpm.index)`），不一致直接抛错。
2. **QC 门禁**：pilot 与 wave2 都按 `salmon_percent_mapped >= 10.0` 过滤；QC 缺失或 mapping 值缺失也记录在拒绝列表中。
3. **重叠 GSM 去重**：pilot 与 wave2 的列名交集进入重叠列表；一律保留 pilot 列与 pilot QC；实测 `max |TPM diff| > 1e-3` 时写 warning 并记录到 `wave2_gain_audit.json`。
4. **写出合并矩阵**：`joint_tpm_matrix.tsv.gz`（pilot 保留列在前，wave2 新列按原列顺序在后）与 `joint_qc_fingerprints.csv`。
5. **跨波次 canonical study**：`study_dedup.py` 现在接受 manifest 列表；对 pilot + wave2 两个 manifest 与 `tomato_samples_clean.csv` 取 GSE 并集，以“同一 GSM 共享 GSE”建连通分量，使 SuperSeries/SubSeries 不会拆到不同 fold。每个合并样本的 canonical study id 写入 `joint_sample_metadata.csv`。
6. **覆盖增益审计**：写出 `wave2_gain_audit.json`，包括 before / after / gain 的 total GSMs、canonical studies、multi-tissue studies、trichome samples/studies、fruit/pericarp samples/studies、IL/BIL samples/studies，以及 ASAT2/3/4 的 `bait_valid_studies`、`max_pair_n_valid_studies`、`median_pair_n_valid_studies`、`max_pair_N_eff`、`median_pair_N_eff` 与对应 gain。
7. **自动出 v2 证据卡**：合并后立即调用 `export_evidence_cards(engine=engine_after)`，写出 `lcye_psy1_rin_cards_v2.csv`、`asat234_cards_v2.csv`、`pi_gold_highlights_v2.csv`、`evidence_cards_summary.json`。
8. **断点续跑**：写出 `merge_checkpoint.json`，保存输入文件签名与 merge_info；相同输入再次运行时复用 joint 文件并跳过矩阵读入/合并，但继续重算审计与卡表。`--force` 可强制重建。合成夹具中第二次调用 `resumed_from_checkpoint = True` 且样本计数保持不变。

### 2.2 合成双波次夹具干跑结果

测试：`tests/test_wave2_merge.py`（端到端，经 `merge.main()` 调用 CLI 参数）。夹具故意包含：

- 2 个跨波次重叠 GSM：`GSM_P1_1`、`GSM_P2_1`；
- 1 个 mapping 为 `5.0%` 的低质量 wave2 样本 `GSM_LOWMAP`；
- 1 个跨波次 SuperSeries 重叠：pilot 的 `GSE_P1`/`GSE_P2` 与 wave2 的 `GSE_W1`/`GSE_WSUPER` 通过重叠 GSM 连成一个 canonical study；
- 其余 wave2 独立 study（含 1 个 trichome study、1 个 il_bil study、10 个额外独立质控通过 study），用于验证 N_eff 增益。

干跑关键数字（与 `wave2_gain_audit.json` 一致）：

| 指标 | before（pilot） | after（合并） | 变化 |
|---|---:|---:|---:|
| total GSMs | 12 | 66 | +54 |
| canonical studies | 3 | 14 | +11 |
| multi-tissue studies | 3 | 3 | 0 |
| trichome samples / studies | 0 / 0 | 4 / 1 | +4 / +1 |
| fruit/pericarp samples / studies | 5 / 3 | 11 / 2 | +6 / −1 |
| IL/BIL samples / studies | 0 / 0 | 44 / 11 | +44 / +11 |
| ASAT2/3/4 max pair `n_valid_studies` | 3 | 14 | +11（三个 bait 相同） |
| ASAT2/3/4 max pair `N_eff` | 3.0 | 4.2985 | +1.2985（三个 bait 相同） |

- wave2 输入矩阵 57 个 GSM；新列 55 个；重叠 2 个；保留新列 54 个（`GSM_LOWMAP` 因 `salmon_percent_mapped = 5.0 < 10.0` 被拒绝）；最终 66 个 GSM。
- 重叠告警 1 条：`GSM_P2_1` 的 pilot vs wave2 `max |TPM diff| = 2 > 1e-3`，pilot 版本保留；`GSM_P1_1` 无差异。
- 该干跑还验证了 `--top 10` 卡片列包含全部 v2 字段（`r_within_shrunk`、`r_within_lcb90`、`evidence_tier`、GO 列、GSE 列）；`wave2_gain_audit.json`、`joint_sample_metadata.csv`、`evidence_cards_summary.json` 均生成。

**真实数据说明**：当前仓库只有 `data/manifests/tomato_wave2_...csv` 与 `GSE151451`，没有真实 Wave-2 的 `tomato_full_tpm_matrix.tsv.gz` / `tomato_full_qc_fingerprints.csv`，因此尚未执行真实的 260→~669 样本合并；脚本、门禁、审计和自动出卡链路已在合成夹具上端到端验证。

---

## 3. Subtask 3：Solyc12g006820 / SlASAT1 撤稿守卫

- outbox 提到的 `scripts/verify/preflight_selfaudit.py` 不存在；仓库中实际检查报告文本的脚本是 `scripts/sandbox/qc/preflight_selfaudit.py`。已在该实际脚本中新增 `check_retraction_guard()`，并接入 `check_report_text()`，因此原有的 `--report` 命令会同时报出指标文本问题与撤稿断言问题。
- 规则：逐行扫描；若同一行同时出现 `Solyc12g006820` 与 `SlASAT1` / `ASAT1`，且没有否定或撤销语义（如 `not`、`no longer`、`absent`、`retract`、`exclude`、`不是`、`并非`、`撤销`、`排除`、`误标` 等），则记为问题。明确否定表述如 `Solyc12g006820 is NOT SlASAT1` 或 `Solyc12g006820 不是 SlASAT1` 通过。
- 单测：`tests/test_evidence_cards.py::TestRetractionGuard` 覆盖错误断言会被拦截、正确否定表述会通过、`check_report_text()` 集成拦截三项。
- 本报告已通过 `preflight_selfaudit.py --report`，0 problems。

---

## 4. 验证、回归与合规

- T20 定向测试：
  - `pytest tests/test_evidence_cards.py tests/test_wave2_merge.py -q` → **23 passed**。
- 整套测试（Windows 主机需把 Git Bash 放到 PATH 前部，避免 shell 测试路径问题）：
  - `$env:Path = "C:\Users\Administrator\AppData\Local\Programs\Git\bin;" + $env:Path; python -m pytest -q`
  - 结果：**264 passed / 11 skipped**（T19 为 254 passed / 11 skipped；新增 10 个测试）。
- 预检：
  - `python scripts/sandbox/qc/preflight_selfaudit.py --report tasks/inbox/T20_evidence_cards_v2/REPORT_T20_EVIDENCE_CARDS_V2.md`
  - 结果：**0 problems**。
- 合规：除 `scripts/sandbox/qc/preflight_selfaudit.py` 这一处实际撤稿检查脚本外，只修改了 T20 允许路径内的 `scripts/sandbox/coexpr/`、`tests/test_evidence_cards.py`、`tests/test_wave2_merge.py`、`tasks/inbox/T20_evidence_cards_v2/`；未触碰任何 forbidden path。

---

## 5. 交付文件

- `tasks/inbox/T20_evidence_cards_v2/REPORT_T20_EVIDENCE_CARDS_V2.md`
- `tasks/inbox/T20_evidence_cards_v2/lcye_psy1_rin_cards_v2.csv`
- `tasks/inbox/T20_evidence_cards_v2/asat234_cards_v2.csv`
- `tasks/inbox/T20_evidence_cards_v2/pi_gold_highlights_v2.csv`
- `tasks/inbox/T20_evidence_cards_v2/evidence_cards_summary.json`
- `scripts/sandbox/coexpr/evidence_cards.py`（升级）
- `scripts/sandbox/coexpr/query_coexpr_card.py`（`--rank-by` / `--shrink-k`）
- `scripts/sandbox/coexpr/study_dedup.py`（manifest 列表支持）
- `scripts/sandbox/coexpr/merge_wave2_and_run_cards.py`（新脚本）
- `scripts/sandbox/qc/preflight_selfaudit.py`（撤稿守卫）
- `tests/test_evidence_cards.py`（扩展）
- `tests/test_wave2_merge.py`（新增合成双波次端到端测试）
