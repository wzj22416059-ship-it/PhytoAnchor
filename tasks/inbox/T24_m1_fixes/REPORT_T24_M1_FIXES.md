# T24（M1-Fix）合并 T22 审计 P0/P1 修复报告

- **角色**：Builder（基于 `0d6b2ad` 修复）
- **基准**：`0d6b2ad`（含 `0dc1d9d` T21 与 DeepSeek 19044 的 T22 审计）；本报告不写 `tasks/verified/T20*`、`T21*`、`T22*`，不修改 `tasks/inbox/T01*`–`T23*`。
- **红线**：未修改 `scripts/sandbox/il_pan/parse_il_pan_quant.py`、`build_dual_parent_pantranscriptome.py`；未删除 `deliverables/20261216_trackA_real_il_pan` 的任何 tracked 文件；未更改 `r_within_lcb90` 数值公式；未改变 `study_dedup.py` 在 pilot_260 上的 64 个 canonical study ID；未制定 M2 可比性阈值；未读取私有/未发表数据。
- **输入边界说明**：当前 GitHub `origin/main` 与工作树只有 `tasks/inbox/T22_m1_repo_audit/`（DeepSeek 19044）这一份 T22 审计文件；Codex 19045 的独立报告/编号表没有落在本 checkout（`git ls-files '*T22*'` 仅该目录）。本报告按 T24 任务单明确列出的 10 项和显式提到的两套 ID 实施与映射；未在任务单出现的 Codex 编号（T22-03/08/12）没有臆造映射，需总控提供 19045 报告后补齐。

## 1. 交付结论（逐条缺陷 ID → 状态）

DeepSeek 19044 的 24 个缺陷中 **19 FIXED / 5 DEFERRED_TO_T25**。DEFERRED 均因文件冻结或属未在 T24 授权的 two-pass/T25 范围；已做文案限定，未改数值/选择器。

| T22 缺陷 ID | 严重度 | T24 状态 | 落地证据（摘要） |
|---|---|---|---|
| D-P0-01 | P0 | **FIXED** | `PROJECT_STATE.md:85` T17 行改为“已撤销候选；T19 0/419 8-mer，非 SlASAT1”；`preflight --report PROJECT_STATE.md` 现在 `ok=true, retraction_guard_ok=true` |
| D-P1-01 | P1 | **DEFERRED_TO_T25** | `parse_il_pan_quant.py`/build 冻结；已知限制写入 `il_pan/README.md`（LA PAV 全状态保留；BB 中带坐标 M82 PAV 被删） |
| D-P1-02 | P1 | **DEFERRED_TO_T25** | 冻结；`il_pan/README.md` 明确 Pass-2 逐样本 TPM 分母漂移与跨样本不可直接比较 |
| D-P1-03 | P1 | **FIXED** | `merge_wave2_and_run_cards.py` 先对全部列 QC 再去重；`test_overlap_pilot_failure_keeps_passing_wave2_copy` |
| D-P1-04 | P1 | **FIXED** | `scripts/verify/recompute_t09b_study_permutation.py`；`tests/test_t09b_permutation.py`；`t09b_exact_permutation_summary.json`：U=812/864，12/630 |
| D-P1-05 | P1 | **FIXED** | `PROJECT_STATE.md` 头部、T20 状态及 T21/T22/T24 行（均 `INBOX_AUDITED_PENDING_VERIFIED`）；验证注释见 §2.2 |
| D-P1-06 | P1 | **FIXED** | `preflight_selfaudit.py` 解析 passed/failed/errors/skipped/returncode；`tests/test_il_pan.py` 找 Git Bash 且对仅 WSL bash 明确 skip；Windows 默认 PATH 完整 pytest 0 failed |
| D-P1-07 | P1 | **FIXED** | `requirements.txt` 去掉本机路径；新增 `requirements-optional.txt`（matplotlib/Pillow/requests/torch，注明 torch 缺则 17 tests skip）；`HANDOFF_ENV_SETUP.md` 更新核心/可选依赖和外部二进制 |
| D-P1-08 | P1 | **FIXED** | `merge_wave2_and_run_cards.py` 入池前 union manifests+clean_meta 硬排除 GSE151451；`excluded_studies_ledger.tsv`；空/非 SRR run 过滤与 `manifest_resolution` 计数；`tomato_wave2_summary.json` 追加 eligible/excluded 字段 |
| D-P1-09 | P1 | **FIXED** | 可执行 `scripts/` 的本机绝对路径已替换为环境变量/CLI/仓库相对/`Path(__file__)`；`git grep` Windows、`/home/`、`/mnt/` 在 `scripts/` 均 0 hit；历史 docs/inbox 中的旧路径不在 T24 授权修改范围，保留为历史原文 |
| D-P2-01 | P2 | **FIXED** | `il_pan/README.md` 重写 Usage/输出/限制，根 `README.md` 与 `PROJECT_STATE` 补 T21 口径；运行器 usage 补 `--rebuild-index` |
| D-P2-02 | P2 | **FIXED** | `run_T01_clean_audit.py` 的 `cramers_v` 遍历完整期望表；`tests/test_t01_cramers.py` 对 scipy 与 0.847；重生成 T01 report 为 0.822→0.847 |
| D-P2-03 | P2 | **FIXED** | T01 的 20 按其自身定义可复算；T22 的“按同一脚本定义得 21”是 DeepSeek 19044 审计的错误；T24 在 §3 给出 20/21 两套精确 GSE 列表并更新 `PROJECT_STATE.md:36` 定义 |
| D-P2-04 | P2 | **FIXED** | `preflight_selfaudit.check_retraction_guard` 先剥离 `` ` ``/`*`：`非 `SlASAT1`` 放行，未否定仍拦；新增一组测试 |
| D-P2-05 | P2 | **FIXED** | `FOLD_HINT_RE` 加中文 `折|样本|例|研究|对` 与全角 `n＝`；新增 6 组测试；README/PROJECT_STATE 报告扫描均 0 problems |
| D-P2-06 | P2 | **FIXED** | `lint_retracted_claims.py` 新增 `--files`（只 Gate 1+2，无 manuscript 依赖）和 `--allow-retraction-context`（明确撤回句降级 WARNING）；`tests/test_lint_retracted_claims.py` 3 tests |
| D-P2-07 | P2 | **FIXED** | `study_dedup.py` 每分量 `bridge_gsm_count`/warnings，`study_boundary_report` 对 UNASSIGNED 报警；`audit_multi_gse_260` 加列；64 IDs 未改 |
| D-P2-08 | P2 | **FIXED** | `evidence_cards.py` 文档明确 `r_within_lcb90` 是启发式保守下界，非覆盖校准 DL 90% CI；数值公式一行未改 |
| D-P2-09 | P2 | **DEFERRED_TO_T25** | two-pass Pass1→Pass2 循环性未改（frozen）；已在 `il_pan/README.md` 明确列为未验证限制 |
| D-P2-10 | P2 | **FIXED** | `.gitignore` 追加 `deliverables/`、`PRIVATE_DATASET_KEY.md`；未 `git rm` 9 个 tracked deliverables |
| D-P3-01 | P3 | **FIXED** | `run_il_pan_salmon.sh` usage 增 `--rebuild-index`；README 说明与 SALMON_INDEX 互斥 |
| D-P3-02 | P3 | **DEFERRED_TO_T25** | `is_pav` 非法字符串静默 fallback 在冻结的 `parse_il_pan_quant.py`；未动 |
| D-P3-03 | P3 | **DEFERRED_TO_T25** | seqtk 配对同 seed 假设未在本轮增加 read-count/header 校验；README 提示该风险留待 T25 |
| D-P3-04 | P3 | **FIXED** | `il_pan/README.md` 把 counts 标为 **Salmon estimated counts (NumReads, fractional)**，不是整数 raw counts |

**Codex 19045 任务单显式提到的 ID 状态**（映射到本任务单 1–10 项；原报告不在本 clone）：

| 任务单 ID | 对应 T24 项 | 状态 |
|---|---:|---|
| T22-01 | 1（Wave-2 GSE151451/空 run） | FIXED |
| T22-02 | 2（PROJECT_STATE 旧候选） | FIXED |
| T22-04 | 10（诚实文案） | FIXED |
| T22-05 | 5（preflight） | FIXED |
| T22-06 | 9（打包/环境） | FIXED |
| T22-07 | 3（QC 后去重/重复表头） | FIXED |
| T22-09 | 7（evidence_cards 边界） | FIXED |
| T22-10 | 10（诚实文案） | FIXED |
| T22-11 | 2（账本状态） | FIXED |
| T22-13 | 10（诚实文案） | FIXED |
| T22-14 | 10（il_pan README/usage） | FIXED |

## 2. 关键修复说明

### 2.1 Wave-2 × GSE151451、空 run 与 QC/去重顺序（T24-1,2,3）

- `_read_matrix(path)` 在 `pd.read_csv` 前用 `gzip.open`/`open` + `csv.reader` 读取原始首行；对样本列 strip 后 `Counter`，`GSM1, GSM1` 直接 `ValueError: duplicate raw matrix column name(s)`。不再静默让 pandas 改名为 `.1`。
- `_read_qc(path)` 在去重前检查重复 GSM 的 `salmon_percent_mapped`（或 fallback 别名）：有限值差 >1e-6 或一侧缺失即 `ValueError`；映射一致时按排序后的行确定性取代表（非映射字段不同也会给出 warning），并把 warning 放入 `df.attrs["warnings"]` 汇入审计。相同重复行的不同排列得到相同 DataFrame。
- `run_merge()` 现在在读取矩阵前先调用 `_read_manifest_frame()`：对带 `run_accession` 的 manifest，仅把 `^SRR\d+$` 行用于入池；空/非 SRR 行被计数但不入池（不删除/不改名源 CSV）。`manifest_resolution.per_manifest` 与 totals 写入 `wave2_gain_audit.json`。
- `_build_exclusions()` 用**所有**传入 manifest 的 `gse` 列 + `clean_meta` 的 `gse` 列（支持 `; , |` 分词）建立 GSM→study 映射；`--exclude-studies` 默认 `GSE151451`、`--exclude-gsms` 可选；命中的 GSM 即使不在 pilot、也不在 clean_meta 仍硬排除。输出 `excluded_studies_ledger.tsv`（列：`gsm, wave, matched_study, wave2_category, line_name, reason`）；`wave` 可组合 `pilot;wave2;clean_meta`，CSV 用 LF+UTF-8。
- 实际数据核实：Wave-2 manifest 616 行、417 unique GSM、8 空 run、0 非 SRR 非空；`GSE151451` 40 行/40 GSM（全部 `il_bil`、全部有 SRR，clean_meta 0 条）；`eligible_resolved_gsms=369`（`il_bil` 70，pericarp 265，trichome 34）。已向 `data/manifests/tomato_wave2_summary.json` **追加**：`excluded_external_replication_studies: ["GSE151451"]`（另加 `excluded_external_replication_study_count:1`）、`excluded_external_replication_gsms:40`、`eligible_resolved_gsms:369`、`eligible_resolved_gsms_by_category:{trichome:34, pericarp_ripening:265, il_bil:70}`；所有原字段保留。
- QC 顺序改为：**先**对排除后的全部 pilot 列和全部 wave2 列分别 `_gate_samples`；**再**在通过者中去重。`kept_pilot=通过 pilot`；`kept_wave2=通过 wave2 中不在通过 pilot 集合的唯一列`。overlap 记录新增 `pilot_qc_ok`, `wave2_qc_ok`, `pilot_rejected_reason`, `wave2_rejected_reason`；pilot 失败+wave 通过时 `chosen="wave2_replacement_for_failed_pilot"` 并保留 wave2；wave2 的 TPM 与通过 QC 的 QC 行写入 joint。`samples` 增 `wave2_replacements`、`excluded_gsms`；`rejected` 仍记录被拒的各副本，`audit["warnings"]` 含 replacement/reason。原 checkpoint 签名加入 `exclude_studies`/`exclude_gsms`，旧 checkpoint 不会误复用。
- 回归测试（`tests/test_wave2_merge.py`，共 6 tests，原 1 扩到 6）：(a) `test_wave2_merge_excludes_gse151451_even_without_pilot_or_clean_meta`；(b) `test_read_matrix_rejects_duplicate_raw_header`；(c) `test_read_qc_rejects_mapping_conflict_and_is_order_invariant`（冲突 + 相同换序 + 非映射差异确定性）；(d) `test_overlap_pilot_failure_keeps_passing_wave2_copy`；另补 `test_manifest_blank_and_non_srr_run_rows_are_filtered_and_counted` 与现有 end-to-end。旧测试的 66 样本/14 canonical 断言仍通过。

### 2.2 PROJECT_STATE 与 README 状态（T24-2/10）

- `PROJECT_STATE.md:85`（T17 行）保留历史行，改成 **“已撤销候选：`Solyc12g006820`；T19 序列核验 `0/419` 8-mer，非 `SlASAT1`”**；头部日期更新为 2026-12-19。T20 状态 `DISPATCHED` → `INBOX_AUDITED_PENDING_VERIFIED`；补 T21/T22/T24 三行（均为 `INBOX_AUDITED_PENDING_VERIFIED`，不写 DONE；均未写入 `tasks/verified`）。
- `README.md` / `PROJECT_STATE.md`：去掉/改写“无偏/消除”为“降低参考偏倚/诊断混杂与异质性”；T07b 标 `n=1` SRR（`SRR1706546`）；T14 标番茄 28 对含研究内配对；T16 标 Heinz polyA p=0.797 仅 `n=4` 单研究；T18 改为 A 组均值领先（200 特征 0.8235 vs 0.7418；2000 特征 0.8235 vs 0.7908），且 2000 特征下 B 组单方法 `combat_addon` 最高 0.8480（不能称 A 全面胜出）；GSE151451 并列 sign agreement 66.38% 与 `|r|>=0.3` 严格复现 0.385%；README 文献数改为 `docs/verified_papers.json` 80 + LIT01 候选 104（并集 184，已核并集无重叠）。T20 `GOLD/SILVER` 明确不是显著性检验；`r_within_lcb90` 文档明确启发式。
- T20 行 summary 里 Wave-2 数字更新为 T24 硬排除后的口径：`GSE151451` 40 个 GSM 硬排除，eligible resolved 369（真实 Wave-2 未入库仍标明）。PROJECT_STATE:36 多组织定义见 §3。

### 2.3 T09b 研究级精确置换 receipt（T24-4）

新增 `scripts/verify/recompute_t09b_study_permutation.py`，读取：

- `tasks/inbox/T09_real_snp_16/real_16_qc_fingerprints.csv`；排除 `salmon_percent_mapped < 10.0`（GSE148887 两样本）→ **14 样本 / 7 研究**；每研究 n=2；cultivar 重数 Ailsa Craig 4、M82 4、Moneymaker 4、Micro-Tom 2（研究层面：2/2/2/1）。
- `tasks/inbox/T09b_forensic_snp/t09b_r2_ibs_distance.csv` → 跨研究 **84 对 = 12 同品种 + 72 异品种**。
- `tasks/inbox/T09b_forensic_snp/t09b_r2_cross_study_1nn.csv` 作 1-NN 元数据一致性核验：16 行中 14 行为 clean 样本且 cultivar/study 元数据一致；同品种≥2 研究的可评样本 12，correct 8（Micro-Tom 仅一个 clean 研究不计为失败）。

统计：`U_good` 为同品种跨研究对的 IBS 小于异品种对的数量（严格小于计 1，等距计 0.5），分母 12×72=864。观察值 **U=812/864，AUROC=0.9398148148148148**。无 RNG、固定种子不需要：穷举把 cultivar 多重集（Ailsa×2 研究、M82×2、Moneymaker×2、Micro-Tom×1）分派给 7 个等大（2 样本）研究的 **630 = 7!/(2!2!2!1!)** 种唯一分派。结果：630 行 CSV，**tail(≥observed)=12**（严格更大 6 + 与观察相等 6），单侧精确 **p=12/630=0.01904761904761905**。输出：`tasks/inbox/T24_m1_fixes/t09b_exact_permutation_630.csv`（630 行，含每研究分派、U_good、AUROC、is_observed、tail_ge_observed）与 `t09b_exact_permutation_summary.json`（含输入 SHA256、样本/配对计数、tail 定义、1-NN 核对）。`tests/test_t09b_permutation.py` 断言 `812/864`、`12/630`、630 行、max U=817、尾部集合 {812,817}。

> 该结果支持“在 7 个研究块上重排 cultivar 标签”的精确置换，不等于任意样本级置换；正式解释仍按 T09b 的描述性配对 AUC + 受限置换口径，不能把原 84 共享样本伪重复 MW p 当 primary。T22 指出的 report-only 问题因此关闭。

### 2.4 preflight、linter、边界与 T01（T24-5,6,7,8）

- `preflight_selfaudit.py`：新增 `_parse_pytest_counts()`，解析 `passed/failed/errors/skipped`；`run_pytest_at()` 返回带 `returncode` 的 dict；`check_claim_reproducible()` 的 `actual` 写出四项 + returncode；`ok` 仅在计数匹配且 `returncode==0, failed==0, errors==0` 时为 true（否则 reason 明确列出 failed/errors/returncode）。测试新增 4 个 `TestClaimReproducible` 情形（clean/failed/errors/nonzero returncode）。
- `check_retraction_guard()` 在匹配前 `line.replace("`","").replace("*","")`；`` `Solyc12g006820` 非 `SlASAT1` `` 现在通过，未否定的 `SlASAT1 candidate` 仍被拦截（新增 2 tests）。`FOLD_HINT_RE` 加中文 5 词与全角 `n＝`，README/PROJECT_STATE 现在 0 problems。
- `tests/test_il_pan.py`：`_find_bash()` 在 Windows 只优先 Git for Windows 的 `Git\bin\bash.exe`/`usr\bin\bash.exe`（从 `LOCALAPPDATA`/`ProgramFiles*` 探测）或非 system32 的 PATH bash；如果仅有 `C:\Windows\system32\bash.exe` 则跳过并给出具体原因。默认 PATH 下全库现在 **298 passed, 0 failed, 11 skipped, returncode 0**（详见 §5）。
- `lint_retracted_claims.py`：`--files FILE ...` 逐文件校验存在，只跑 Gate 1+Gate 2并打印 `gate 3: skipped`，无 kit/manuscript 依赖；`--kit` 默认仍为原 T13 kit，Gate 3 保持原逻辑；`--allow-retraction-context` 把明确含 `已撤回|正式撤回|withdrawn|retracted` 的 Gate 1 命中降级打印为 WARNING 且不计 failure。`gate_retracted` 旧 API 的默认仍返回全部 hits（兼容）。
- `evidence_cards.py`：`_drop1_matrix` 的 `stable = np.where(np.isfinite(full) & any_drop, ~flip, np.nan)`；`drop1_stability()` 在 `n_drop1_valid==0` 时 sign_stable=None/min/max NaN（新增 test）。`within_study_lcb90` 仅文档追加“启发式、非覆盖校准 DL 90% CI”，公式逐字符未改。`study_dedup.py` 的 `_canonical_components` 增加 `bridge_gsm_count`/`warnings`，`canonical_study_gse_map` 透出，`audit_multi_gse_260` 增 `canonical_study_bridge_gsm_count`/`canonical_study_warnings`，`study_boundary_report` 列出无 GSE 的 `UNASSIGNED_<gsm>` warning；64 个 pilot canonical IDs 及现有 test 不变（新增两条 boundary tests）。
- T01：Cramér's V 修正为遍历 `row_counts × col_counts` 全部 r×c 期望格（含零观测格），与 `scipy.stats.chi2_contingency` 对齐。重生成 `reports/T01_cleaning_and_tomato_audit_report.md` 现为 0.847/0.848（原 0.822/0.822 已移除）。`tests/test_t01_cramers.py` 断言 `n=1126` 且 0.847。三物种 canonical CSV 内容未改。`PROJECT_STATE.md:36` 定义与 §3 一致。

## 3. T01 多组织桥接研究 20 vs 21：精确 GSE 列表与审计纠正

定义：样本集合为非 EXCLUDE；`tissue_v2` 的不同取值 ≥2 即视为一个多组织桥接研究（不同 `tissue_v2` 类型，不是仅按样本数）。关键边界是 `callus/cell` 与 `other/unknown` 是否算“组织类型”：

1. **21 个（非 EXCLUDE，所有 `tissue_v2` 取值均计入，含 `callus/cell` 与 `other/unknown`）**
`GSE102070, GSE109772, GSE117185, GSE126372, GSE139405, GSE164382, GSE167407, GSE186754, GSE195546, GSE196887, GSE217631, GSE220056, GSE232676, GSE235023, GSE245512, GSE267088, GSE273944, GSE320482, GSE341900, GSE56610, GSE68500`
2. **20 个（不含 `callus/cell`；仍把 `other/unknown` 当一种组织类型）**
`GSE102070, GSE117185, GSE126372, GSE139405, GSE164382, GSE167407, GSE186754, GSE195546, GSE196887, GSE217631, GSE220056, GSE232676, GSE235023, GSE245512, GSE267088, GSE273944, GSE320482, GSE341900, GSE56610, GSE68500`
（与 21 集合只差 **GSE109772**，其组织为 `callus/cell` + `root`。）
3. **T01 脚本自身定义（非 EXCLUDE、`tissue_v2 != other/unknown`、含 `callus/cell`）→ 20 个**
`GSE102070, GSE109772, GSE117185, GSE126372, GSE139405, GSE167407, GSE186754, GSE195546, GSE196887, GSE217631, GSE220056, GSE232676, GSE235023, GSE245512, GSE267088, GSE273944, GSE320482, GSE341900, GSE56610, GSE68500`
（与 21 集合只差 **GSE164382**，其组织为 `flower/anther` + `other/unknown`；此前 T22/DeepSeek 19044 曾把“按脚本定义”误报为 21，根因是把 `other/unknown` 计入，本报告正式纠正。）
4. **不含 callus 且不含 other/unknown → 19 个**
同第 3 项的 20 列表去掉 **GSE109772**，保留其余 19 个。

**结论**：T01 报告与 `PROJECT_STATE` 原先的 20 在 T01 script definition 下是正确的；T22 关于“current canonical 按同一脚本定义得 21”的表述是审计错误，T24 撤回该错误。`PROJECT_STATE.md:36` 已写清三个口径并指向本节。T01 生成的 `reports/...` 仍是 20（脚本重跑确认）。

## 4. T21/T20 文案收窄与限制（T24-10）

- 根 README 的 Phase 3A 现在明确：0dc1d9d 的 two-pass 存在 (a) LA0716 `is_pav` 在所有 state（含 AA/AB）保留；(b) 有坐标 M82 `is_pav` 在 BB 被删；(c) Pass2 逐样本 TPM 分母漂移，不可直接跨样本比较。`il_pan/README.md` 新增“Known limitations at 0dc1d9d”五条（另含无真实 IL12-2 验证、Pass1→Pass2 循环性）。未修改任何 frozen 脚本。
- `il_pan/README.md` 已逐项录入：`--homolog-links` 输入格式与三级 `homology_tier`、`--subsample-reads`/`--subsample-seed`（seqtk 优先、Python Algorithm R fallback、双端同 selected indices）、`--two-pass`/`--rebuild-index`、环境变量（SALMON_BIN/SEQTK_BIN/IL_PAN_PYTHON/SALMON_INDEX/SALMON_QUANT_FLAGS）、输出表（TPM、counts 三视图、allelic ratio、segments、two_pass/*、subsample/）。`il_unified_gene_counts*.tsv` 被明确标为 **Salmon estimated counts (`NumReads`, fractional)**，不是 raw integer counts。
- T20 的 `GOLD/SILVER/CONFLICT` 在 README/STATE 中注明是证据排序 tier，不是显著性/FDR；`r_within_lcb90` 为启发式非覆盖校准；GSE151451 只作外部复现列且 sign agreement 与 strict replication 并列。未改变任何阈值/数值公式。

## 5. 门禁与验收结果（本次实际运行）

环境：Python 3.12.10（`D:\plantbio-venv\Scripts\python.exe`）、Windows 10 19044、numpy 2.5.5 / pandas 3.1.2 / scipy 1.18.1 / scikit-learn 1.9.1 / pytest 9.2.0。

### 5.1 pytest

| 运行方式 | passed | failed | skipped | returncode |
|---|---:|---:|---:|---:|
| Windows 默认 PATH（`tests/test_il_pan.py` 自行定位 Git Bash） | 298 | 0 | 11 | 0 |
| Git Bash 5.3.15 置于 PATH 前 | 298 | 0 | 11 | 0 |

原始输出：`tasks/inbox/T24_m1_fixes/evidence/raw_pytest_default_path.txt`、`raw_pytest_gitbash_first.txt`。11 个 skip 全部仍为原有构造性 skip（pxn_* unavailable、诚实标志不声称 requires_test_batch/requires_pairing）。新增 tests 全部通过：wave2 merge 6、t09b_permutation 1、lint 3、T01 Cramér 1、evidence/dedup/preflight 扩展等；总数由 284 → 298。

### 5.2 preflight（三份均须 ok=true / retraction_guard_ok=true）

| 文件 | ok | retraction_guard_ok | problems |
|---|---|---:|---:|
| `README.md` | true | true | 0 |
| `PROJECT_STATE.md` | true | true | 0 |
| `tasks/inbox/T24_m1_fixes/REPORT_T24_M1_FIXES.md` | true | true | 0 |

原始输出：`evidence/raw_preflight_README_md.txt`、`raw_preflight_PROJECT_STATE_md.txt`、`raw_preflight_REPORT_T24_M1_FIXES_md.txt`。`run_pytest_at` 新语义不再把“计数碰巧一致但 failed/errors/returncode 非零”判为 ok（新增 4 个单测覆盖 clean/failed/errors/nonzero returncode）。

### 5.3 lint_retracted_claims --files + --allow-retraction-context

```text
scanning 3 explicit file(s) (Gate 1 + Gate 2 only)
gate 1: 8 withdrawn-claim patterns -> 0 hit(s), 3 warning(s)
  WARNING: PROJECT_STATE.md:69: ... [withdrawal context; warning only]  (x3)
gate 2: 0 DOI occurrence(s) ... -> 0 problem(s)
gate 3: skipped ...
LINTER OK: 0 failures, 3 warning(s) (withdrawals downgraded)
```

3 个 warning 全部是 `PROJECT_STATE.md:69` 的 T07a 历史行（“已撤回/正式撤回”原文中保留的旧数字，仅历史记录，不是新主张）；T24 报告与 README 0 failure。原始输出 `evidence/raw_lint_T24.txt`。旧 `--kit` 路径未删除；独立 `tests/test_lint_retracted_claims.py` 通过。

### 5.4 其它

- `bash -n`：`scripts/sandbox/il_pan/run_il_pan_salmon.sh`、`scripts/cloud/00_setup_aws_tomato_env.sh`、`01_run_sample_worker.sh`、`02_run_pilot_batch.sh` 全部 **exit 0**（`evidence/raw_bash_n.txt`）。
- `git grep` 路径门禁：`scripts/` 中 Windows 盘符绝对路径 **0 hits**、`/home/` 或 `/mnt/[a-z]/` **0 hits**（`evidence/raw_script_path_hygiene.txt`）。可执行脚本的本地路径已参数化/环境变量化；历史 docs/inbox 里的旧路径（非本轮允许范围）仍在，不在 scripts 门禁内。
- `study_dedup` 在 `pilot_260` 上的 64 个 canonical study ID 未改（旧测试 `test_full_map_has_64_studies`/`test_actual_260_audit_and_ten_shuffles` 全绿）；`r_within_lcb90` 无算术改动。
- T24 未定义任何 M2 可比性阈值；未读取私有/未发表数据；未修改 `tasks/verified/T20*`、`T21*`、`T22*`、`tasks/inbox/T01*`–`T23*`、frozen 两个 il_pan 文件。

## 6. 交付物

- `REPORT_T24_M1_FIXES.md`（本报告，已过 preflight）
- `t09b_exact_permutation_630.csv`（630 assignments；每行 U_good、AUROC、is_observed、tail_ge_observed）
- `t09b_exact_permutation_summary.json`（U=812/864、12/630、输入 SHA256、1-NN 核对、定义）
- `metrics.json`
- `evidence/raw_pytest_default_path.txt`, `raw_pytest_gitbash_first.txt`, `raw_bash_n.txt`, `raw_script_path_hygiene.txt`, `raw_preflight_*.txt`, `raw_lint_T24.txt`
- 代码/测试变更：`scripts/sandbox/coexpr/{merge_wave2_and_run_cards.py,evidence_cards.py,study_dedup.py,build_trichome_cohort.py}`、`scripts/sandbox/qc/preflight_selfaudit.py`、`scripts/sandbox/manuscript_tables/lint_retracted_claims.py`、`scripts/verify/{recompute_t09b_study_permutation.py,run_T01_clean_audit.py}`、`scripts/sandbox/il_pan/{README.md,run_il_pan_salmon.sh}`、路径清理的 wsl_minipilot/norm_bench 脚本、tests（wave2、t09b、lint、T01、preflight、evidence）；`README.md`、`PROJECT_STATE.md`、`HANDOFF_ENV_SETUP.md`、`requirements.txt`、新增 `requirements-optional.txt`、`.gitignore`、`data/manifests/tomato_wave2_summary.json`、`reports/T01_cleaning_and_tomato_audit_report.md`。
