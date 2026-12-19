# T28a 交付报告 — M2 P0/P1 双审计问题清零

- **任务单**: `tasks/outbox/T28a_m2_p0_p1_scorer_and_evaluator_fixes.md`
- **基线**: `c14b292`（已 `git pull origin main`，包含 T26a/T26b 验收与封板 `M2_sim_lock_receipt.json`；本轮未触碰任何冻结/验收文件）
- **写入范围（严格）**: `scripts/sandbox/il_pan/evaluate_comparability_benchmark.py`、`scripts/sandbox/il_pan/score_comparability.py`、`scripts/sandbox/il_pan/configs/default_comparability_weights.json`、`tests/test_comparability_benchmark.py`、`tests/test_comparability_scorer.py`、`tasks/inbox/T28a_m2_p0_p1_fixes/`
- **未触碰**: `extract_salmon_infrv.py`、`build_cross_species_orthologs.py`、`scripts/sandbox/sim/`、`BENCHMARK_PROTOCOL.md`、`tasks/verified/`；未访问任何 held-out 数据。
- **配置**: `config_version = T28a-default-v1.1`，新增 `thresholds.extreme_infrv_threshold = 10.0`；配置 SHA-256 = `62d891cce1fa1d6ba4c56232af7af37fe7c2a3b792d010c7d6fba858262867e9`。

## 1. P0-01 — AURC / E-AURC / G3 的并列行序不变性

**问题**: 旧实现用 `np.argsort(-score, kind="stable")`，并列分数沿用输入行序，导致 AURC、E-AURC、bootstrap CI 与 G3 判定随行排列变化。

**修复**（`evaluate_comparability_benchmark.py`）:
- `aurc()` 改为**确定性期望并列前缀风险**：对分数降序、并列组内按 loss 升序稳定排序（`np.lexsort((loss, -score))`），每个严格相等的分数并列组 `m`（组内总 loss `k`，前序行数 `n0`，前序累计 loss `e0`）按
  `(e0 + j * (k / m)) / (n0 + j), j=1..m`
  计算期望前缀风险，再对全部位置取均值；无并列时退化为原前缀风险均值。
- `oracle_aurc` / `baseline_aurc`（B0–B4）、`per_sample_eaurc`、`block_bootstrap_g3` 每轮重采样以及 `evaluate_g3` 的 strata / 固定 100 kb bins 敏感性检查全部经同一 `aurc()` 计算，因此 point、E-AURC、95% CI 与 pass/fail 均与输入行序无关。
- 回归测试：`test_aurc_tie_prefix_risk_is_order_invariant`（全并列/部分并列/无并列 + 解析公式核对）；参数化 `test_g3_block_bootstrap_and_gate_are_permutation_invariant[all_tied|partial_tied|untied]`（4 次随机行置换，逐项比较 `point`、四条 95% CI、bootstrap draws、G3 pass/status 与固定 bin 敏感性 point）。

## 2. P0-02 — 唯一权威 `comparison_action` 与 `prediction_scope` 合同

**问题**: 旧 `--q-direct` 只读 `q_direct` 并用 `q_direct < 0.5` 重新阈值化；`comparison_action`/`prediction_scope`/`reason_tags` 被丢弃，重复键用 `keep="last"` 静默覆盖；GROUP_ONLY 仅在 `--arms` 路径过滤，两条输入路径行数可不同。

**修复**:
- `_prepare_q_direct()` 强制要求 `sample_id, gene_id, q_direct`；读取并保留可选 `comparison_action, prediction_scope, reason_tags, q_group`。对 `(sample_id, gene_id)` 重复键**直接抛出 `ValueError`**（不再 drop_duplicates / keep last）；若表含 `arm` 列则仅取 `arm == target_arm` 的行，若过滤后为空也 fail fast；无 `arm` 列时仅注入 primary target arm。
- `_resolve_arm_frame()` 把 scorer 的 `comparison_action` / `prediction_scope` / `reason_tags` 带入合并帧（q 提供的列才覆盖 arm 同名列，避免清空 arm 侧 scope）。`prepare_arm_frame()` 与 `_individual_frame()` 依据 **scope 或 action 任一为 GROUP_ONLY** 一律剔除，因此 `--q-direct` 与 `--arms` 两条路径进入 G2/G3/G4 的行集合完全一致。
- `_resolve_actions()`：当 `comparison_action` 列存在且非空时，G2 的 ABSTAIN vs DIRECT 与 G4 的 DIRECT/ABSTAIN 判定完全采用打分器给出的动作；`PRESENCE_ONLY` 既不计入 ABSTAIN 也不计入 DIRECT（作为 `n_other_action` 显式报告）；`q_direct` 不再用于覆盖动作。仅当 `comparison_action` 整列缺失（或个别空值）时才逐行回退 `q_direct >= --abstain-threshold`，并在 G2 overall/strata 与 G4 输出 `action_source`（`comparison_action` / `abstain_threshold_fallback` / `comparison_action_with_partial_threshold_fallback`）、`abstain_threshold_fallback` 布尔值与 `n_threshold_fallback_rows`。
- 回归测试 `test_action_scope_contract_ce5_ce8_qdirect_vs_arms_identical`：真实调用打分器构造 CE5（1.5× CDS 长度差 → `q_direct=0.595277 ≥0.5` 但权威 `comparison_action=ABSTAIN`、tag `ANNOTATION_ASYMMETRY`）与 CE8（MANY_TO_MANY tandem → `GROUP_ONLY`，`prediction_scope=GROUP_ONLY`）。`--arms` 内嵌动作 vs 外部 `--q-direct` 两条路径：`n_scored_individual_gene_rows` 同为 4、`denominators.primary` 相同、G2/G4 的 `n_direct=2, n_abstain=2, n_other_action=0` 与 `action_source="comparison_action"` 完全一致，GROUP_ONLY 2 行在两条路径均被排除；同时验证无 action 列时回退阈值且 `action_source="abstain_threshold_fallback"`、`abstain_threshold_fallback=true`。

## 3. P0-03 — 显式分母/缺失行账本、全零表达库惩罚与 M5-OFF 隔离

**修复**:
- 新增 `_arm_denominators()` 与 `_scored_mask()`：逐臂审计 `(sample_id, gene_id)` 完整性，输出 `n_expected_rows, n_group_only_excluded_rows, n_in_U_ref_expr_rows, n_scored_rows, n_dropped_missing_q, n_dropped_missing_infrv, n_dropped_missing_other_baseline, n_dropped_not_in_U_ref_expr, n_all_zero_library_rows, n_all_zero_library_samples, identity_ok`。写入 `benchmark_gates.json` 顶层与 `metadata.denominators`、`evaluator_metadata.json` 的 `denominators`，并包含 `primary`、`m5_off` 与按 `arms` 名称逐臂映射（其他 arm 仅审计自身列；`m5_off` 另记 `target::M5-OFF`）。恒等式 `n_expected_rows = group_only + not_U + missing_q + missing_infrv + missing_other_baseline + n_scored_rows` 由 `identity_ok` 显式给出。
- `_resolve_arm_frame()` 对 `U_ref_expr` 上 `sum(NumReads) == 0` 的全零表达库：将 `cgCPM_hat` 定义为 `0.0`，计算有限 `delta` 并强制 `loss_cat_2x = loss_cat_4x = loss_cat_1_5x = 1.0`、`loss_abs = max(|delta|, 2.0)`（并保持 `loss_sq` 一致），不再因除零产生 NaN 后在筛选阶段被丢弃或计为 0 误差；同时在 `all_zero_library` 列与分母账本 `n_all_zero_library_*` 显式记录。GROUP_ONLY 路径 `_evaluate_group_only_arm()` 同样实现全零库分母保护。
- `evaluate()` 对 `m5_off_arms` 调用 `_resolve_arm_frame(truth, m5_off_arms, target_arm, q_direct=None)`：M5-OFF 只使用 `m5_off_arms` 自身的 `q_direct/action/scope` 列，**绝不注入或覆盖** primary ON 的外部 `--q-direct` 分数；`m5_off` 结果带 `score_source="m5_off_arms_own_columns"`、`external_q_direct_applied=false`、自己的 `denominators`、G2/G3/G4。`action_contract.m5_off_external_q_direct_applied=false` 同步写入。
- 回归测试 `test_missingness_accounting_duplicates_all_zero_library_and_m5_isolation`：
  - 重复 `(sample_id, gene_id)` 的 q-direct 表 `pytest.raises(ValueError, match="duplicated")`；
  - 缺失 q 一行、缺失 InfRV 一行、非 U 一行 → `n_expected_rows=5, n_scored_rows=2, n_dropped_missing_q=1, n_dropped_missing_infrv=1, n_dropped_not_in_U_ref_expr=1, identity_ok=true`；同一账本经 `.tsv.gz` CLI 写入 `benchmark_gates.json["metadata"]["denominators"]["primary"]` 与 `evaluator_metadata.json["denominators"]["primary"]`；
  - 全零表达库：S2 `cgCPM_hat=0`、`loss_cat_2x=loss_cat_4x=1`、有限 `delta`/`loss_abs >=2`，`all_zero_library` 为真，S1 正常；`n_all_zero_library_samples=1, n_all_zero_library_rows=2` 且 4 行均保持 scored；
  - M5-OFF 自带反向 q 分数、ON 外部 q 分数为正序：结果 `m5_off.g3.point_delta_eaurc.B0` 精确等于仅用 M5-OFF 自身列独立评测的 `point`，且不等于 ON point；`external_q_direct_applied=false`。额外验证带 `arm` 列的 q 表中另一 arm 同名键行不会泄漏到 target arm。

## 4. P0-04 — GROUP_ONLY 成员计数与家族总量语义分离及按 arm 隔离

**修复**:
- 移除旧的 `NumReads` 组内均值（会把成员计数求和误算为均值）；新增 `_aggregate_group_predictions(..., group_value_mode="auto"|"member_sum"|"family_total")` 与 `_evaluate_group_only_arm()`：
  - `member_sum`（`gene_id != orthogroup_id` 的成员行）：按 `(sample, orthogroup)` 对 `NumReads` 求和；也支持每行 `group_value_mode` 列；
  - `family_total`（`gene_id == orthogroup_id` 的预聚合家族总量行）：同组相同值去重，出现冲突的家族总量直接抛 `ValueError`；
  - `auto` 按组判定：若组内任一行 `gene_id != orthogroup_id` 为 member_sum，否则 family_total；显式参数或每行列覆盖 auto 并检查冲突；
  - `q_group` 仅取组内有限值均值，仍只用于 GROUP_ONLY 目标，不进入 `q_direct`。
- `evaluate_group_only()` 严格按 `arm` 切成独立子集逐臂计算（不跨 arm 拼接）；`evaluate()` 在未显式给 `--group-only-arm` 时按 target arm 优先/排序确定性选择单个有 GROUP_ONLY 标记的 arm 进行评测，不混池其他 arm。多 arm 直接调用返回 `per_arm` 映射，单 arm 保持兼容的顶层结果。
- 回归测试 `test_group_only_member_sum_and_family_total_exact_and_arm_isolated`：成员计数臂 A 与家族总量臂 B 的完美预测均为 `pct_gt_2x=0.0, median_abs_log2fc=0.0, eaurc_q_group=0.0`，`mode_counts` 分别为 `{"member_sum": 2}` / `{"family_total": 2}`；`A+B` 合表后 `arm_name="A"`/`"B"` 结果分别与单独 A/B 完全相等，多 arm 调用 `per_arm` 同值；冲突家族总量 `ValueError`。

## 5. P1 — `score_comparability.py` 审计修复

1. **PAV/空白 `same_chromosome` 误判跨染色体**：`cross_raw` 仅对显式 `same_chromosome ∈ {0,false,no,n,f}`（或显式 `cross_chromosome` truthy）为真；空白/NaN/缺失/None 视为未知不判跨染色体。`pav_mask`（`is_pav` truthy、显式 `homology_class/kind` 为 PAV、`PAV_A:`/`PAV_B:` 正交群前缀）行强制 `cross=false` 且不因 cross/divergence 自动加 `REFERENCE_BIAS` 惩罚（显式 `reference_bias` 标志仍保留）。回归 `test_pav_blank_same_chromosome_not_cross_chromosome_or_reference_bias` 验证 PAV 空白/True cross 均无 `REFERENCE_BIAS`、clean 空白无、非 PAV 显式 `same_chromosome=False` 仍有。
2. **`_probability` 严格 [0,1] 校验、移除批次 `/100` 污染**：`_probability(values, percent_scale=False, column_name=...)` 对 parent identity、paralog identity、paralog k-mer overlap、genotype posterior 逐个值校验；仅对 `[1.0, 1.0005]` 轻微浮点值单独 clamp 到 1.0；负值或 `>1.0005` 直接 `ScorerError`（提示百分比尺度需显式 `--percent-scale`）。`score_features(..., percent_scale=False)` / `run_scoring(..., percent_scale=False)` / CLI `--percent-scale` 显式开启时才把 `>1` 的值按 `/100` 解释。回归 `test_probability_strict_validation_no_batch_contamination_and_percent_flag`：1.0004 单行 clamp 后整表与 1.0 基线 `assert_frame_equal`（其他行零扰动）；1.01/1.5/2/50/95 均抛错；95 加 `percent_scale=True` 等价 0.95。
3. **真值/误差列泄漏守卫与别名收紧**：新增 `FORBIDDEN_TRUTH_COLUMNS` 并在 `_read_table`、`merge_feature_tables`、`score_features` 中大小写不敏感地拒收 `E_count, loss, loss_cat_2x, error, abs_log2fc, is_true_deg, mismatch_stratum, stratum`（另含 `loss_cat_4x, loss_cat_1_5x, loss_abs, loss_sq, is_true_zero`）。移除宽泛别名 `state`、`genotype`、裸 `identity`、`sequence_identity`；`genotype_state` 仅认显式列，parent identity 仅认 `parent_sequence_identity/parent_identity/parent_cds_identity`，paralog 显式 `paralog_identity` 仍接受。回归 `test_forbidden_truth_columns_rejected`（参数化 8 列，同时验证 `merge_feature_tables` 拒收）与 `test_removed_broad_aliases_state_and_bare_identity_and_explicit_paralog`（`state="AA"` 被忽略→`genotype_state=UNKNOWN` + `GENOTYPE_UNCERTAIN`；裸 `identity=0.5` 被忽略→无 REFERENCE_BIAS；显式 `parent_identity=0.5` 正常触发；显式 `paralog_identity=0.9` 触发 GROUP_ONLY/PARALOG_AMBIGUITY）。
4. **零读数 / 结构缺失 / 极高 InfRV 的动作守卫**：新增诊断列 `coverage_status ∈ {OK, LOW_COVERAGE, ZERO_READS, MISSING_COVERAGE_METADATA}` 精确区分真实低覆盖（`NumReads < insufficient_coverage_reads`）、零读数与缺失覆盖元数据（NaN）；`extreme_infrv_threshold`（默认 10.0）以上或缺失 `InfRV` 记 `HIGH_INFERENTIAL_UNCERTAINTY`；`UNMEASURABLE` / `STRUCTURAL_ABSENCE` 分别带 `PARALOG_AMBIGUITY`+`INSUFFICIENT_COVERAGE` / `ANNOTATION_ASYMMETRY`+`INSUFFICIENT_COVERAGE`。`direct_guard_ok = coverage_status==OK & ~high_infrv_flag & ~availability_bad`，任何不满足者强制 `comparison_action != DIRECT`（降为 ABSTAIN 或保持 PAV PRESENCE_ONLY/GROUP_ONLY 的非 DIRECT 动作）。`REASON_ORDER` 追加 `HIGH_INFERENTIAL_UNCERTAINTY`；阈值全部外置到 JSON（`config_version T28a-default-v1.1`）。回归 `test_high_infrv_zero_reads_coverage_and_structural_absence_never_direct`：InfRV=50 与 NaN、NumReads=0/2/NaN、UNMEASURABLE、STRUCTURAL_ABSENCE 全部有标签且非 DIRECT；clean 仍 DIRECT；`LOW_COVERAGE` 与 `MISSING_COVERAGE_METADATA` 状态可区分。
5. **Flagged 完整性、`.tsv.gz` 与 pandas 3.x 安全性**：`write_outputs()` 的 `flagged_for_targeted_study.tsv` 现包含 `GROUP_ONLY/PRESENCE_ONLY/ABSTAIN` 以及 **带非空 `reason_tags` 的 DIRECT** 行（`n_direct_with_reason_tags` 入 meta）；`_read_table` 对 `.tsv.gz/.txt.gz` 等正确选择 tab 分隔并自动解压；新增 `_clean_text()` 容错 NaN/None/pd.NA，`homology_class` 部分缺失（pandas 3.1.2 StringDtype/pd.NA）不再因 `.str.lower()` 或 `astype(str)` 产生歧义；`merge_feature_tables()` 的 join key 也改用 `_clean_text`。回归 `test_flagged_includes_direct_tagged_and_gzip_and_partial_missing_homology`：`parent_sequence_identity=0.94` 的 mildref 为 DIRECT 且带 REFERENCE_BIAS，同时出现在 `comparable_direct_genes.tsv` 与 `flagged_for_targeted_study.tsv`；`homology_class=pd.NA` partial 输入正常回落 ONE_TO_ONE；`.tsv.gz` CLI 输出与未压缩一致。

## 6. 验证与交付物

- 全量 `pytest tests -q -rs`：**395 passed, 11 skipped, 0 failed, returncode 0**（`evidence/raw_pytest.txt`；基线 `c14b292` 为 375 passed/11 skipped，新增回归 20 例）。分文件：`tests/test_comparability_benchmark.py` **16 passed**、`tests/test_comparability_scorer.py` **24 passed**（含参数化用例）。
- `scripts/sandbox/qc/preflight_selfaudit.py --report tasks/inbox/T28a_m2_p0_p1_fixes/REPORT_T28a.md`：见 `evidence/raw_preflight_T28a_report.txt`。
- 产物：本报告、`metrics.json`、`evidence/raw_pytest.txt`、`evidence/raw_preflight_T28a_report.txt`。
- 版本与范围：仅修改上述 5 个允许源码/测试/配置文件并新增本任务交付目录；未改 `extract_salmon_infrv.py`、`build_cross_species_orthologs.py`、`scripts/sandbox/sim/`、`BENCHMARK_PROTOCOL.md`、`tasks/verified/`；未访问任何 held-out FASTQ/私有数据。

## 7. 诚实边界

- 所有新增验证均为合成夹具/单测；未声称任何真实数据性能、L3/L4a 或临床/生物学结论。AURC 并列期望前缀风险实现只改变并列情况的确定性约定，不改变无并列样本的原前缀风险定义。
- `comparison_action` 权威合同仅作用于具备该列的输入；无 `comparison_action` 列时仍按 `q_direct` 与 `--abstain-threshold` 回退并显式记录 `action_source`（不静默伪装为 scorer 动作）。
- `HIGH_INFERENTIAL_UNCERTAINTY` 为本任务新增的可选 reason tag（追加在核心六标签之后）；`--percent-scale` 是显式 opt-in，不改变普通 0–1 输入的严格校验。
- `extreme_infrv_threshold=10.0` 等默认阈值仍属于待 `DEV-SIM-01` 调优参数，锁定前仍以外部 JSON 为准；未写 `tasks/verified/` 或改动既有封板回执。
- P0-03 中 `n_dropped_missing_infrv` 只统计 `q_direct` 可用的 U 基因中 InfRV/B3 缺失；同时缺失 q 与 InfRV 的行先归入 `n_dropped_missing_q`（互斥记账），并在 `definition` 中说明。
- GROUP_ONLY 的 auto 语义依赖 `gene_id` 与 `orthogroup_id` 是否相等；若上游对预聚合家族总量使用非 orthogroup 的 gene_id，请显式设置 `group_value_mode`/`--group-value-mode family_total` 以免被当成成员计数求和。
