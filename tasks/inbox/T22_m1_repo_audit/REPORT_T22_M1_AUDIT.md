# T22（M1）PhytoAnchor 独立只读仓库审计报告

- **角色**：Independent Checker（独立审计员）
- **审计模式**：只读源码/测试/数据/README/PROJECT_STATE/docs；未制定 M2 可比性阈值，未读取私有或未发表数据（`deliverables/` 只做 tracked/ignore 元数据检查）。
- **基准**：`git fetch && git checkout main && git pull --rebase origin main`；HEAD = `0dc1d9d58b352ed8ccb94166bf410fefcbc9a585`（完整 hash）；审计时工作树 clean，仅本目录写入。
- **生成时间**：2026-12-19（Asia/Shanghai）
- **审计口径**：声称数量必须由**该 commit 的已提交内容**或可复跑的 clean worktree 支撑；“只在报告/聊天中出现”的数字按 `MISSING_RECEIPT`，不因叙述合理而升格。

## 1. 总裁决

**不是“可直接转入 tasks/verified”的状态。** 核心 T20/T21 代码与测试大体存在，T20 的 264/11、T21 的 273/11 在**把 Git Bash 放到 PATH 前部**后可在干净 worktree 复现；但存在 **1 个 P0-Blocker、9 个 P1-High、10 个 P2-Medium、4 个 P3-Low** 缺陷。最重要的阻断是：`PROJECT_STATE.md:85` 仍把已撤销的 `Solyc12g006820` 写成 `SlASAT1` 邻域候选（官方 preflight 对 PROJECT_STATE 报 retraction guard 失败）；另外 T21 的 two-pass selector 对 AA/AB 中的 LA0716 `is_pav` 实际保留，且逐样本 TPM 分母漂移，声称的“AA只留M82/genotype-matched”需要修正或重新限定。

- Claim traceability：**34 条**（T01/T07b/T09b/T14/T16/T18/T19/T20/T21）；**21 VERIFIED / 8 PARTIAL / 5 MISSING_RECEIPT / 0 BROKEN**。完整逐条记录见 `audit_claim_traceability.tsv`。
- Defects：**24** 条（见 `audit_defects.json` 与 §7）：P0 1、P1 9、P2 10、P3 4；另有 8 条红队科学有效性隐患 §8。
- Lint/Preflight：T20/T21 报告 `preflight_selfaudit.py --report` 为 0 problems；README 为 1 problem（中文“17 折”导致 false positive），PROJECT_STATE 为 9 problems（7 条中文 sample/fold 计数 false positive、1 条 line3 反引号 false positive、1 条 line85 真问题）。`lint_retracted_claims.py` 不能直接对任意文档运行（见 §5）。

## 2. 干净 worktree 复现 pytest

### 2.1 环境（实际使用）

| 项 | 值 |
|---|---|
| Python | 3.12.10 (tags/v3.12.10:0cc8128) [MSC v.1943 64 bit (AMD64)] |
| Python 可执行文件 | `D:\plantbio-venv\Scripts\python.exe`（`requirements.txt` 注释指明的同一环境） |
| OS | Windows 10 10.0.19044-SP0（Windows 10, 64-bit） |
| 核心包 | numpy 2.5.5, pandas 3.1.2, scipy 1.18.1, scikit-learn 1.9.1, pytest 9.2.0 |
| Bash（复现通过时） | `C:\Users\Administrator\AppData\Local\Programs\Git\bin\bash.exe`，GNU bash 5.3.15(2)-release (x86_64-pc-cygwin) |
| 默认 PATH 上的 bash | `C:\Windows\system32\bash.exe`（WSL bash；拒绝被传入的 `C:/...` 路径） |

### 2.2 声称值与实际

执行用户指定命令：

```text
python scripts/sandbox/qc/preflight_selfaudit.py --repro-commit 0dc1d9d \
  --claimed "273 passed / 11 skipped"
```

- 默认 PATH（未调整）：`actual.passed = 268`, `actual.skipped = 11`, `ok = false`（输出见 `evidence/raw_preflight_repro.txt`）。preflight 只解析 passed/skipped，**没有显示 failed**。
- 在同一 clean worktree 用 `python -m pytest tests -q -rs` 自查：**268 passed, 5 failed, 11 skipped in 20.37s**, exit code 1（`evidence/raw_clean_pytest.txt`）。
- 将 Git Bash 5.3.15 放到 PATH 前部后，同命令：**273 passed, 11 skipped in 19.39s**, exit code 0（`evidence/raw_clean_pytest_gitbash.txt`）；preflight 返回 `actual.passed=273`, `actual.skipped=11`, `ok=true`（`evidence/raw_preflight_repro_gitbash.txt`）。
- T20 报告声称的 `264 passed / 11 skipped`：在 b7f05ae 干净 worktree（Git Bash 前部）复现为 **264 passed, 11 skipped**；T20 定向 `tests/test_wave2_merge.py + tests/test_evidence_cards.py` 在 0dc1d9d 为 **23 passed**。T21 定向 `tests/test_il_pan.py` 为 **30 passed**（`evidence/raw_clean_pytest_b7f05ae.txt`、`raw_targeted_t20.txt`、`raw_targeted_t21.txt`）。

默认 PATH 下的 5 个失败全在 `tests/test_il_pan.py`：

1. `test_runner_passes_the_syntax_check_and_uses_lf`
2. `test_runner_quantifies_an_explicit_samplesheet_end_to_end`
3. `test_runner_subsample_reads_falls_back_to_algorithm_r_and_keeps_pairs_synced`
4. `test_runner_subsample_prefers_seqtk_and_passes_the_configured_seed`
5. `test_runner_two_pass_writes_two_pass_counts_and_tpm`

根因：测试的 `BASH = shutil.which("bash")` 在默认 PATH 找到 `C:\Windows\system32\bash.exe`（WSL），而测试将脚本路径转成 `C:/...` 后交给它，WSL bash 不识别 Windows 盘符路径；Git Bash 在前时 `which("bash")` 得到 Git Bash，全部通过。这是**环境配置/测试可移植性缺陷**：`HANDOFF_ENV_SETUP.md` 没有声明 Git Bash 必须前置；T20/T21 报告正文的复现命令有该 PATH 设置，但不能补救 README/HANDOFF 对陌生人的默认指导。

### 2.3 每条 skipped 的具体原因（11/11）

来源：0dc1d9d 干净 worktree JUnit（`evidence/raw_clean_pytest_junit.xml`）与 `-rs` 输出。全部为构造上不可用/标志诚实性跳过，不是环境缺依赖：

| # | 节点 | 原因 |
|---:|---|---|
| 1 | `tests.test_methods_v2.TestGroupBLogScale::test_b_group_fits_on_log_scale[pxn_nopair]` | `pxn_nopair is unavailable by construction` |
| 2 | `tests.test_methods_v2.TestGroupBLogScale::test_b_group_fits_on_log_scale[pxn_paired]` | `pxn_paired is unavailable by construction` |
| 3 | `tests.test_no_leakage.TestFlagHonesty::test_batch_methods_really_use_the_batch[pxn_nopair]` | `pxn_nopair does not claim requires_test_batch` |
| 4 | `tests.test_no_leakage.TestFlagHonesty::test_batch_methods_really_use_the_batch[pxn_paired]` | `pxn_paired does not claim requires_test_batch` |
| 5 | `tests.test_no_leakage.TestFlagHonesty::test_batch_methods_really_use_the_batch[qn_target]` | `qn_target does not claim requires_test_batch` |
| 6 | `tests.test_no_leakage.TestFlagHonesty::test_batch_methods_really_use_the_batch[ruvg_seg]` | `ruvg_seg does not claim requires_test_batch` |
| 7 | `tests.test_no_leakage.TestFlagHonesty::test_pairing_methods_refuse_zero_overlap[combat_addon]` | `combat_addon does not claim requires_pairing` |
| 8 | `tests.test_no_leakage.TestFlagHonesty::test_pairing_methods_refuse_zero_overlap[fsqn]` | `fsqn does not claim requires_pairing` |
| 9 | `tests.test_no_leakage.TestFlagHonesty::test_pairing_methods_refuse_zero_overlap[qn_target]` | `qn_target does not claim requires_pairing` |
| 10 | `tests.test_no_leakage.TestFlagHonesty::test_pairing_methods_refuse_zero_overlap[ruvg_seg]` | `ruvg_seg does not claim requires_pairing` |
| 11 | `tests.test_no_leakage.TestFlagHonesty::test_pairing_methods_refuse_zero_overlap[tdm]` | `tdm does not claim requires_pairing` |

### 2.4 关于“本机 277 passed”的差额

**不能归因于未跟踪测试文件。** 证据：`git status --short --ignored --untracked-files=all tests` 仅显示 `tests/__pycache__/*.pyc`（被忽略字节码），没有任何未跟踪 `.py`；`git ls-files tests` 与工作树文件逐一一致；main 工作树 `pytest --collect-only` 与 clean HEAD 均收集 **284 tests**（=273 passed + 11 skipped）。因此“277 passed”在当前 checkout 不可复现，也不是未跟踪测试文件所致；它更可能来自旧 commit/旧环境/旧的本地改动记录。需要求提出 277 的人给出 commit hash + 环境，否则不得当作本基准的 claim。

## 3. 结论追溯矩阵（摘要）

完整 34 行（含 source_doc_line、输入存在性、脚本、参数记录、输出、统计检验、status、notes）在 `audit_claim_traceability.tsv`。摘要：

| Task | 行数 | VERIFIED | PARTIAL | MISSING_RECEIPT | 关键判断 |
|---|---:|---:|---:|---:|---|
| T01 | 5 | 2 | 2 | 1 | 三物种清洗与 p1 8 条污染可复核；tissue_v2 bridge 20 与当前 canonical 重算 21 不符；Cramér V 0.847 只更正到 T13，T01 脚本/报告仍 0.822；无 T01 verified 单。 |
| T07b | 3 | 2 | 0 | 1 | head-vs-seqtk 数字与 6 样本 chloroplast 可复核；gVCF 916万/1.65万只在报告正文，无计数 receipt。 |
| T09b | 2 | 1 | 0 | 1 | AUROC/U/38×/1-NN 可由距离矩阵 + QC 重算（n=864 对）；研究级置换 p=0.01905（12/630）无脚本/逐次表。 |
| T14 | 2 | 2 | 0 | 0 | GSE65242 0.02049、k-mer 0.495–0.526、玉米 0.75、LOCO 4/4 均由 JSON 支持。 |
| T16 | 3 | 3 | 0 | 0 | 260/272、540.6s、polyA 内 p=0.797、Fig6 width/font 均可读回 JSON。 |
| T18 | 3 | 3 | 0 | 0 | 507/GSE replication、零方差修复、17 折 BA/F1 均有 JSON；本审计只做字段核对，未重跑全流程。 |
| T19 | 4 | 2 | 2 | 0 | 35 GSM/64 studies/10 shuffles 可复核；SlASAT1 序列回执 JSON 可读但无生成脚本；TrackA OG17837 只在本地 deliverables，按边界未读。 |
| T20 | 6 | 3 | 2 | 1 | 264/11、PSY1/tier、PI 40 行、GSE 隔离有回执；Wave-2 真实合并仅 synthetic；retraction guard 未使官方 state 通过；未归档。 |
| T21 | 6 | 3 | 2 | 1 | 273/11、30 tests、三层同源/counts/subsample 有 synthetic receipt；two-pass 仅部分成立（PAV 与 TPM 分母问题）；无真实 IL12-2 运行；未归档。 |

### 3.1 无法直接追溯到已提交产物的数字/声明（README/PROJECT_STATE/T20/T21 报告）

- **T09b 研究级精确置换 p=0.01905（12/630）**：只出现在 `PROJECT_STATE.md:74` 与 `tasks/verified/T09b_forensic_snp_verified.md:4`；全库无 630 次置换的脚本、标签抽样表或逐次结果。配对 U 检验可重算，但研究级 primary p 不能。**MISSING_RECEIPT**。
- **T07b gVCF “916 万 hom-ref vs 1.65 万变异”**：只在 `tasks/verified/T07b_minipilot_verified.md:19` / `REPORT_T07b_REAL_FASTQ.md:19,119` 出现；无计数表、脚本或 VCF 汇总 receipt。
- **T01 修正后的 Cramér's V=0.847**：只由 T13 `Table1.tsv:158`、`number_registry.json`、`REPORT_T13.md:60` 支持；T01 `run_T01_clean_audit.py:526-527,622` 仍算/打印 0.822，`T01` 报告仍 0.822。PROJECT_STATE line37 已写 0.847，T01 自身不可重跑得此值。**PARTIAL**。
- **T01 多组织桥接研究 20**：当前 `data/canonical/tomato_samples_clean.csv` 按 T01 脚本自己的定义（非 EXCLUDE、tissue_v2 != other/unknown、>=2 类）得 **21** 个 GSE；只有额外排除 callus/cell 或 other/unknown 之一才得 20。基线 16 也未保留旧 classifier 可重算。**PARTIAL**。
- **T20 k=3/5/10 Top-50 sensitivity**：只在 `REPORT_T20_EVIDENCE_CARDS_V2.md:57-71` 的 Markdown 表；`tasks/inbox/T20_evidence_cards_v2/` 没有独立 sensitivity CSV/JSON，脚本也没有 receipt 文件。可视为 report-only，不给 VERIFIED 统计回执。
- **PROJECT_STATE:88 TrackA OG17837 419/419**：依赖本地未推公库 deliverables；T19 inbox JSON 无该字段。按 T22 边界未读取私有/未发表 deliverables，故本审计无法复核。**PARTIAL**。
- **PROJECT_STATE:90 “Wave-2 409→669”**：只有在排除 Wave-2 CSV 中 8 个空 run_accession 未解析 GSM 后才成立；CSV 的自然行/GSM 计数是 417→677。见 §6 manifest reconciliation，**需显式限定**。
- README 第 6 行的 `p=0.01905` 与上述 T09b 同源，无法由提交产物复核；其余本报告重点列出的 README 数字（AUROC、17 folds、BA/F1、LOCO）在 `T09b/T14/T18` 的 JSON/CSV 有回执，其中 AUROC/U 由本审计重算。

## 4. T20 与 T21 源码/文档一致性

### 4.1 T20：支持感知排序、GSE 隔离、守卫、合并

- `r_within_shrunk` 实为 `sign(r)*|r|*sqrt(N_eff/(N_eff+k))`，默认 k=5（`evidence_cards.py:122-138`）；`query_coexpr_card.py:30-34` 默认 `--rank-by shrunk --shrink-k 5.0`，与 T20 报告一致。
- 级别阈值与报告一致（`evidence_cards.py:180-205`）：CONFLICT 优先；GOLD 需 `missing_reason==OK`、drop-1 稳定、`N_eff>=10`、`|r_within|>=0.40`、`lcb90>=0.25`；SILVER `N_eff>=5` 且 `|r|>=0.35`；BRONZE `n_valid>=5`；其余 LOW_SUPPORT。实测交付 CSV：GOLD117/SILVER77/BRONZE30/LOW_SUPPORT76/CONFLICT0；PSY1 旧 #1 `Solyc11g028165` 降到第 12（`SILVER`，r=-0.974254,N_eff=5），新前三 `Solyc09g091580`/`Solyc01g081480`/`Solyc04g040190` 均 GOLD，和报告一致。
- `r_within_lcb90` 实际公式是 `tanh(max(0, |atanh(r)| - z90*sqrt(1/sum(w)+tau2/N_eff)))`（`evidence_cards.py:141-159`），但点估计 `r_within` 是 `w=df` 的固定效应 Fisher-z 加权均值，SE 并非 DL 的重估计随机效应权重 `1/(v+tau2)`；它是**启发式/未做覆盖校准**的“下界”（D-P2-08）。报告应避免把它当作严格 90% 随机效应 CI。
- **GSE151451 绝不混池已验证**：`load_evidence_engine` 只用 `tpm_path` 读表达（`evidence_cards.py:808-820`），GSE 通过独立 `load_gse151451_ranked` 得到 `gse_data`（line 834-837），从未拼接进 `mat`/`meta`。GSE 仅作为 `r_gse151451_pericarp`/`gse151451_sign_agree` 列输出（line 664-700）。T20/T18 报告明确仅外部复现；本审计认可隔离实现。
- **`Solyc12g006820` 守卫**：`preflight_selfaudit.py:161-207` 的 `check_retraction_guard` 和测试存在，对清晰的 “is NOT SlASAT1” 可拦截/放行；但 PROJECT_STATE line85 仍含未撤回表述且 line3 的 Markdown 反引号形式被误报（D-P0-01、D-P2-04）。守卫尚不能使项目自身 state 通过。
- **Wave-2 合并**：`merge_wave2_and_run_cards.py:319-340` 先排除全部 overlap 列再 QC。`overlap` 的 pilot 副本若 mapping<10 被拒，合格 wave 副本已经不在 `new_wave_cols`，两个副本都会被静默失去（D-P1-03）。`tests/test_wave2_merge.py` 的合成 fixture 只有新鲜低 mapping 样本，没有 overlap×低 mapping case，因此 23 项全过也不覆盖该 bug。`duplicate columns` 与 `pilot_qc.drop_duplicates("gsm", keep="first")` 也是 first-wins 静默去重；至少应把这些 duplicate 记入 warnings/冲突测试（P2 notes）。
- T20 报告 `evidence_cards_summary.json` 的文件路径写成了本机绝对 Windows 路径（`C:\Users\Administrator\...`），也属于 D-P1-09 的路径卫生问题（只读证据，不修改）。

### 4.2 T21：`select_transcripts_for_two_pass` 的实际行为（核心核对）

对 `0dc1d9d` 的 `parse_il_pan_quant.py:770-802`，本审计直接 import 模块、构造独立 rows/segments 复核（`evidence/_probe_two_pass.py` 与输出 `raw_two_pass_probe.txt`）：

| 输入行/所在区间 | 实际 selected？ |
|---|---:|
| LA0716 `is_pav=1`，无 M82 coords（构建器给 LA PAV 的常态） | **True** |
| LA0716 `is_pav=1`，带一个落在 **AA** 的 M82 interval | **True**（特殊分支在 state 判定之前，无条件加） |
| LA0716 `is_pav=1`，带一个落在 AB 的 interval | **True** |
| M82 `is_pav=1`，带 M82 interval 落在 **BB**，无 LA 同源 | **False**（state=BB 只收 parent LA） |
| M82 `is_pav=1`，无 coords | **True**（state None 保留） |
| strict M82 in AA | True；strict LA in AA | False；AB 双方均 True |

因此“AA只留 M82、BB只留 LA0716（含 true PAV）、AB 双亲”的**标题性概说只在非-PAV 严格转录本成立**：对所有 LA0716 true PAV，实际始终保留（AA 也保留）；对带 BB interval 的 M82-only PAV，实际被删（和 LA PAV 的处理不对称）。构建器 `build_dual_parent_pantranscriptome.py:368-370` 给所有 LA PAV 写空坐标，所以 fixture 中 `test_two_pass_transcript_cropping_logic` 的 `assert any(...PAV_LA_...)` 只看“被保留”，并不区分其所在 region；不能证明 genotype-matched。报告 line112 只披露“无 M82 坐标的 true LA0716 PAV 始终保留”，但 line17/line105 的 headline 仍承诺 AA only M82。这是 **PARTIAL**，见 D-P1-01。

另：`quantify_sample` 在 `allow_missing_transcripts=True` 时把缺失（被裁剪）的转录本作为 0，仍使用 Salmon 对该样本裁剪索引的 TPM 值；合并后 `il_unified_gene_tpm.tsv` 每列独立 sum≈1e6。`max_abs_column_sum_deviation_from_1e6`（line606）只检查这个条件，会显示"通过"；但每个样本删除的等位不同，**TPM 的分母不同，跨样本比较不是同一组成性空间**（D-P1-02）。Pass1 的 genotype 调用（line 104-112）来自同一批 reads，Pass2 又用其裁剪，存在循环性/winner's curse（D-P2-09）。计数 `il_unified_gene_counts*` 可作为替代，但 Salmon NumReads 是 EM expected/fractional counts，不是整数 raw reads（D-P3-04）。

T21 其它核对：

- `tests/test_il_pan.py` 30 passed；报告中 21 旧测试 + 9 新测试均包含在 30 内（本审计只核对测试数字，不逐项重审旧 21 项）。
- `run_il_pan_salmon.sh` 的 `bash -n` = 0；`scripts/cloud/00_setup_aws_tomato_env.sh`、`01_run_sample_worker.sh`、`02_run_pilot_batch.sh` `bash -n` 均为 0（`evidence/raw_bash_n.txt`）。
- `--homolog-links`、`--subsample-reads/--subsample-seed`、`--two-pass` 在 runner 头部 usage 有列出，`build_dual_parent_pantranscriptome.py` 的 docstring 也写 `--homolog-links`；但 **根 `README.md` 与 `scripts/sandbox/il_pan/README.md` 完全没有 T21 新参数/输出**（D-P2-01）。`--rebuild-index` 被 runner 接受但 usage 未列（D-P3-01）。
- 新测试 `test_homolog_links_three_tier_grouping`、`test_homolog_linked_reads_are_summed_and_do_not_contaminate_breakpoints`、`test_native_unified_gene_counts_and_indexed_views`、`test_algorithm_r_subsampling_is_uniform_and_pair_synced`、`test_runner_two_pass_writes_two_pass_counts_and_tpm` 在干净 tree 通过；全部仅是合成夹具，报告 line7 已承认没有真实 IL12-2 12 库，故只能支持 synthetic-only，不足以证明真实渐渗系定量有效（D-P2 限制，不是虚假陈述）。

## 5. Linter、Preflight 与清单核对

### 5.1 `preflight_selfaudit.py --report`（原文见 `evidence/raw_preflight_reports.txt`）

| 报告 | ok | problems | retraction_guard_ok | 说明 |
|---|---:|---:|---|---|
| `README.md` | false | 1 | true | line6：`AUROC=0.9398` 同段有“17 折”，但 `FOLD_HINT_RE` 仅认英文 folds/scorable/n=，属中文 fold false positive。 |
| `PROJECT_STATE.md` | false | 9 | false | 7 条 line53,69,74,77,79,86,88 为中文样本数/折数/未写 n 的 report_text 命中（其中多条 false positive）；line3 正确撤回句因反引号导致 guard false positive；**line85 是真实 stale retraction**。 |
| `T20.../REPORT_T20_EVIDENCE_CARDS_V2.md` | true | 0 | true | T20 报告本身过 guard。 |
| `T21.../REPORT_T21_IL_PAN_V2.md` | true | 0 | true | T21 报告本身过 guard。 |

### 5.2 `lint_retracted_claims.py`

- 该脚本不是通用文档 linter：`DEFAULT_KIT = tasks/inbox/T13_manuscript_kit`，`gate_numbers()` 强制读取 `MANUSCRIPT_METHODS_RESULTS_DRAFT.md` 与 `tables/number_registry.json`，按目录 `rglob` 扫 md/tsv/tex/json。
- 按要求运行 `--kit README.md`、`--kit PROJECT_STATE.md`：均 `LINTER FAIL: nothing to scan`；`--kit tasks/inbox/T20_evidence_cards_v2` / `.../T21_il_pan_v2`：gate1/gate2 无 hit 后均在 gate_numbers 抛 `FileNotFoundError`（证据 `raw_lint_retracted_cli.txt`）。
- 直接调用模块的 gate1/gate2（`evidence/_lint_scan_docs.py`，结果 `raw_lint_retracted_direct.txt`）：README 0 hit、T20 0 hit、T21 0 hit；PROJECT_STATE **3 hits**，均在 line69 的 T07a 行“**已撤回 84.5% 误算**…**正式撤回 0.434 与 13×**”等撤回叙述，不是现行主张。linter 的 gate1 对撤回语境不区分（D-P2-06）；不能以此说 README/PROJECT_STATE 通过了该 linter（它们实际上无法以 CLI 运行）。
- 结论：当前项目未把该 linter 接入 README/PROJECT_STATE/T20/T21 文档门禁；T20/T21 报告真正通过的是 preflight 的 report_text/retraction guard，不是 T13 数字 linter。

### 5.3 两个 manifest 对账（`evidence/raw_manifest_check.txt`）

| 指标 | 实际值 |
|---|---:|
| `tomato_wave2_trichome_pericarp_il_srr_resolved.csv` 行数 | 616 |
| 唯一 GSM | 417 |
| 唯一非空 `run_accession` | 608 |
| 空 `run_accession` 行 | 8（GSM9877424–GSM9877431，`il_bil`） |
| 唯一 run_accession 计数（把空值也当一个值） | 609 |
| CSV 按 `wave2_category` 唯一 GSM | trichome 34 / pericarp_ripening 265 / il_bil 118 |
| `tomato_wave2_summary.json` | total_selected_gsms 417, resolved_gsms 409, unresolved 8, resolved by cat 34/265/110, total_runs 608 |
| pilot `tomato_pilot_284_srr_resolved.csv` | 360 行, 284 unique GSM, 348 unique nonblank runs, 12 blank-run rows |
| **精确 GSM 重叠（Wave-2 全部 vs pilot 全部）** | **0** |
| 精确非空 run_accession 重叠 | 0 |

结论：summary 的 409/608 是**排除 8 个未解析 `il_bil` GSM 后**才一致；名为 `*_resolved.csv` 的文件实际包含它们，所以任何按行/按 unique GSM 的下游计数得到 417（naive 260+417=677，而不是 Wave-2 声称的 260+409=669）以及 `il_bil` 118 而不是 110。必须修文件名/过滤/断言（D-P1-08）。

## 6. 陌生人复现性与隐私卫生

- **Python imports**（`evidence/raw_import_scan.txt`，80 个 `.py`）：第三方依赖超出 requirements 的有 `PIL`（scripts/sandbox/viz 两脚本）、`matplotlib`（同两脚本）、`requests`（real_geo fetch 脚本）；`torch` 仅可选（requirements 注释掉，测试可跳过）。`gh_checkpoint` 是仓库内 `scripts/sandbox/real_geo/gh_checkpoint.py`（本地 helper，不是外部包）。
- **环境文件**：仅有 `requirements.txt`；无 `environment.yml`、`pyproject.toml`、`setup.cfg`、`setup.py`、`Pipfile`、`uv.lock`。`HANDOFF_ENV_SETUP.md:72-76` 声称 requirements 覆盖 statsmodels/matplotlib/seaborn/pyarrow/openai/httpx/requests/tenacity/pydantic/python-dotenv/tqdm/pytest/ruff，与文件实际只有 numpy/pandas/scipy/scikit-learn/pytest 不符。HANDOFF:22 说本机不需要重型生信工具，但当前 `il_pan` runner 实际直接调用 salmon/bash（并可选 seqtk），cloud/旧分析也依赖 fastp、bcftools、samtools、minimap2、fasterq-dump、Rscript、aws CLI 等。这是旧文档未随 Phase3 更新（D-P1-07）。
- **干净环境安装**：本机 `D:\plantbio-venv` 有 requirements 的 5 个包；缺 scipy 的系统 Python 在 `import scipy` 即失败（本审计用它只作对比，实际测试用 plantbio-venv）。陌生人仅按 HANDOFF 创建共享环境应可跑 pytest（若 Git Bash 前置），但无法跑 plots、geo fetch 等全部脚本；可跑范围必须显式列出。
- **硬编码绝对路径**（`git grep` on 0dc1d9d，排除本审计）：30 个 tracked 文件含 Windows 盘符绝对路径；6 个含 `/home/` 或 `/mnt/`。代表性可执行文件：`scripts/sandbox/coexpr/build_trichome_cohort.py:43`（`C:\Users\Administrator\.zcode...`）、`scripts/sandbox/wsl_minipilot/t14_stream_kmer_fastq.py:15,20-21,62`、`scripts/sandbox/wsl_minipilot/fetch_sra_minipilot.py:101`、`scripts/sandbox/norm_bench/run_r_crosscheck.py:47`、`deliverables/20261216_trackA_real_il_pan/run_trackA_real_il_pan.sh:4,7-9`（`/home/hp/miniconda3/...`、`/mnt/d/DSH Desktop/...`）。`requirements.txt:4` 也写 `D:\plantbio-venv`。这些不是 API key，但泄露用户名/路径且破坏可移植性（D-P1-09）。
- **私网 IP/密钥**：对 tracked 文件 `git grep` 正则（RFC1918、CGNAT、key-like pattern、private key BEGIN）**未发现任何私网 IP 或真实 token/private key**；`.env.example` 仅有空 key 名与公开 base URL。**未发现需要立即 rotate 的 secret**。`docs`/报告中的历史临时路径是路径卫生问题，不是凭证泄漏。
- **`.gitignore`**：不忽略 `deliverables/`（check-ignore 无输出），仓库却已跟踪 9 个 `deliverables/20261216_trackA_real_il_pan/...` 文件；PROJECT_STATE:89 又声称有本地未推公库的 MGI30 deliverables。未来把本地/未发表交付物放进该目录有误提交风险（D-P2-10）。按 T22 要求，本审计未读取 deliverables 内容或任何私有/未发表数据。
- `T19_evidence_cards/evidence_cards_summary.json` 与 T20 同名 summary 里含本机绝对路径（`C:\Users\Administrator\Documents\deepseek-harness\...`）；是输出可移植性/路径泄露同一类。

## 7. 分级缺陷清单与最小修复（完整证据/影响在 audit_defects.json）

### P0-Blocker（1）

- **D-P0-01** — `PROJECT_STATE.md:85` 仍把已撤销的 `Solyc12g006820` 写成 `SlASAT1` 邻域候选；`preflight --report PROJECT_STATE.md` retraction_guard 失败。该行是真实的 stale claim（不是反引号误报）。**最小修复**：改 T17 行为“已撤销候选（T19 0/419 8-mer，非 SlASAT1）”或删候选并指向 T19；重跑 preflight 并保存通过输出；验收前不得宣称 state 通过。

### P1-High（9）

- **D-P1-01** — T21 two-pass 对全部 LA0716 `is_pav` 无条件保留（AA/AB 也保留；有 AA interval 仍保留），BB 区间 M82 `is_pav` 反被删；与“AA只留M82”冲突。**最小修复**：有坐标 LA PAV 按 state 判定（AA/AB 不保留，仅 BB 保留）；无坐标 PAV 标 unassignable 并量化；若坚持始终保留，改报告 headline 并量化所有 LA PAV 对分母影响。补 LA PAV@AA 与 M82 PAV@BB 测试。
- **D-P1-02** — two-pass 每样本裁剪参考导致 TPM 分母/组成漂移；程序只检查列和 1e6，不报错；跨样本 Pass2 TPM 不可直接比较。**最小修复**：跨样本用 counts+统一归一化，或对共同特征集重算分母；逐样本报告 removed transcript/TPM fraction、参考长度；不要用列和检查代替共同分母诊断。
- **D-P1-03** — `merge_wave2_and_run_cards.py:319-340` overlap 在 QC 前决定；pilot 重叠列失败则 wave 合格副本被静默丢弃。**最小修复**：先对两波所有列 QC，再按通过者做 pilot 优先去重；pilot 失败/wave 通过时保留 wave 并记录 replacement；补 overlap×低 mapping 测试。
- **D-P1-04** — T09b 研究级置换 p=0.01905（12/630）无脚本/逐次 receipt，不能重算。**最小修复**：提交带 seed/抽取规则的 630 次研究级标签置换脚本和逐次结果 CSV（或降级报告）；否则正式显著性只能 report-only。
- **D-P1-05** — Project ledger 未回写 T20 完成/T21：`PROJECT_STATE.md:90` T20 仍 DISPATCHED，无 T21 行，无 `tasks/verified/T20*`/`T21*`。**最小修复**：验收后补 verified 与 state；在此之前状态标 UNVERIFIED-INBOX，不写成完成。
- **D-P1-06** — 默认 PATH 下 5 个 il_pan runner 测试因 WSL bash 取到而失败（268/5/11），只有 Git Bash 前置才 273/11；HANDOFF 未记录；preflight 不输出 failed。**最小修复**：把 Git Bash 前置/最低版本写进 HANDOFF 并在测试前校验；或修改 requires_bash/路径传参，对系统 WSL bash 明确 skip；preflight 增加 failed 输出。
- **D-P1-07** — requirements 只 5 包，实际还要 Pillow/matplotlib/requests 及多种外部二进制；无 environment.yml/pyproject；HANDOFF 的覆盖声明过时。**最小修复**：补依赖清单/环境锁，列清必需 vs 可选 binaries（salmon、fastq、seqtk、bcftools、samtools、minimap2、Rscript、AWS CLI 等）和版本，更新 HANDOFF 到当前目录。
- **D-P1-08** — Wave-2 `*_resolved.csv` 实际 616 rows/417 unique GSM/8 blank-run GSMs；summary 409 resolved/608 runs 只是过滤后一致；`il_bil` CSV 118 vs summary 110；pilot 亦有 12 blank。**最小修复**：resolved 文件只留有非空 run 的 409 GSM（或增加 is_resolved 列并改名）；从同一过滤生成 summary；加断言与文档说明。
- **D-P1-09** — 30 tracked 文件含 Windows 盘符绝对路径、6 个含 `/home` 或 `/mnt`；多个 executable 脚本（build_trichome_cohort、t14_stream、fetch_sra、run_r_crosscheck、deliverables/run_trackA 等）不能原样给陌生人跑。**最小修复**：改成参数/环境变量/仓库相对路径；清理 requirements 注释的本机路径；CI 加绝对路径扫描（文档示例除外）。

### P2-Medium（10）

- **D-P2-01** — 根 README 与 `scripts/sandbox/il_pan/README.md` 缺 T21 新参数/输出（homolog-links/homology_tier/counts/subsample/two-pass/rebuild-index）；README 仍是 v1 用法。**最小修复**：更新 Usage、参数和输出表，给 synthetic smoke example；根 README Phase3A 链到 T21 报告/限制。
- **D-P2-02** — T01 Cramér V=0.847 修正只在 T13 产物；T01 脚本仍用 observed-only 算法并打印 0.822、T01 报告仍 0.822。**最小修复**：修 T01 cramers_v 计空单元格期望（scipy 对照），重生成 T01 报告与 canonical；加 regression test 固定 0.847。
- **D-P2-03** — PROJECT_STATE:36 多组织桥接 20 与当前 canonical 按脚本自身定义重算 21 不一致（callus/other 定义决定 20/21）。**最小修复**：统一组织集定义、由 canonical 生成研究列表 receipt + 断言，更新报告/state。
- **D-P2-04** — preflight retraction guard 对 `非 `SlASAT1``（反引号）误报 line3；真正 line85 也报，二者混在一起。**最小修复**：剥离 Markdown inline code 或容许否定 regex 跳过反引号；加 line3 通过/line85 不通过双测例。
- **D-P2-05** — preflight FOLD_HINT_RE 只认英文 folds/scorable/n=；“17 折/23 样本/76 样本”等被误报 metric without fold count or n（README 1 + PROJECT_STATE 7 类）。**最小修复**：扩展中文“折/样本/研究”和全角 n＝，加中文正反例测试，区分 missing_n 与 no_match。
- **D-P2-06** — `lint_retracted_claims.py` 只接受 T13 manuscript kit，无法按要求扫描 README/PROJECT_STATE/T20/T21；CLI 崩溃/空扫；gate1 对 line69 的撤回叙述误报3 hits。**最小修复**：拆 general `--file/--files` 模式只做 gate1/2（无 manuscript 则跳过 gate3）；支持撤回上下文；保留 T13 kit 模式；把实际扫描结果纳入 docs gate。
- **D-P2-07** — study_dedup 单 GSM cross-listed 桥接即可把整个 GSE 连通分量合并（无阈值/复核/桥接计数）；无 GSE 样本每个成为 UNASSIGNED_<gsm> 独立 study。**最小修复**：输出每个 component 的 bridge GSM 数、min overlap、不同研究计数；对单 GSM 桥接 threshold/quarantine；UNASSIGNED 不计独立 study 或单独排除；加两边界测试。
- **D-P2-08** — r_within_lcb90 的点估计是固定效应 Fisher-z，SE 却用 `1/sum(w)+tau2/N_eff` 的近似随机效应公式，未做覆盖校准，却被 GOLD 当硬门。**最小修复**：实现 DL 随机效应权重点估计+SE（或正名/heuristic 不称 90% CI），加零/高异质/权重不均模拟报告经验覆盖与 FDR。
- **D-P2-09** — two-pass Pass1 的 AA/AB/BB 由同一批 reads 得出，Pass2 用其裁剪再用同批 reads 评估，无独立 genotype 验证；误判会被自证强化。**最小修复**：外部 DNA/父本特异 k-mer/held-out SNPs 验证 segments，报告误判率与 confidence；低信息样本保留双亲或做错误敏感性。
- **D-P2-10** — `.gitignore` 不忽略 deliverables/，且已有 9 个 tracked deliverables 文件，与“本地未推公库”备注风险冲突。**最小修复**：ignore deliverables 只对公开白名单例外，或把已授权 public deliverables 移出该目录；CI/board_sync 检查 tracked deliverables与敏感文件名。

### P3-Low（4）

- **D-P3-01** — runner usage/README 未列 `--rebuild-index`（实际 line79/209-213 支持）；**最小修复**：补 usage/README 与 --help 断言。
- **D-P3-02** — `is_pav` 非整数字符串在 selector 静默 fallback 0（parse:786-789），可把手改/坏 map 的 PAV 当非 PAV；**最小修复**：read_map/selector 严格要求 {0,1} 或 raise，补负例。
- **D-P3-03** — seqtk 分支分别对 R1/R2 用同 seed/N，未检查 mate record 数/header 顺序；截断/失配时配对错位不报错。**最小修复**：用统一 pair-synced Algorithm R 或先验证 reads 数/headers 对齐，并在 summary 记录。
- **D-P3-04** — “原生 counts” 是 Salmon NumReads EM expected（可分数），不是整数 raw counts；**最小修复**：改文档为 estimated counts/NumReads，说明 DE 工具需 rounding/offset，不作为 raw integer 直接比较。

## 8. 红队：程序不报错、技术正确但可能没答对科学问题的隐患

1. **Two-pass 的 TPM 分母漂移（RT-01/D-P1-02）**：每样本删不同等位、TPM 各自归一，列和检查仍≈1e6；不报错但跨样本比较的“表达”变化可能只是有效转录组组成差异。
2. **True LA0716 `is_pav` 无条件保留（RT-02/D-P1-01）**：AA 样本参考也含 LA-only 转录本；无坐标 PAV 被“安全保留”反而可能成为错配 reads 的陷阱；且 M82 PAV@BB 与 LA PAV 的处理不对称。
3. **Pass1→Pass2 循环（RT-03/D-P2-09）**：同一批 reads 的 segment 判定决定 Pass2 参考，误判后删掉另一亲本参考会使 allele 一致性“更好”；程序没有独立 genotype 真值。
4. **Wave-2 重复 GSM 的 QC 顺序（RT-04/D-P1-03）**：pilot 副本低 mapping 失败会连带丢弃合格 wave 副本；sample size/增益可不报错地偏小。
5. **study_dedup 的连通分量边界（RT-05/D-P2-07）**：任意一个 cross-listed GSM 会传递合并整个研究组；无 GSE 的每个 GSM 被当独立 study；N_eff/LOSO independence 可被元数据噪声虚增/压缩，却不报错。
6. **GOLD/SILVER/lcb90 的解释（RT-06/D-P2-08）**：阈值分数不是假设检验，未做多重检验/FDR；r_within_lcb90 不是经覆盖校准的 90% CI，却在名称/门禁上像统计保证；可能把不稳定关联标 GOLD。
7. **seqtk same-seed paired假设（RT-07/D-P3-03）**：mate records 数量/顺序不同或少一条不会被 seqtk/本脚本发现；Salmon 仍可运行并产出貌似正常的表达。
8. **GSE151451 sign agreement ≠ effect-size replication（RT-08）**：T18 结果是 sign concordance 66.38% 而 |r|≥0.3 replication 仅 0.385%；把 sign agreement 解读为“独立复现支持”会高估证据强度。当前只作外部列、未混池是正确的，但叙述需保持“方向一致≠可复现”的限定。

## 9. 结论与建议

- 立即修 P0-01 并把 line85/line3 分别处理；在 P0 关闭前不把 README/PROJECT_STATE 宣称为 preflight 通过。
- T20/T21 可以作为 **inbox / synthetic-only** 证据进入后续人工验收，但不能称 fully verified：T21 two-pass 需先修/限定 PAV selector 与 Pass2 TPM 可比性；T20 Wave-2 需修 overlap-before-QC 并补真实 Wave-2（或继续明确 synthetic-only）；T09b primary permutation p、T07b gVCF count、T01 V correction 应补 receipt 或降级报告。
- 建议在 `tasks/verified/` 写 T20/T21 之前，先按 `audit_claim_traceability.tsv` 逐条关掉 P0/P1 并重跑 `preflight_selfaudit.py --report` 与 clean-worktree pytest；验收数字必须写清 Git Bash PATH 前提。
- 本审计仅写 `tasks/inbox/T22_m1_repo_audit/`（及随后 git commit）；未改任何源码、测试、data、README、PROJECT_STATE、docs；未制定 M2 可比性阈值；未读 deliverables 私有/未发表内容。

## 10. 附件清单

- `audit_claim_traceability.tsv` — 34 行逐条追溯矩阵。
- `audit_defects.json` — 24 个分级缺陷 + 8 个红队隐患，含证据/影响/最小修复。
- `metrics.json` — 环境、pytest、claim traceability、manifest、linter、defect 计数、privacy 计数。
- `evidence/` — 原始输出与复跑脚本：`raw_preflight_repro*.txt`、`raw_clean_pytest*.txt/xml`、`raw_targeted_t*.txt`、`raw_preflight_reports.txt`、`raw_lint_retracted_*`、`raw_manifest_check.txt`、`raw_import_scan.txt`、`raw_bash_n.txt`、`raw_two_pass_probe.txt` 及对应 `.py` 证据脚本。
