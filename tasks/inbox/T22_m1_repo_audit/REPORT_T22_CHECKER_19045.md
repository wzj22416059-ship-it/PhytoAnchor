# 独立复核补充 · Windows 19045

以上为 0d6b2ad 的原始审计。以下为同一基准的第二次独立复核。两份结果按环境分列，不把重复检查相加为独立缺陷。原始统计对应前34行；矩阵追加25行带 [Checker 19045] 标记，两个 JSON 保留原字段并新增 independent_checker_19045 节。下文 P0 包括对未来合库独立性声明的条件性阻断。

**环境差异**。19044 环境已有273通过、11跳过的记录，19045 受限环境有4项 Shell 权限失败。原审计 §2.4 只适用于其检出，本次在另一工作目录确有未跟踪测试文件。两者均无法独立证明历史277通过。以下报告中的路径和统计限本次复核。

## T22 · M1 独立只读审计

**暂不签发 M1 完整复现回执。** 基准 0dc1d9d58b352ed8ccb94166bf410fefcbc9a585。P0 只阻断对应科学声明。没有验证真实 Wave-2 合库、私有材料或任何 M2 规则。

## 范围与可重放性

原目录无 Git 元数据写权限。在允许目录内以只读对象引用建立隔离仓，排除 deliverables、board、private，执行 git fetch && git checkout main && git pull --rebase origin main。原仓和远端基线一致。干净指版本控制检出，非全新操作系统。未运行未跟踪测试。脚本、文档、测试和数据无改动。

Windows 10 19045，Python 3.14.7。临时 pip target 锁版 numpy 2.5.5、pandas 3.1.2、scipy 1.18.1、scikit-learn 1.9.1、pytest 9.2.0。系统仍可见 matplotlib 3.11.2 和 Pillow 13.0.0。关闭第三方 pytest 插件自动加载、缓存和字节码。初次依赖未装完时 pytest 不可用，以下均为安装完成后的结果。

~~~text
python scripts/sandbox/qc/preflight_selfaudit.py --repro-commit 0dc1d9d --claimed "273 passed / 11 skipped"
{
  "check": "claim_reproducible",
  "commit": "0dc1d9d",
  "claimed": {
    "passed": 273,
    "skipped": 11
  },
  "actual": {
    "passed": 269,
    "skipped": 11
  },
  "ok": false,
  "reason": "claimed counts do not reproduce at this commit"
}
python -m pytest tests -q -rs --tb=short --junitxml=../results.xml
........................................................................ [ 25%]
.....................................................................F.. [ 50%]
........FFF......ss...............................................ssss.s [ 76%]
s..sss..............................................................     [100%]
4 failed, 269 passed, 11 skipped in 38.17s
~~~

临时 worktree 与同提交干净稀疏检出分别用 preflight 和直接 pytest 取证。前者只报告 passed/skipped，后者提供失败与跳过细目。首次默认 Windows Bash、无 Torch 得 251 passed / 12 skipped / 5 failed，含 test_nn_no_leakage.py:22 整模块缺 torch 和 Shell 语法测试失败。Git Bash 优先后定向 26 passed / 4 failed，补 torch 2.15.0+cpu 使17例恢复。以下四项均在 mkdir 阶段遇到 Permission denied，无法判断真实 Shell 终点。269 + 4 = 273 个非跳过项。原目录唯一未跟踪测试文件 test_il_pan_benchmark.py 有4个测试定义，能解释全绿环境下273至277的可能增量，不能解释本次四项失败，也不能据此证明本机277通过。

- failure · tests.test_il_pan.test_runner_quantifies_an_explicit_samplesheet_end_to_end — Git Bash mkdir permission denied
- failure · tests.test_il_pan.test_runner_subsample_reads_falls_back_to_algorithm_r_and_keeps_pairs_synced — Git Bash mkdir permission denied
- failure · tests.test_il_pan.test_runner_subsample_prefers_seqtk_and_passes_the_configured_seed — Git Bash mkdir permission denied
- failure · tests.test_il_pan.test_runner_two_pass_writes_two_pass_counts_and_tpm — Git Bash mkdir permission denied
- skipped · tests.test_methods_v2.TestGroupBLogScale.test_b_group_fits_on_log_scale[pxn_nopair] — pxn_nopair is unavailable by construction
- skipped · tests.test_methods_v2.TestGroupBLogScale.test_b_group_fits_on_log_scale[pxn_paired] — pxn_paired is unavailable by construction
- skipped · tests.test_no_leakage.TestFlagHonesty.test_batch_methods_really_use_the_batch[pxn_nopair] — pxn_nopair does not claim requires_test_batch
- skipped · tests.test_no_leakage.TestFlagHonesty.test_batch_methods_really_use_the_batch[pxn_paired] — pxn_paired does not claim requires_test_batch
- skipped · tests.test_no_leakage.TestFlagHonesty.test_batch_methods_really_use_the_batch[qn_target] — qn_target does not claim requires_test_batch
- skipped · tests.test_no_leakage.TestFlagHonesty.test_batch_methods_really_use_the_batch[ruvg_seg] — ruvg_seg does not claim requires_test_batch
- skipped · tests.test_no_leakage.TestFlagHonesty.test_pairing_methods_refuse_zero_overlap[combat_addon] — combat_addon does not claim requires_pairing
- skipped · tests.test_no_leakage.TestFlagHonesty.test_pairing_methods_refuse_zero_overlap[fsqn] — fsqn does not claim requires_pairing
- skipped · tests.test_no_leakage.TestFlagHonesty.test_pairing_methods_refuse_zero_overlap[qn_target] — qn_target does not claim requires_pairing
- skipped · tests.test_no_leakage.TestFlagHonesty.test_pairing_methods_refuse_zero_overlap[ruvg_seg] — ruvg_seg does not claim requires_pairing
- skipped · tests.test_no_leakage.TestFlagHonesty.test_pairing_methods_refuse_zero_overlap[tdm] — tdm does not claim requires_pairing

## 缺陷、证据与最小修复

**T22-01 P0-Blocker** · build_wave2_manifest.py:72 / merge_wave2_and_run_cards.py:295–334。Wave-2 有40个已解析 GSM 属外部验证研究。合库仅查样本和映射率，未见研究排除。阻断未来独立验证声明，尚无真实合库泄漏证据。 建议入池前查全部研究归属，隔离 GSE151451 及共享样本。用不同 GSM 同一研究作反例，导出排除账。

**T22-02 P0-Blocker** · PROJECT_STATE.md:85 vs 88。旧候选仍被正面列出，与后续序列排除冲突。阻断文稿引用。 建议原行注明已撤回，链接T19，保留历史。

**T22-03 P1-High** · T21报告:17,109–112 / parse_il_pan_quant.py:745–803。LA PAV 绕过状态判断，M82 PAV 无同源也可能被删。可能将选参考造成的零计数当作生物缺失。 建议分别列出坐标、保留原因和被裁剪标记，补齐双方带坐标/无坐标回归例。

**T22-04 P1-High** · README.md:7–8 / PROJECT_STATE.md:84。“无偏”“消除”缺乏证据。四份单研究Heinz的非显著差异无法证明等效。 建议收窄为降低或诊断风险，报告分组样本量和不确定性。

**T22-05 P1-High** · preflight_selfaudit.py:121–138 / tests/test_il_pan.py。临时检出未复现273通过。解析仅抓通过与跳过，不核失败、错误及退出码。 建议记录退出码和JUnit，失败显式拦截，在支持Git Bash的可写环境重跑。

**T22-06 P1-High** · requirements.txt / HANDOFF_ENV_SETUP.md:62–75,117–121。3.12.10和3.11口径不一。仅五项锁版不能覆盖绘图、下载和全部测试。 建议区分核心、测试、绘图、神经网络、外部命令，固定解释器与CI。

**T22-07 P1-High** · merge_wave2_and_run_cards.py:53–63,304–334。重复表头可能被pandas自动改名，QC重复取首条，跨波差异仅警告且优先pilot。调换行序可能改变纳入集合。 建议读原表头，比较重复记录，冲突暂停并写明分母。

**T22-08 P2-Medium** · study_dedup.py:10–18,77–94。研究连通分量随请求样本变化，桥接样本移除可拆分研究，未标注关联也无法识别。 建议在完整可用元数据冻结映射，删桥复核，保留版本指纹。

**T22-09 P2-Medium** · evidence_cards.py:141–159,191–205,358–369。下界基于估计量近似，经历筛选不能解释为候选为真的概率。没有有效删一时也可能显示稳定。 建议同时展示有效删一数、支持和估计方式，无有效删一记不可判，测试空集。

**T22-10 P2-Medium** · T18 replication CSV:8 / README.md:6。方向一致与严格复现分母不同于冻结边集。组均值领先不保证每个方法领先。 建议列原始、共享、可测、复现分母，组均值与单方法分开。

**T22-11 P2-Medium** · PROJECT_STATE.md:3,90 / tasks/verified。T20仍为派发，T21未列，两者缺验收回执。 建议修复前保留待验收，附基准提交和失败明细。

**T22-12 P2-Medium** · git grep / .gitignore。硬编码路径及本地路径回执存在。deliverables 未忽略且已有9个跟踪条目，仅统计路径。 建议输出相对路径，对交付目录默认忽略加白名单，单独审查历史。

**T22-13 P2-Medium** · README.md:5 / PROJECT_STATE.md:69 / lint_retracted_claims.py。175缺纳入表。旧数字虽在撤回语境仍触发规则，T13数字注册表不覆盖后期工作。 建议绑定版本化数字出处和文献清单，撤回历史与现行事实分开。

**T22-14 P3-Low** · scripts/sandbox/il_pan/README.md:10,44 / README.md:7。两份说明均缺T21主要参数、分组和输出。 建议增加最短可运行例、更正非1:1均为PAV的旧说明。

## 结论复算及归档建议

audit_claim_traceability.tsv 每行以该项声明为验证单位。VERIFIED 限表中列明的检验层级。PARTIAL 表示只复算部分或仅有摘要。BROKEN 表示存在反例或缺少强制隔离。MISSING_RECEIPT 指未归档。参数 YES 指复算所需参数可得。未用报告间相互引用代替重跑。

- T01 按非 EXCLUDE 计，三张 clean 表仍含被排除行。T07b 的两种抽样差异仅有一个 SRR，另六库给出的是质控范围。
- T09b 从公开 R2 矩阵和标签重建 n=14、7 研究。对 84 对跨研究距离，小距离视作同品种，平局给半分，得 812/864。固定研究大小与品种重数，穷举 630 种分派，12 种不低于观察值。该检验条件于固定面板及研究标签可交换，不能将配对视为84个独立重复。
- T14 在两个深度重算全部无序对，番茄 8 样本的 28 对含研究内配对，故“跨研究”未严格限定。玉米 4 样本仅6对。T16 只从摘要统计量重算尾概率。
- T18 与 T19 的 896 行折结果仅研究名称列42处不同。n=76、17个可评折，200特征时A组均值0.823529，B组0.741831；2000特征时B组的combat_addon单方法0.848。组均值结论不能写成所有方法领先。w50 方向一致占可测边66.379%，严格复现率0.385%。

## T20 逐项核验

b7f05ae 为功能提交，0ffbed1 为调度提交。query_coexpr_card.py:30 和合库入口默认 shrunk，另支持 raw 与 lcb90。evidence_cards.py:122–205 与已提交两张卡表一致。独立用 r × sqrt(N_eff/(N_eff+5))，以及 W=有效样本数−3×有效研究数，tanh(max(0, |atanh(r)|−1.2815515655×sqrt(1/W+tau²/N_eff))) 检查300行。最大绝对误差分别为0及1.11e−16。下界取幅度，不能从它恢复符号。

有效且删一稳定是常规分级前提。有效研究至少5为BRONZE；N_eff至少5且绝对相关至少0.35为SILVER；N_eff至少10、绝对相关至少0.40、下界至少0.25为GOLD；冲突最后覆盖。表内117 GOLD、77 SILVER、30 BRONZE、76 LOW_SUPPORT，无冲突实例，未用真实卡验证冲突覆盖。高亮表40行。预检守卫和 tests/test_evidence_cards.py:225–241 检查文本，非全局标识符约束。

GSE151451 原矩阵523列，按总量至少50000复算507列。evidence_cards.py:228–258 独立算列，不直接拼接。Wave-2 的40个同研究条目中有4个不同品系名与保留列名逐字相同，品系名不足以证明是同一文库。tests/test_wave2_merge.py:163 起仅验证合成合并，不能证明独立。建议先标 T20 为功能部分通过，独立验证未验收。

|清单|不含表头行|全 GSM|空 accession|有效行|有效 GSM|唯一有效 SRR|
|---|---:|---:|---:|---:|---:|---:|
|Wave-2|616|417|8|608|409|608|
|Pilot|360|284|12|348|272|348|

有效按 SRR 后接数字。Wave-2 分组34、265、110，summary 与 CSV 一致。全量和有效 GSM 对 pilot 交集均0，和260库 QC 交集亦0。669为未扣任何后续淘汰的上限。重复表头探针将两个同名列读成 GSM1 与 GSM1.1，后续 duplicated 检测不到原始冲突。

## T21 逐项核验

build_dual_parent_pantranscriptome.py:350–385 默认给 LA 独有项空坐标，M82 侧可带坐标。--homolog-links 接入 ORTHO_1TO1、HOMOLOG_LINKED、TRUE_PAV 和 homology_tier。组内 counts 求和与等位可解析性分开。脚本支持 --subsample-reads、--subsample-seed、--two-pass、two-pass-crop。正式说明应列 il_unified_gene_counts.tsv、M82 和可选 Sly 索引版、two_pass/ 下 counts 与 TPM。语法通过不证明真实定量正确。

合成探针对同一坐标放双亲各一条普通与一条 is_pav=1 记录，分别覆盖 AA、AB、BB 和无段。parse_il_pan_quant.py:790附近先保留所有 LA PAV，再对其余项按最大重叠决定。

|区间|M82普通|M82 PAV|LA普通|LA PAV|
|---|---|---|---|---|
|AA|留|留|删|留|
|AB|留|留|留|留|
|BB|删|删|留|留|
|无段或无坐标|留|留|留|留|

带坐标LA PAV是接口反例，不是默认构建器输出。无 LA 同源的有坐标 M82 PAV 在 BB 同样被删除。不能把后续设计的行为追认到本提交。第一轮表达信息用于推断区间，第二轮再依此裁剪，弱表达与缺注释可能被反复强化。必须区分参考排除、零支持和真实缺失。

## 工具与公开卫生

- Git Bash 对 IL runner 和 scripts/cloud/ 下3个 .sh 执行 bash -n，四项退出码均0。扫描 scripts 中80个 Python 文件的静态 import 和9个 Shell 文件。requirements.txt 存在，无 environment.yml、pyproject.toml。requests、matplotlib、Pillow 未锁，Torch 可选但影响测试数量。另需分流程核验 Bash、WSL、Git、Rscript、AWS CLI、SRA Toolkit、fastp、seqtk、Salmon、minimap2、samtools、bcftools、tabix、pigz、GNU parallel 等。metrics.json 的 cmds 是文本候选，含注释与可选分支，未实际执行这些外部分析。
- 对0dc1d9d公开跟踪文本执行 git grep -I，排除受限目录，不读私有内容。大小写敏感路径命中26文件，含路径记载与可执行脚本。严格四段私网 IPv4 未命中。凭据模式唯一文件命中是 run_T02_extract_tomato_meta.py:230 从环境取值，未确认明文密钥。未检查二进制或历史对象，匹配不能替代完整泄密审查。仅记录命中文件名。
- lint_retracted_claims.py 仅支持 --kit，四个单文件目录均缺固定稿名。用四份原文分别作为临时稿，搭配已提交 T13 注册表再跑。README、PROJECT_STATE、T20、T21 顺序退出码均1，共4、119、129、16条提示，撤回命中0、3、0、0，DOI问题均0。状态页69行三条在撤回语境，不能机械定为新错误。--report 同顺序为未通过、未通过、通过、通过。README L6缺机器可读分母，状态页 L53/69/74/77/79/86/88 缺折数提示或中文未识别，L3及85触发撤回检查，L3语义为否定。
- 数字核对详见矩阵及 metrics 的 numbers 行索引与 lint_unregistered_candidates。T13 未登记不等于错误。README L5 的175缺确切纳入表，L6见T09b、T14及T18。状态页L3历史测试、L70原始对照、L84历史单测、L88内部结果、L89全部本地量无法从本次公开证据直接复现，L90预计量不能当作已完成。旧任务范围外的行仅筛查，未逐个重跑。未找到独立 FROZEN_FACTS 文件，以已提交的撤回规则校验。

本报告门禁只检查文本，不抵消上述失败。所有修复均为建议。
