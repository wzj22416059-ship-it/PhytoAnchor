import csv
import json
import re
import subprocess
from collections import Counter
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent
REPO = AUDIT.parents[2]
BASE = "0dc1d9d58b352ed8ccb94166bf410fefcbc9a585"

rows = []


def add(task, claim, source, inputs, script, params, output, stat, status, notes):
    rows.append(dict(task_id=task, claim_summary=claim, source_doc_line=source,
                     input_files_exist=inputs, script_path=script,
                     exact_params_recorded=params, output_file_exists=output,
                     stat_test_verified=stat, status=status, notes=notes))


# ---- T01 -----------------------------------------------------------------
add("T01", "三物种去污：番茄 3261→3206（EXCLUDE 55）；玉米 7589→6789（800）；水稻 11730→9803（1927）",
    "PROJECT_STATE.md:32-34", "YES", "scripts/verify/run_T01_clean_audit.py", "YES", "YES", "N/A", "VERIFIED",
    "复算 data/canonical/{tomato,maize,rice}_samples_clean.csv：番茄 PASS3156+WARN50=3206, EXCLUDE55；玉米 6576+213=6789, EXCLUDE800；水稻 9626+177=9803, EXCLUDE1927。数字一致。")
add("T01", "p1_manifest_300（291 样本）检出 8 条污染（2 scRNA、2 smRNASeq、4 条 Phyllachora maydis）",
    "PROJECT_STATE.md:35", "YES", "scripts/verify/run_T01_clean_audit.py", "YES", "YES", "N/A", "VERIFIED",
    "data/canonical/p1_manifest_300_qc.csv：291 行，qc_status EXCLUDE=8；GSM4774630/4774629 GSE157759、GSM381716/381738 GSE15286、GSM8966455/6458/6459/6460 GSE296174。")
add("T01", "tissue_v2：fruit 0→549；other/unknown 677→47；多组织桥接研究 16→20",
    "PROJECT_STATE.md:36", "YES", "scripts/verify/run_T01_clean_audit.py", "YES", "YES", "N/A", "PARTIAL",
    "当前 canonical 非 EXCLUDE：fruit=549、other/unknown=47 可复核；但按脚本自己的定义（多组织=非 EXCLUDE 且 tissue_v2!=other/unknown，>=2 类）当前 canonical 得 21 个研究而非 20（含 callus/cell；若排 callus 则 20，若排 other/unknown 则 20）。基线 16 无法从旧正则重建。需重算并统一定义。")
add("T01", "53 个原始强标签 0 未映射；修正后纯自然野生型品种×研究 Cramér's V=0.847（原 0.822）",
    "PROJECT_STATE.md:37", "YES", "scripts/verify/run_T01_clean_audit.py; scripts/sandbox/manuscript_tables/build_paper_tables.py",
    "PARTIAL", "YES", "N/A", "PARTIAL",
    "label_map 有 53 行；0.847 只在 T13 Table1/REPORT_T13/number_registry 有回执（T13 报告称 scipy 全列联表复核）。T01 脚本仍用只求 observed cells 的旧算法并打印 0.822（run_T01_clean_audit.py:526-527,622）；T01 报告仍有 0.822，未回写修正。")
add("T01", "T01 已 DONE / VERIFIED（政策状态与归档）",
    "PROJECT_STATE.md:49,63", "YES", "scripts/verify/run_T01_clean_audit.py", "YES", "NO", "N/A", "MISSING_RECEIPT",
    "有 reports/T01_cleaning_and_tomato_audit_report.md 与 canonical 输出，但 tasks/verified/ 无 T01* 验收单；状态账本称 DONE，缺正式归档 receipt。")

# ---- T07b ----------------------------------------------------------------
add("T07b", "head 5M vs seqtk 5M 消融：Pearson 0.977、11.3% 转录本 >2×、p95 |log2FC|=3.549（≈11.7×）",
    "PROJECT_STATE.md:70", "YES", "scripts/sandbox/wsl_minipilot/head_vs_seqtk_ablation.sh",
    "PARTIAL", "YES", "N/A", "VERIFIED",
    "tasks/inbox/T07b_minipilot/head_vs_seqtk_ablation.csv 只有 1 行：SRR1706546, 19,864 transcripts, Pearson 0.977, Spearman 0.94747, frac>2x 0.11307, p95 3.54943；2^3.54943=11.70。报告 line 62-66 记 5M/同索引；CSV 无 seed/工具版本。")
add("T07b", "6 个真实样本叶绿体占比 0.05%–2.38%，全部 polyA_likely",
    "PROJECT_STATE.md:70", "YES", "scripts/sandbox/wsl_minipilot/01_run_sample_worker.patched.sh; scripts/sandbox/wsl_minipilot/analyze_t09.py",
    "YES", "YES", "N/A", "VERIFIED",
    "tasks/inbox/T07b_minipilot/real_qc_fingerprints.csv 6 行：chloroplast_read_frac 最小 0.000495、最大 0.023793（0.0495%–2.3793%），6/6 inferred_protocol_task1=polyA_likely。")
add("T07b", "真实 gVCF：单样本 916 万条 hom-ref vs 1.65 万条变异",
    "tasks/verified/T07b_minipilot_verified.md:19; tasks/inbox/T07b_minipilot/REPORT_T07b_REAL_FASTQ.md:19,119",
    "NO", "NONE_FOUND", "NO", "NO", "NO", "MISSING_RECEIPT",
    "数字仅在报告/验收叙述出现；仓库无 gVCF 汇总表、计数原始输出或可重跑脚本（仅有 ablation 脚本，不能重建该计数）；无 BCF/VCF 大文件（合理不提交）但至少应有 count receipt。")

# ---- T09b ----------------------------------------------------------------
add("T09b", "14 个洁净样本（7 研究）：跨研究同品种配对 AUROC=0.9398（U=812/864）；中位 IBS 0.00077 vs 0.0293（≈38×）；1-NN 8/12（66.7%）",
    "PROJECT_STATE.md:74", "YES", "scripts/sandbox/wsl_minipilot/t09b_forensic_ablation.py",
    "YES", "YES", "YES", "VERIFIED",
    "由 T09b t09b_r2_ibs_distance.csv + real_16_qc_fingerprints.csv 复算：salmon_percent_mapped>10 得 14 样本/7 研究；同品种跨研究 12 对、异品种 72 对；U=812/864=0.939815；同品种跨研究均值0.003929、中位0.000774；异品种中位0.029336，比值37.9×。1-NN CSV 过滤后 8/12 正确。描述性双侧 MW p≈1.23e-6 只作描述。")
add("T09b", "研究级精确置换单侧 p=0.01905（12/630）作为正式主显著性",
    "PROJECT_STATE.md:74; tasks/verified/T09b_forensic_snp_verified.md:4", "NO", "NONE_FOUND", "PARTIAL", "NO", "NO", "MISSING_RECEIPT",
    "0.01905 与 12/630 只出现在验收单/PROJECT_STATE 叙述。仓库无 630 次研究级置换的脚本、标签抽取表或逐次结果文件；可验证 12/630=0.0190476，但不能重建抽样方案、零分布或边界。正式显著性暂不可复现，应标 report-only 直至补脚本/结果。")

# ---- T14 -----------------------------------------------------------------
add("T14", "GSE65242 中性面板纠偏：IBS=0.02049、WARN_BORDERLINE；自建面板 0.41094 是 20.1× 膨胀",
    "PROJECT_STATE.md:79", "YES", "scripts/sandbox/h2_eval/gse65242_forensic.py", "YES", "YES", "N/A", "VERIFIED",
    "tasks/inbox/T14_cross_study_and_maize/gse65242_forensic_summary.json：ibs_cohort_panel_NEUTRAL=0.02049、ibs_own_panel_BIASED=0.41094、panel_inflation_factor=20.1、guard_verdict=WARN_borderline。")
add("T14", "无参 k-mer 跨研究证伪 AUROC 0.495–0.526；玉米演示 AUROC 0.75 (p=0.267)；LOCO 4/4 品种 AUROC 1.00/1.00/0.80/0.75",
    "PROJECT_STATE.md:79", "YES", "scripts/sandbox/rna_snp/run_cross_study_kmer_tier2.py; scripts/sandbox/rna_snp/run_maize_kmer_tier2.py; scripts/sandbox/rna_snp/loco_panel_control.py",
    "YES", "YES", "reported_in_JSON", "VERIFIED",
    "cross_study_kmer_tier2_summary.json: auroc 0.4948 (300k), 0.526 (1M); maize_kmer_tier2_summary.json: auroc 0.75, p=0.266667; loco_panel_control.json: AilsaCraig1.0, M821.0, Moneymaker0.8021, MicroTom0.75。p 值从 JSON 复核，未重跑检验。")

# ---- T16 -----------------------------------------------------------------
add("T16", "AWS 260/272 PASS (95.6%)，平均 541 s/样本",
    "PROJECT_STATE.md:82,84", "YES", "scripts/sandbox/viz/t16_aws260_audit.py", "YES", "YES", "N/A", "VERIFIED",
    "aws260_audit_summary.json completion: queued 272, pass 260, missing 12, completion_rate .9559; scaling.wall_seconds.all.mean=540.6s（四舍五入 541）。")
add("T16", "栽培种 polyA 间无 Heinz 1706 参考偏倚 p=0.80；低比对尾为 rRNA-depleted",
    "PROJECT_STATE.md:84", "YES", "scripts/sandbox/viz/t16_aws260_audit.py", "YES", "YES", "reported_in_JSON", "VERIFIED",
    "summary.reference_bias.within_protocol.polyA_likely.kruskal_wallis p=0.79709（n=185），非全 260；全 260 的 Kruskal p=0.000677 显著，结论只在 polyA 限定内。protocol counts: polyA_likely185 / rRNA_depleted_likely75。")
add("T16", "Fig6 严格 180 mm 宽、最小字号 7.0 pt",
    "tasks/verified/T16_il_pan_and_260_audit_verified.md:8", "YES", "scripts/sandbox/viz/t16_make_fig6.py", "YES", "YES", "N/A", "VERIFIED",
    "width_check_fig6.json：native width 180.02mm, smallest_font_pt_at_journal_width=7.0, journal_width_mm=180.0, meets_font_floor=true。")

# ---- T18 -----------------------------------------------------------------
add("T18", "GSE151451 507 个 ≥50k 样本、K=23,878 边；方向一致率 66.38%，|r|≥0.3 复现率 0.385%",
    "PROJECT_STATE.md:86", "YES", "scripts/sandbox/coexpr/run_t18_audit.py", "YES", "YES", "reported_in_JSON", "VERIFIED",
    "gse151451_replication_summary.json: samples_total523, samples_ge50k507; matched_k_three_axis_eval.csv M4b_w50_fix K=23878: sign_concordance_rate .66379, replication_rate .00385。只作为外部复现列。")
add("T18", "M3 零方差 NaN 修复：44 研究零方差中位 13.22%；ASAT 回收 0.9576→0.9774、类胡萝卜素 0.6407→0.6426",
    "tasks/verified/T18_audit_fix_and_replication_verified.md:7", "YES", "scripts/sandbox/coexpr/run_t18_audit.py", "YES", "YES", "reported_in_JSON", "VERIFIED",
    "t18_audit_summary.json zero_variance_stats.n_studies_ge4=44, median=.1322, mean=.1309；t18 报告/CSV 有 legacy→fix 值。仅复核 JSON 字段存在与数值，未重跑完整流程。")
add("T18", "17 折零泄露 tissue_v2 LOSO：A 组单样本 BA 0.8235 / Macro-F1 0.7607，B 组 BA 0.7418–0.7908",
    "PROJECT_STATE.md:86", "YES", "scripts/sandbox/coexpr/run_t18_audit.py", "YES", "YES", "reported_in_JSON", "VERIFIED",
    "real260_tissue_v2_loso_noleak_summary.json: n_multi_tissue_studies=17, n_samples=76, fruit42；feature size 200: A BA .8235 F1 .7607; B BA .7418–.7908。")

# ---- T19 -----------------------------------------------------------------
add("T19", "35 个多 GSE GSM → 64 个 canonical studies；10 次行乱序下映射、研究数、分区 100% 不变",
    "PROJECT_STATE.md:88", "YES", "scripts/sandbox/coexpr/study_dedup.py; scripts/sandbox/coexpr/verify_t19_scores.py", "YES", "YES", "N/A", "VERIFIED",
    "multi_gse_audit_260.csv 35 行/35 unique GSM；canonical_study_map_260.csv 260 行、canonical_study nunique=64；study_dedup_shuffle_invariance.json 10/10 identical_mapping/partition/all_mapping_equal。")
add("T19", "结构化证据卡字段：r_global/r_within/leaf/fruit/N_eff/tau2/I2/Simpson/drop-1/delta_r 等",
    "PROJECT_STATE.md:88", "YES", "scripts/sandbox/coexpr/evidence_cards.py", "YES", "YES", "N/A", "VERIFIED",
    "T19 lcye_psy1_rin_evidence_cards.csv=150 行×30 列（LCYE/PSY1/RIN 各 50），asat_evidence_cards.csv=200 行×30 列（含 ASAT2/3/4 与旧候选 Solyc12g006820 各 50）；列含全部声明字段；实质统计校核见 T20/T18 receipt。")
add("T19", "SlASAT1 (Solyc12g006330) 缺失于 ITAG4.0 CDS；Solyc12g006820 0/419 8-mer，不是 SlASAT1",
    "PROJECT_STATE.md:88; tasks/verified/T19_evidence_cards_verified.md:9", "PARTIAL", "NONE_FOUND", "PARTIAL", "YES", "N/A", "PARTIAL",
    "T19 slasat1_sequence_verification.json 含参考序列、SHA256、34,075 CDS 搜索字段、0/419 与结论；但仓库无生成该 JSON 的脚本，且 ITAG4.0_cds.fasta 不在 tracked data/reference（仅有 GO GMT）。可读回执存在，解析/搜索链不可一键重跑。")
add("T19", "TrackA M82_T2T×LA0716_T2T 自动找回 SlASAT1/SpASAT1 OG17837，419/419",
    "PROJECT_STATE.md:88-89", "PARTIAL", "NOT_AUDITED_PRIVATE_DATA", "PARTIAL", "PARTIAL", "N/A", "PARTIAL",
    "该数值来自本地未推公库 deliverables（MGI30/TrackA）而非 T19 inbox 输出；按 T22 边界不读取私有/未发表数据。public tracked deliverables/20261216_trackA_real_il_pan 仅 9 个文件存在，本审计未核 OG17837。")

# ---- T20 -----------------------------------------------------------------
add("T20", "T20 全套 pytest 264 passed / 11 skipped（b7f05ae）",
    "tasks/inbox/T20_evidence_cards_v2/REPORT_T20_EVIDENCE_CARDS_V2.md:7; PROJECT_STATE.md:90", "YES", "tests/ (pytest)",
    "YES", "YES", "N/A", "VERIFIED",
    "在 b7f05ae 干净 worktree 以 Git Bash 先于系统 bash 于 PATH 运行：264 passed,11 skipped；T20 定向 tests/test_wave2_merge.py+tests/test_evidence_cards.py 在 0dc1d9d 为 23 passed。默认 PATH 见 D-P1-06（整体 5 个 T21 runner 测试失败）。")
add("T20", "支持感知排序：r_within_shrunk（默认k=5）、r_within_lcb90、GOLD/SILVER/BRONZE/LOW_SUPPORT/CONFLICT 五级；PSY1 旧 #1 降到第12 SILVER，新前三 GOLD，tier 计数 117/77/30/76/0",
    "tasks/inbox/T20_evidence_cards_v2/REPORT_T20_EVIDENCE_CARDS_V2.md:14-15,55", "YES", "scripts/sandbox/coexpr/evidence_cards.py; scripts/sandbox/coexpr/query_coexpr_card.py",
    "YES", "YES", "N/A", "VERIFIED",
    "复算输出 CSV：lcye_psy1_rin 150 行 + asat234 150 行 = 300；PSY1 第12行 Solyc11g028165 r_within=-0.974254, N_eff=5.0, SILVER；前三与报告一致；tier counts 与报告一致。代码 thresholds 见 evidence_cards.py:122-158,180-205；默认 rank_by=shrunk、k=5.0 见 query_coexpr_card.py:30-34。k=3,5,10 的敏感性仅报告内表，无单独机器可读输出。")
add("T20", "GO 注释 + GSE151451 外部复现列；PI 高亮 40 行（30 GOLD/SILVER+sign_agree + 10 CONFLICT）；GSE151451 绝不混池",
    "tasks/inbox/T20_evidence_cards_v2/REPORT_T20_EVIDENCE_CARDS_V2.md:16-17,98-101", "YES", "scripts/sandbox/coexpr/evidence_cards.py; scripts/sandbox/coexpr/merge_wave2_and_run_cards.py",
    "YES", "YES", "N/A", "VERIFIED",
    "pi_gold_highlights_v2.csv shape(40,28): GOLD_SILVER_REPLICATED 30, CONFLICT_CROSS_ORGAN 10；CSV 有 go_*/r_gse151451_pericarp/sign_agree。load_evidence_engine 以 TPM 建 mat，GSE151451 只在 load_gse151451_ranked 单独加载，未拼接（evidence_cards.py:808-837）。")
add("T20", "Wave-2 一键合库：同轴检查、mapping>=10 QC、重叠 GSM pilot 优先去重、跨波次 canonical study；合成双波次端到端",
    "tasks/inbox/T20_evidence_cards_v2/REPORT_T20_EVIDENCE_CARDS_V2.md:18,124-131", "PARTIAL", "scripts/sandbox/coexpr/merge_wave2_and_run_cards.py; tests/test_wave2_merge.py",
    "YES", "PARTIAL", "N/A", "PARTIAL",
    "合成测试通过（23 passed），但真实 Wave-2 TPM/QC 不在仓，不能验收真实合并结果；且 overlap 在 QC 门禁前确定：pilot 重叠样本若失败会连带丢弃 wave2 合格副本（merge lines 319-340；D-P1-03）。")
add("T20", "Solyc12g006820 防复燃 retraction guard 接入 preflight，报告检查通过且撤销声明可表达",
    "tasks/inbox/T20_evidence_cards_v2/REPORT_T20_EVIDENCE_CARDS_V2.md:19", "YES", "scripts/sandbox/qc/preflight_selfaudit.py", "YES", "YES", "N/A", "PARTIAL",
    "check_retraction_guard 实现与单测存在，T20/T21 报告扫描 0 problems；但 PROJECT_STATE:85 仍有未加否定语义的旧候选 claim，官方扫描 retraction_guard_ok=false；PROJECT_STATE:3 的“非 `SlASAT1`”反向因反引号不被 regex 接受（D-P0-01、D-P2-04）。")
add("T20", "T20 已归档 verified / PROJECT_STATE 状态更新",
    "PROJECT_STATE.md:90", "YES", "N/A", "N/A", "NO", "N/A", "MISSING_RECEIPT",
    "提交 b7f05ae/0ffbed1 存在，报告和产物在 tasks/inbox/T20_*/；但 tasks/verified/T20* 不存在，PROJECT_STATE:90 仍写 DISPATCHED、输出仅指 outbox。尚未归档验收。")

# ---- T21 -----------------------------------------------------------------
add("T21", "0dc1d9d 全库 pytest 273 passed / 11 skipped；T21 定向 test_il_pan 30 passed；preflight --report 0 problems",
    "tasks/inbox/T21_il_pan_v2/REPORT_T21_IL_PAN_V2.md:6", "YES", "tests/ (pytest); scripts/sandbox/qc/preflight_selfaudit.py",
    "YES", "YES", "N/A", "VERIFIED",
    "Git Bash 5.3.15(2) 置于 PATH 前：干净 worktree 273 passed/11 skipped（20s 级）；tests/test_il_pan.py 30 passed；preflight --report REPORT_T21 0 problems。默认 PATH 下 5 个 runner 测试失败、268/11，见 D-P1-06。")
add("T21", "三层同源归组（ORTHO_1TO1/HOMOLOG_LINKED/TRUE_PAV）+ homolog-linked reads 按 OG 求和、不进入断点 + 原生 counts 三视图",
    "tasks/inbox/T21_il_pan_v2/REPORT_T21_IL_PAN_V2.md:13-15", "YES", "scripts/sandbox/il_pan/build_dual_parent_pantranscriptome.py; scripts/sandbox/il_pan/parse_il_pan_quant.py",
    "YES", "YES", "N/A", "VERIFIED",
    "代码与 tests/test_il_pan.py::test_homolog_links_three_tier_grouping / test_homolog_linked_reads_are_summed_and_do_not_contaminate_breakpoints / test_native_unified_gene_counts_and_indexed_views 均通过；证据仅合成玩具夹具（报告 line7 明说无真实 IL12-2 数据），未验证真实生物样本。")
add("T21", "均匀抽稀 --subsample-reads/--subsample-seed：seqtk 优先，缺 seqtk 时 Python Algorithm R；双端共用同一被选记录索引、不使用 head",
    "tasks/inbox/T21_il_pan_v2/REPORT_T21_IL_PAN_V2.md:16", "YES", "scripts/sandbox/il_pan/run_il_pan_salmon.sh; scripts/sandbox/il_pan/parse_il_pan_quant.py",
    "YES", "YES", "N/A", "VERIFIED",
    "runner lines 164-205；测试 test_algorithm_r_subsampling_is_uniform_and_pair_synced / runner_subsample_* 通过；Python fallback 保存 selected_indices 并同步配对。seqtk 路径同 seed 同 N 的隐含假设见 D-P3-03。")
add("T21", "two-pass 原生支持：Pass1 AA/AB/BB→逐样本裁剪参考（AA只留M82、BB只留LA含true PAV、AB双方）；Pass2 写出 counts/TPM",
    "tasks/inbox/T21_il_pan_v2/REPORT_T21_IL_PAN_V2.md:17,104-114", "YES", "scripts/sandbox/il_pan/run_il_pan_salmon.sh; scripts/sandbox/il_pan/parse_il_pan_quant.py",
    "YES", "YES", "N/A", "PARTIAL",
    "runner/parse 代码与合成测试能做 Pass2 并产出；但 selector 先无条件保留所有 parent=LA0716 的 is_pav（parse lines790-792），AA/AB 也保留；有M82区间的 M82 is_pav 在BB被排除（probe evidence/raw_two_pass_probe.txt）。报告标题句 AA只留M82 不成立于 true LA PAV。另有逐样本 TPM 分母漂移（D-P1-02）和 Pass1 循环性（D-P2-09）。")
add("T21", "真实 IL12-2 12 库未重跑（仓库没有真实数据，全部 T21 测试为合成夹具）",
    "tasks/inbox/T21_il_pan_v2/REPORT_T21_IL_PAN_V2.md:7", "NO", "N/A", "N/A", "NO", "N/A", "PARTIAL",
    "报告主动声明限制，不构成虚假声明；但当前只能证明 synthetic code path，不能声称真实渐渗系定量有效，也尚无真实 Pass2 counts/TPM 产物。后续写 verified 应限定为 synthetic-only 或等真实 IL12-2 receipt。")
add("T21", "T21 已归档 verified / PROJECT_STATE 更新",
    "PROJECT_STATE.md has no T21 row; tasks/inbox/T21_il_pan_v2/REPORT_T21_IL_PAN_V2.md:6", "YES", "N/A", "N/A", "NO", "N/A", "MISSING_RECEIPT",
    "git grep 全库除本审计外无 T21 verified receipt；PROJECT_STATE.md 最后更新 2026-16 16:15（line3），无 T21 行；tasks/verified/T21* 不存在。仅有 inbox 报告和提交 0dc1d9d。")

# Write traceability TSV
fields = ["task_id", "claim_summary", "source_doc_line", "input_files_exist", "script_path",
          "exact_params_recorded", "output_file_exists", "stat_test_verified", "status", "notes"]
with (AUDIT / "audit_claim_traceability.tsv").open("w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_MINIMAL)
    writer.writeheader()
    writer.writerows(rows)

# ---- Defects -------------------------------------------------------------
defect_specs = [
    # id, severity, area, title, evidence, impact, fix
    ("D-P0-01", "P0-Blocker", "state-ledger/retraction", "PROJECT_STATE 仍将已撤销的 Solyc12g006820 写成 SlASAT1 邻域候选，官方 preflight 报 retraction guard 失败",
     "PROJECT_STATE.md:85 的 T17 行写“`SlASAT1` 邻域候选 `Solyc12g006820` + ...”；同文件 line3/T19 已说它不是 SlASAT1。evidence/raw_preflight_reports.txt：PROJECT_STATE ok=false, retraction_guard_ok=false，line85 与 line3 两项。",
     "单一真相源会继续向新 Agent 传播已撤销靶点，T20/T21 不能以当前状态接受 verified；T19 的撤回并未回写 T17 行。",
     "只改文档：把 T17 行的候选改为“已撤销候选（T19 序列核验 0/419，8-mer，非 SlASAT1）”，或删除该候选并指向 T19；修后重跑 preflight --report PROJECT_STATE.md；验收前保留失败日志。"),
    ("D-P1-01", "P1-High", "T21/two-pass/science", "two-pass selector 对所有 LA0716 is_pav 无条件保留（包括 AA/AB），且有 M82 区间的 M82 is_pav 在 BB 被删；与“AA只留M82”表述冲突",
     "scripts/sandbox/il_pan/parse_il_pan_quant.py:770-802（lines 790-792 先于 state 分支）；build_dual_parent_pantranscriptome.py:368-370（LA PAV 坐标恒为空）；tests/test_il_pan.py:865-898 只断言 LA PAV 被保留；自测 evidence/raw_two_pass_probe.txt：LA_PAV_interval_in_AA=True，M82_PAV_interval_in_BB=False，M82_PAV_no_coords=True。",
     "Pass2 并非严格 genotype-matched：AA 样本的参考仍包含全部 LA-only PAV，可能捕获错配/共享读段并改变 TPM 分母；BB 中无 LA 同源的 M82 PAV 会被删（若有坐标），两类 PAV 处理不对称，报告 headline 不成立。",
     "明确并测试语义：对有 M82 区间的 LA is_pav 按其区间 state 处理（AA/AB 不保留、仅 BB 保留）；无区间者在 summary 标记 unassignable 并报告其分母影响。若确需始终保留，删去“AA只留M82”并量化保留的全部 LA PAV 数及其对 TPM/mapping 的影响；补测 LA PAV@AA、M82 PAV@BB。"),
    ("D-P1-02", "P1-High", "T21/two-pass/science", "逐样本裁剪参考导致 Pass2 TPM 分母漂移：程序只检查列和≈1e6，不报错但跨样本 TPM 不再同分母可比",
     "scripts/sandbox/il_pan/parse_il_pan_quant.py:318-345（allow_missing 时缺失转录本为0，TPM按每次quant的1e6加总）；501-530/606 只记录 max_abs_column_sum_deviation_from_1e6；run_il_pan_salmon.sh:273-323 每个样本用独立 index 跑 Pass2，再合并为 two_pass/il_unified_gene_tpm.tsv。",
     "不同基因型的样本删掉的转录本集合不同，删后的 TPM 做的是不同的组成性归一化；列和仍≈1e6 会让 QC“通过”。AA/BB/AB、不同 IL 之间的 Pass2 TPM 差异可能只是分母（有效转录组长度）差异，直接比较会误导生物学结论。",
     "把 Pass2 TPM 明确标为 within-sample composition；跨样本比较改用 counts（做 size factor/公共参考归一化）或对共同特征集重算分母。输出每个样本 kept/removed transcript 数、removed TPM 比例和参考总长度；诊断不能只查列和为 1e6，需并列 common-denominator 对照。"),
    ("D-P1-03", "P1-High", "T20/wave2-logic", "Wave-2 合并在 QC 门禁前选定 overlap；pilot 重叠样本若 mapping 失败，合格 wave2 副本也被无条件删掉",
     "scripts/sandbox/coexpr/merge_wave2_and_run_cards.py:319-340：先算 overlap，new_wave_cols 排除全部 overlap，再分别对 pilot_cols 和 new_wave_cols 做 _gate_samples；报告 line126 写“一律保留 pilot 列/pilot QC”；tests/test_wave2_merge.py 的低 mapping 样本不与 overlap 相交。",
     "合法的 Wave-2 列会被静默丢失：overlap GSM 的 pilot 列 mapping<10 被拒后，该 GSM 不在 kept_samples；两个副本都不在 joint matrix，损失样本并低估 Wave-2 增益。",
     "先分别对 pilot 与 wave2 的所有列做 QC 门禁，再对同时通过者按 pilot 优先去重；若 pilot 不通过而 wave2 通过，保留 wave2 并记录 replacement。补一条 overlap×低 mapping 的回归测试，并要求 audit 列出被替换 GSM。"),
    ("D-P1-04", "P1-High", "T09b/stat-receipt", "正式主显著性研究级精确置换 p=0.01905（12/630）没有提交脚本或逐次置换 receipt，无法重算",
     "PROJECT_STATE.md:74 与 tasks/verified/T09b_forensic_snp_verified.md:4 只文字给出 12/630；git grep 全库仅在该验收单命中 0.01905/12/630；T09b inbox 无 permutation 结果文件/脚本；t09b_r2_ibs_distance.csv 与 QC 只能复算配对 AUROC/U/IBS。",
     "核心“研究级显著性”不可复现；旧 p=1.19e-6 被描述为不独立配对，但替代它的 0.01905 也无 receipt。据此升级为 primary significance 证据不足。",
     "提交研究级标签置换脚本：RNG/种子、630 个可区分析配的生成规则、逐次 AUROC/统计量 CSV、单侧 p 的定义；至少一个锁定提交与输出 SHA。若无法重跑，正式降级为 report-only pending，不再作为 verified primary。"),
    ("D-P1-05", "P1-High", "ledger/archive", "PROJECT_STATE 未回写 T20 完成/T21 开始或任何 T21 行；tasks/verified 无 T20/T21 receipt，账本仍称 T20 DISPATCHED",
     "PROJECT_STATE.md:3 最后更新 2026-12-16 16:15（早于 b7f05ae/0dc1d9d）；line90 T20 状态 DISPATCHED、输出仅有 outbox；git ls-files tasks/verified 无 T20*/T21*；git grep -n T21 PROJECT_STATE.md 无结果。",
     "后续 Agent 按单一真相源会重复派发/误判未完成；T20/T21 的已提交结果只存在于 inbox/commit，无正式验收路径，无法进入下游 verified 链。",
     "在 T20/T21 通过验收后更新 PROJECT_STATE 行与实际状态、补 tasks/verified 验收单与提交 hash；在此之前把 0dc1d9d/T20 标 UNVERIFIED-INBOX 而非 DISPATCHED/DONE，避免状态账本漂移。"),
    ("D-P1-06", "P1-High", "reproducibility/windows", "默认 PATH 下干净 worktree 的 pytest 为 268 passed/5 failed/11 skipped；只有把 Git Bash 放到 Windows system32 的 WSL bash 之前才得到声称的 273/11；HANDOFF 未写此前提",
     "自测 evidence/raw_preflight_repro.txt：preflight --repro-commit 0dc1d9d --claimed '273 passed / 11 skipped' -> actual passed 268, skipped11, ok false；evidence/raw_clean_pytest.txt -> 5 failed,268 passed,11 skipped；5 个失败均为 tests/test_il_pan.py 的 requires_bash runner（为 C:/ 路径调用 C:\\Windows\\system32\\bash.exe）。Git Bash 5.3.15 在前时 evidence/raw_preflight_repro_gitbash.txt ok true，raw_clean_pytest_gitbash.txt 273/11；T20/T21 报告 line177/130 的 PATH 命令可修复但 HANDOFF_ENV_SETUP.md 未规定。",
     "陌生人照 HANDOFF/requirements 在 Windows 原生运行会在验收命令上得到失败，而非 273/11；preflight 只解析 pass/skip 不报告 failed，可能把环境失败误读成数字 claim 错误。",
     "把 Git Bash 前置步骤及最低版本写入 HANDOFF 的 Windows 配置节，并在 pytest 前校验 `bash --version`/路径；或改 tests 的 requires_bash 选择器（只用 Git Bash/确认 POSIX path），对系统 WSL bash 明确 skip；preflight 输出应包含 failed 数并在 actual passed/skipped 不符时也报告 failures。"),
    ("D-P1-07", "P1-High", "environment/reproducibility", "requirements.txt 只声明 5 个包，多个实际 import/外部二进制未声明；HANDOFF 关于 requirements 的覆盖声明已过时",
     "requirements.txt:12-20 只有 numpy/pandas/scipy/scikit-learn/pytest（torch 注释）。evidence/raw_import_scan.txt 在 80 个 scripts 中检出第三包 PIL（2 files）、matplotlib（2）、requests（1）；torch 可选但非安装。外部命令 grep 命中 salmon/fastq/seqtk/bcftools/samtools/fasterq-dump/minimap2/Rscript/aws/curl/tabix/tar 等，仓库无 environment.yml/pyproject.toml/环境锁；HANDOFF_ENV_SETUP.md:72-76 宣称 requirements 覆盖 statsmodels/matplotlib/seaborn/pyarrow/openai/httpx/requests/tenacity/pydantic/python-dotenv/tqdm/pytest/ruff，与实际不一致；HANDOFF:22 还说本机不需要重型生信工具，但 il_pan runner 直接依赖 salmon/bash。",
     "从 requirements 新建 venv 不能保证 plots/公共数据抓取/旧分析可跑；陌生人无法从声明判断需哪些系统二进制/版本，测试通过只覆盖可导入的子集。",
     "把实际 import 全量映射到 dependencies，补 Pillow/matplotlib/requests（并明确 torch 可选），生成环境锁（environment.yml 或等价）；列出脚本需要的系统二进制及最低版本/安装来源（salmon、fastq、seqtk、bcftools、samtools、minimap2、Rscript、AWS CLI 等）并把 HANDOFF 更新到当前 474 文件/Phase3 架构。"),
    ("D-P1-08", "P1-High", "manifest/data", "名为 *_srr_resolved.csv 的 Wave-2 清单实际含 8 个无 run_accession 的未解析 GSM，汇总和按组计数与 CSV 的自然读取不一致",
     "data/manifests/tomato_wave2_trichome_pericarp_il_srr_resolved.csv: 616 rows, unique GSM 417, nonblank unique run_accession 608, blank run_accession rows 8 (GSM9877424–9877431, il_bil); summary JSON: total_selected_gsms417/resolved409/unresolved8/resolved_by_cat il_bil110/total_runs608; CSV groupby category gives il_bil unique GSM 118 =110 resolved+8 unresolved。pilot CSV 也 360 rows/284 GSM/12 blank run rows; exact GSM overlap Wave2 vs pilot=0。evidence/raw_manifest_check.txt。",
     "若下游直接读文件的一行一样本，Wave2 会得 417 而非 409，合计 260+417=677 而非账本/T20 的 669；il_bil 118 vs 110 的差异会被误当数据新增。空 run_accession 还可能被当成一个重复 run 计数。",
     "在 resolved 文件只保留有非空 run_accession 的 409 GSM（或增加 explicit is_resolved 列并改名）；summary 由同一文件过滤生成并加断言；所有读取器必须校验 unique (gsm,run_accession) 与空 run 计数；文档标注 pilot 同样有 12 个 unresolved rows。"),
    ("D-P1-09", "P1-High", "privacy/portability", "已跟踪文件含大量硬编码绝对路径（含 C:\\Users\\Administrator、/home/hp、/mnt/d/...），其中部分是可直接执行脚本",
     "git grep -lIP 检出 30 个 Windows-absolute 文件（含 requirements.txt:4、scripts/sandbox/coexpr/build_trichome_cohort.py:43、scripts/sandbox/wsl_minipilot/t14_stream_kmer_fastq.py:15,20-21、fetch_sra_minipilot.py:101、norm_bench/run_r_crosscheck.py:47）；6 个文件含 /home/ 或 /mnt/（含 tracked deliverables/20261216_trackA_real_il_pan/run_trackA_real_il_pan.sh:4,7-9；scripts/sandbox/wsl_minipilot/head_vs_seqtk_ablation.sh:33；t11_depth_ladder.sh:21）。",
     "陌生人不能原样运行这些脚本；路径泄露用户名/目录布局（不是 API secret，但属于隐私卫生问题），且说明输出不可由提交内容精确重建。",
     "用环境变量/参数/仓库相对路径替换；将 personal path 模板移入 .env.example 或 config；CI 加绝对路径扫描（允许 docs 示例除外）；尤其修复 run_trackA 与 t14/t09 的入口路径。"),
    ("D-P2-01", "P2-Medium", "T21/documentation", "根 README 与 scripts/sandbox/il_pan/README.md 未收录 T21 新参数/输出：homolog-links、homology_tier、counts、subsample、two-pass",
     "README.md:7 只给 Phase 3A 概念总结（无 T21 参数/输出）；scripts/sandbox/il_pan/README.md:1-61 是 v1 用法：只列 build 的 --m82-cds/--la-cds/--ortho/--sly-map、runner 的 --samplesheet/--pantranscriptome/--map/--out-dir/--threads，输出仅 8 个 v1 文件。git grep 在 README 中检索 --homolog-links/--subsample-reads/--two-pass/il_unified_gene_counts/two_pass 结果为空；新参数只在 runner header/代码和 T21 REPORT 中出现。",
     "陌生人看 README 会以为只支持 v1、不会用 new flags，也看不到 counts/two-pass 输出；文档与 report/代码漂移，影响 verified 文档质量。",
     "更新 il_pan README 的 Usage：列全 --homolog-links、--subsample-reads/--subsample-seed、--two-pass、--rebuild-index/SEQTK_BIN/SALMON_INDEX 等环境与输出表（counts 三视图、homology_tier、two_pass/）；根 README Phase 3A 段增加 T21 变更和限制；补 smoke example（synthetic）。"),
    ("D-P2-02", "P2-Medium", "T01/report-code", "Cramér's V 已宣布修正为 0.847，但 T01 脚本仍算 0.822 且 T01 报告仍是 0.822；修正只活在 T13 产物",
     "scripts/verify/run_T01_clean_audit.py:526-527 用自写 cramers_v (line305 起, 只求和 observed cells) 算 v_wt/v_all 并写报告 line622 的 0.822；reports/T01_cleaning_and_tomato_audit_report.md:88 仍 0.822；PROJECT_STATE.md:37 写已修正 0.847；tasks/inbox/T13_manuscript_kit/REPORT_T13.md:60 与 Table1.tsv:158 才写 0.847（scipy 全列联表）。",
     "重跑 T01 会覆盖/再次生成旧数字，T01 → T13 之间的数值不一致；用户若以 T01 报告为 receipt 会读到被取代的 0.822。",
     "修正 T01 的 cramers_v，将空单元格计入期望表（用 scipy.stats.chi2_contingency 或正确公式），重生成 T01 报告与 canonical 输出；在 T01 报告加 T13 correction cross-ref；加一个 regression test 固定 0.847 vs 0.822。"),
    ("D-P2-03", "P2-Medium", "T01/counts", "多组织桥接研究 20 个的声明与当前 canonical 按脚本自身定义得到的 21 个不一致",
     "PROJECT_STATE.md:36 写 16→20；T01 report line 62/70 写 16→20；scripts/verify/run_T01_clean_audit.py:507-516 定义使用非 EXCLUDE、tissue_v2 != other/unknown 的 >=2 类；对 data/canonical/tomato_samples_clean.csv 直接执行同一逻辑得到 21（21 个 GSE；callus/cell 含 GSE117185,GSE109772；排除 callus 或 other 之一才 20，两者都排除 19）。",
     "核心审计数字不具可重算性（差 1），多组织桥接样本选择会影响下游 Task2/表达 benchmark。",
     "统一 tissue_v2 组织集定义（是否含 callus/cell），由 canonical 生成并写入一个 receipt（研究列表 + count），然后同时更新报告/PROJECT_STATE；测试断言 20/21 的预期定义。"),
    ("D-P2-04", "P2-Medium", "preflight/false-positive", "preflight retraction guard 认不出 Markdown 反引号中的否定“非 `SlASAT1`”，对 PROJECT_STATE:3 的正确撤回句误报",
     "scripts/sandbox/qc/preflight_selfaudit.py:168-176 的否定 regex 有 `非\\s*(?:Sl)?ASAT1`，但 PROJECT_STATE.md:3 是 `Solyc12g006820` 非 `SlASAT1`（反引号插入）；evidence/raw_preflight_reports.txt 将 line3 与 line85 都列为 retracted gene problem；line85 是真实 stale claim，line3 是 false positive。",
     "官方 preflight 对唯一真相源报 2 个 retraction 错误，掩盖真正的 line85；修文时若只把“非”改成英文 not 才能通过，工具不公平。",
     "在 guard 前先剥离 Markdown inline code（反引号）或把否定 pattern 容许 `\\s*` 与 `[`*]`；加入 line3 通过、line85 不通过的双测例；保留对未否定句的拦截。"),
    ("D-P2-05", "P2-Medium", "preflight/false-positive", "report_text 的 fold hint 只认英文 folds/scorable/n=，对中文“17 折/23 样本/76 样本”误报“metric without fold count or n”",
     "preflight_selfaudit.py:163-164 FOLD_HINT_RE = (folds?|scorable|n\\s*=\\s*\\d+) 仅英文；README.md:6 同句有“17 折 tissue_v2...”和 AUROC=0.9398，却被 raw_preflight_reports.txt 标 problem；PROJECT_STATE 7 行（53,69,74,77,79,86,88）因中文样本数/折数同样被标。",
     "官方报告扫描对项目主要语言产生 8 个误报，导致 README/PROJECT_STATE 无法通过报告门禁而真正的缺 n 声明被淹没。",
     "扩展 FOLD_HINT_RE 匹配 `折`、`样本`、`研究`、`n＝` 等中文/全角写法，并允许结果词与数字间出现 Markdown/单位；加入中文正反例测试；扫描失败分类区分 missing_n 与 no_match。"),
    ("D-P2-06", "P2-Medium", "linter/tooling", "lint_retracted_claims.py 只接受 T13 manuscript kit：对 README/PROJECT_STATE 不能运行，对 T20/T21 目录会因缺 MANUSCRIPT... 抛 FileNotFoundError；gate1 不区分“正式撤回”句而误报 PROJECT_STATE:69",
     "CLI 代码 lines 27-37: DEFAULT_KIT=T13..., _scan(root.rglob), gate_numbers 读 kit/MANUSCRIPT_METHODS_RESULTS_DRAFT.md 与 tables/number_registry.json；自测 evidence/raw_lint_retracted_cli.txt: README/PROJECT_STATE 'nothing to scan', T20/T21 traceback FileNotFoundError；直接调用 gates 的 evidence/raw_lint_retracted_direct.txt gate_retracted PROJECT_STATE 命中3条，均在 line69（“已撤回 84.5%”、“正式撤回 0.434 与 13×”），是撤回叙述而非新主张；README/T20/T21 0 hits。",
     "任务要求的多文件 lint 实际无法运行；若强行跑会崩溃或对撤回说明误报，给验收产生假阳性/无法追溯。",
     "把 linter 拆出 `--file`/`--files` 模式只做 gate1/gate2，或让 kit 参数可在没有 manuscript 时跳过 gate3；gate1 支持“撤回/withdrawn”上下文但在项目 ledgers 中默认 report warning；专门扫描这些文档并保存输出；不要用否定措辞掩盖撤回记录。"),
    ("D-P2-07", "P2-Medium", "study_dedup/logic", "study_dedup 以单 GSM 共享 GSE 的全连通分量强合并研究且无桥接强度阈值；无 GSE 的每个 GSM 被标成独立 UNASSIGNED_<gsm> 可虚增研究数",
     "scripts/sandbox/coexpr/study_dedup.py:117-159 把任意一条 gsm 同属多 GSE 做成无向图的连通分量，canonical id 取请求 GSM 数最大的 GSE（并列取字典序）；line186-200 无 GSE 时给 UNASSIGNED_<gsm>。未输出 bridge 的共享 GSM 数/阈值；任何元数据错误或 1 个 cross-listed GSM 会把两个独立大研究并成一个 canonical study。",
     "程序不报错，但 N_studies、N_eff、LOSO fold 边界可能被元数据噪声主导；未匹配 GSE 的样本若存在，每例都成为独立 study，会虚增 replicability 而不是被排除。",
     "在 canonical study receipt 里输出每个连通分量的 bridge GSM 人数、最小 overlap、最大研究对；对单 GSM 桥接加 quarantine/人工复核阈值（或至少敏感度分析）；UNASSIGNED 不能作为独立 study 计数，应归到 missing-study 或整体排除；加 2 个合成边界测试（单个桥 GSM、未分配多个 GSM）。"),
    ("D-P2-08", "P2-Medium", "T20/statistics", "r_within_lcb90 把 fixed-effect Fisher-z 加权均值当中心，却用 1/sum(w)+tau2/N_eff 的近似随机效应 SE，并作为 GOLD 门禁；缺少覆盖校准",
     "scripts/sandbox/coexpr/evidence_cards.py:122-159：r_within 来自 fisher_aggregate 的 w=df 固定权重点估计，within_study_lcb90 的 se 用 1/sum(w)+tau2/N_eff（不是 DL 的 1/sum(1/(v+tau2))）；GOLD 门禁 line201-202 要求 lcb>=.25；测试只核公式形状，无模拟覆盖验证。",
     "“随机效应90%下界/GOLD” 的置信区间覆盖率未被校准；异质性大/权重不均时 SE 可偏小，把不稳定关联标成 GOLD。名称会诱导过度解读。",
     "实现真正的 DL 随机效应权重：zbar*=sum(z/(v+tau2))/sum(1/(v+tau2))，SE*=sqrt(1/sum(w*))；或在报告中改称 heuristic shrinkage 指标，不叫 90% CI。加零/高异质及权重不均模拟，报告经验覆盖；GOLD 门禁另做 false-positive/FDR 校准。"),
    ("D-P2-09", "P2-Medium", "T21/two-pass/science", "Pass2 的参考裁剪用同一批 reads 的 Pass1 AA/AB/BB 调用，再拿裁剪结果评估基因型/表达；循环论证且无独立基因型验证",
     "scripts/sandbox/il_pan/run_il_pan_salmon.sh:270-286：Pass1（lines 266-268）先写 il_segments.tsv，Pass2 对每个样本用同一 il_segments.tsv + same reads 裁剪，无外部 genotype/bridge marker 验证；parse_il_pan_quant.py 的 segments 依赖 la_frac/min_genes/viterbi 参数。",
     "若 Pass1 因错配/低深度把区域误判为 BB/AA，Pass2 删掉另一亲本等位参考后该错误被强化（winner's curse），自检报告会显示更高 allele consistency/更多零；程序无报错但科学结论“genotype-matched 更无偏”未证。",
     "用独立正交信息（外部 DNA genotype、父本特异 k-mer、或 held-out SNPs）验证 Pass1 segment；对疑似/低信息样本保留双亲或做误判敏感性；Pass2 不应用同一 reads/同一 threshold 的 segment 自证；报告误判率和 confidence。"),
    ("D-P2-10", "P2-Medium", "privacy/gitignore", ".gitignore 不忽略 deliverables/；仓库已跟踪 9 个 deliverables 文件，PROJECT_STATE 也写明有本地未推公库的 deliverables",
     ".gitignore:1-34 无 deliverables/ 条目；git check-ignore -v deliverables 无输出；git ls-files deliverables 有 9 个 tracked files（run_trackA_real_il_pan/...）；PROJECT_STATE.md:89 称 20261216_mgi30_full_il_pan 本地未推公库（当前 clone 无该目录）。",
     "后续本地/未发表交付物若放 deliverables/ 会被 git add 默认纳入；一旦提交到公库不可逆。即使现在 trackA 目录是公库内容，规则层面与“本地数据不推公库”冲突。",
     "在 .gitignore 加 `deliverables/` 并只对明确公开白名单使用 ! 例外（或把 public deliverables 改放 docs/reports）；加 board_sync/CI 检查 `git ls-files deliverables` 与敏感文件名；对已跟踪文件逐一确认公开授权。"),
    ("D-P3-01", "P3-Low", "T21/documentation", "run_il_pan_salmon.sh usage header 未列 --rebuild-index（实际支持且会删索引），help 与实现不一致",
     "scripts/sandbox/il_pan/run_il_pan_salmon.sh:15-23 usage options 无 --rebuild-index；line79 解析 --rebuild-index；line86,209-213 初始化/删除 index；SALMON_INDEX 冲突在 210 检查。",
     "用户不能从 --help 发现强制重建索引开关，保留旧索引时可能复用与当前 reads/参考不匹配的缓存。",
     "把 --rebuild-index、环境变量 SALMON_INDEX/REBUILD_INDEX 的互斥语义加进 usage 注释/README 并加 --help 断言测试。"),
    ("D-P3-02", "P3-Low", "T21/input-validation", "select_transcripts_for_two_pass 对 is_pav 的非整数字符串静默当0（非PAV），会漏掉格式坏的 PAV 行而不报错",
     "scripts/sandbox/il_pan/parse_il_pan_quant.py:786-789 try int(row.get('is_pav') or 0) except (TypeError,ValueError): is_pav=0；map reader read_map 似乎验证 0/1? 若已有验证则降级；直接调用 selector / 手改 map 可绕过。",
     "手改/第三方 map 的 '?'/1.0 在 selector 会被当非 PAV；程序无报错，可能保留错误 allele 或影响 AA/BB 过滤。",
     "在 read_map 验证 is_pav ∈ {0,1}（或严格 int）；selector 对有值非法应 raise QuantError 而非 fallback 0；加单元测试。"),
    ("D-P3-03", "P3-Low", "T21/subsampling", "seqtk 路径用同一 seed/N 分别抽 R1/R2，默认两 mate 文件记录数/顺序完全同步；无 read count 或 header 一致性检查",
     "scripts/sandbox/il_pan/run_il_pan_salmon.sh:177-181 seqtk sample -s<seed> R1 N > out1; 同样 R2；只有文件存在/非空检查，无 read 数/ID 对齐验证；Python fallback 则按同一 indices 同步。",
     "若 R2 少 records/顺序损坏/上传截断，seqtk 会各自抽同索引而配对错位，salmon 仍可能运行并产出看似正常 abundance；程序不报错。",
     "在 seqtk 分支前检查 R1/R2 记录数相等（fastq 计数/seqkit stats）并抽样 header 配对；或统一使用已实现 pair-synced 的 Algorithm R fallback；在 strandedness/summary 记录 reads_in/out 与 pair 检查结果。"),
    ("D-P3-04", "P3-Low", "T21/terminology", "所谓“原生 counts”是 Salmon NumReads 的期望计数（可分数），不是整数 raw reads；不能直接作负二项/DESeq2 的整数输入解释",
     "scripts/sandbox/il_pan/parse_il_pan_quant.py:60/342-345 汇总 salmon quant NumReads；REPORT_T21 line15/60 称“原生写出 counts/原生 counts”；salmon quant 的 NumReads 是 EM expected counts (float)。",
     "下游若把 counts 当 raw integer 并在没有 rounding/offset 的情况下做需整数的检验，会得到 warning或结果不可比；统计功效/方差模型需考虑 EM fractional counts。",
     "文档改称 'Salmon estimated counts (NumReads, fractional)'；输出 ready-for-DE rounding/offset 建议；加测试/说明不能与 DNA read counts 混同。")
]

defects = []
for di, severity, area, title, evidence, impact, fix in defect_specs:
    defects.append({"id": di, "severity": severity, "area": area, "title": title,
                    "evidence": evidence, "impact": impact, "minimal_fix": fix})

red_team = [
    {"id": "RT-01", "linked_defect": "D-P1-02", "hazard": "逐样本 two-pass TPM 分母漂移：列和仍约为1e6且程序不报错，但去掉不同等位后每个样本的组成性归一化不同；跨样本 TPM 比较可能把有效转录组大小差异误读为表达差异。"},
    {"id": "RT-02", "linked_defect": "D-P1-01", "hazard": "true LA0716 is_pav 无条件留作所有样本的参考（包括 AA/AB），无坐标的 M82 PAV 也保留；看似保留 PAV，实际可能把错配 reads 留在非 BB 样本，并让 AA 的 TPM 分母含 LA-only 转录本。"},
    {"id": "RT-03", "linked_defect": "D-P2-09", "hazard": "Pass1 的 same-reads segment 推断用于 Pass2 参考裁剪，再评估 allele/expression；误判会被后续筛选强化（winner's curse），没有独立 genotype 校准。"},
    {"id": "RT-04", "linked_defect": "D-P1-03", "hazard": "Wave-2 重复 GSM 在 QC 前就按 pilot 优先删掉 wave 副本；若 pilot 副本低 mapping 失败，合格 wave 副本被静默丢失，样本量/覆盖增益被低估。"},
    {"id": "RT-05", "linked_defect": "D-P2-07", "hazard": "study_dedup 的无阈值连通分量：一个 cross-listed GSM 可把多个独立研究并成一个 canonical study，减少 N_eff/fold 独立性；无 GSE 的每 GSM 标成独立 UNASSIGNED study，反向可虚增研究数。"},
    {"id": "RT-06", "linked_defect": "D-P2-08", "hazard": "evidence card 的 GOLD/SILVER 名称与 r_within_lcb90 的“90% 下界”并非经覆盖校准的假设检验；固定效应点估计配近似随机效应 SE，异质性/权重不均时可能过乐观，且没有 multiple-testing/FDR。"},
    {"id": "RT-07", "linked_defect": "D-P3-03", "hazard": "seqtk 同 seed 同 N 的 paired sampling 暗含 R1/R2 records 数量与顺序完全同步；记录数不等或截断时不会报错，配对脱节会进入 Salmon 产出貌似正常的表达。"},
    {"id": "RT-08", "linked_defect": None, "hazard": "T20 的 GSE151451 只作外部复现列是正确隔离，但 sign concordance 可很高而 effect-size replication 几乎为零（T18：sign 66.38%，|r|≥0.3 replication 0.385%）。把“sign agree”写成“外部复现支持”会高估证据强度；这也是为什么不能把它拼入 M2/M3 矩阵。"}
]

# ---- metrics -------------------------------------------------------------
def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))

# pytest
junit = HERE / "raw_clean_pytest_junit.xml"
root = __import__("xml.etree.ElementTree", fromlist=["ElementTree"]).parse(junit).getroot()
skips = [{"nodeid": f"{tc.get('classname')}::{tc.get('name')}",
          "reason": tc.find("skipped").get("message") or ""}
         for tc in root.findall(".//testcase") if tc.find("skipped") is not None]
fail_default = [
    "tests/test_il_pan.py::test_runner_passes_the_syntax_check_and_uses_lf",
    "tests/test_il_pan.py::test_runner_quantifies_an_explicit_samplesheet_end_to_end",
    "tests/test_il_pan.py::test_runner_subsample_reads_falls_back_to_algorithm_r_and_keeps_pairs_synced",
    "tests/test_il_pan.py::test_runner_subsample_prefers_seqtk_and_passes_the_configured_seed",
    "tests/test_il_pan.py::test_runner_two_pass_writes_two_pass_counts_and_tpm",
]

# manifest counts with csv (no pandas dependency)
def read_rows(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))

wave = read_rows(REPO / "data/manifests/tomato_wave2_trichome_pericarp_il_srr_resolved.csv")
pilot = read_rows(REPO / "data/manifests/tomato_pilot_284_srr_resolved.csv")
wave_summary = read_json(REPO / "data/manifests/tomato_wave2_summary.json")
wave_gsm = {r["gsm"].strip() for r in wave}
pilot_gsm = {r["gsm"].strip() for r in pilot}
wave_runs = {r["run_accession"].strip() for r in wave if r["run_accession"].strip()}
pilot_runs = {r["run_accession"].strip() for r in pilot if r["run_accession"].strip()}
by_cat = {}
for category in sorted({r["wave2_category"] for r in wave}):
    sub = [r for r in wave if r["wave2_category"] == category]
    by_cat[category] = {"rows": len(sub), "unique_gsm": len({r["gsm"] for r in sub}),
                        "blank_run_rows": sum(1 for r in sub if not r["run_accession"].strip())}

claim_status = Counter(r["status"] for r in rows)
severity_counts = Counter(d["severity"] for d in defects)
metrics = {
    "audit_id": "T22_m1_repo_audit",
    "generated_at": datetime.now().astimezone().isoformat(timespec="seconds"),
    "base_commit": BASE,
    "head_verified": True,
    "scope": "M1 independent read-only repository audit; no thresholds for M2 comparability were set; no private/unpublished data inspected",
    "versions": {
        "python": "3.12.10", "python_executable": "D:\\plantbio-venv\\Scripts\\python.exe",
        "os": "Windows 10 10.0.19044 (Windows-10-10.0.19044-SP0)",
        "numpy": "2.5.5", "pandas": "3.1.2", "scipy": "1.18.1", "scikit-learn": "1.9.1", "pytest": "9.2.0",
        "git_bash": "GNU bash 5.3.15(2)-release (x86_64-pc-cygwin)",
        "default_bash_on_PATH": "C:\\Windows\\system32\\bash.exe (WSL bash; fails C:/ paths)",
    },
    "pytest": {
        "claimed": {"passed": 273, "skipped": 11},
        "clean_worktree_default_path": {"total": 284, "passed": 268, "failed": 5, "skipped": 11, "exit_code": 1},
        "preflight_default_path": {"actual_passed": 268, "actual_skipped": 11, "ok": False},
        "clean_worktree_git_bash_first": {"total": 284, "passed": 273, "failed": 0, "skipped": 11, "exit_code": 0},
        "preflight_git_bash_first": {"actual_passed": 273, "actual_skipped": 11, "ok": True},
        "failed_default_path": fail_default,
        "skipped": skips,
        "skipped_count": len(skips),
        "untracked_test_files": [],
        "ignored_untracked_tests_note": "git status --ignored --untracked-files=all tests shows only tests/__pycache__/*.pyc; no untracked test .py. Main worktree and clean HEAD collect 284 tests; 273+11=284. A local 277 passed count is NOT reproducible and cannot be attributed to untracked test files in this checkout.",
        "b7f05ae_clean_worktree_git_bash_first": {"passed": 264, "skipped": 11, "failed": 0},
        "targeted_0dc1d9d": {"T21_test_il_pan": {"passed": 30, "failed": 0}, "T20_wave2_and_evidence_cards": {"passed": 23, "failed": 0}},
    },
    "manifest_reconciliation": {
        "wave2_rows": len(wave), "wave2_unique_gsm": len(wave_gsm), "wave2_unique_nonblank_run_accession": len(wave_runs),
        "wave2_blank_run_rows": sum(1 for r in wave if not r["run_accession"].strip()),
        "wave2_unique_run_accession_incl_blank_sentinel": len({r["run_accession"] for r in wave}),
        "wave2_by_category": by_cat,
        "pilot_rows": len(pilot), "pilot_unique_gsm": len(pilot_gsm), "pilot_unique_nonblank_run_accession": len(pilot_runs),
        "pilot_blank_run_rows": sum(1 for r in pilot if not r["run_accession"].strip()),
        "exact_gsm_overlap_wave2_vs_pilot": len(wave_gsm & pilot_gsm),
        "exact_run_overlap_nonblank_wave2_vs_pilot": len(wave_runs & pilot_runs),
        "summary_json": wave_summary,
        "consistency_verdict": "Summary counts (409 resolved / 8 unresolved / 608 runs) are internally consistent only after excluding 8 blank-run rows; the file named *_resolved.csv includes those 8 unresolved rows (417 unique GSM, 616 rows).",
    },
    "linters": {
        "preflight_report": {
            "README.md": {"ok": False, "n_problems": 1, "retraction_guard_ok": True, "flagged_lines": [6]},
            "PROJECT_STATE.md": {"ok": False, "n_problems": 9, "retraction_guard_ok": False, "flagged_lines": [3, 53, 69, 74, 77, 79, 85, 86, 88]},
            "tasks/inbox/T20_evidence_cards_v2/REPORT_T20_EVIDENCE_CARDS_V2.md": {"ok": True, "n_problems": 0, "retraction_guard_ok": True},
            "tasks/inbox/T21_il_pan_v2/REPORT_T21_IL_PAN_V2.md": {"ok": True, "n_problems": 0, "retraction_guard_ok": True},
        },
        "lint_retracted_claims_cli": {
            "README.md": "LINTER FAIL: nothing to scan under README.md (—kit expects directory/kit)",
            "PROJECT_STATE.md": "LINTER FAIL: nothing to scan (—kit expects directory/kit)",
            "T20_dir": "gate1 0 hits, gate2 0, then FileNotFoundError MANUSCRIPT_METHODS_RESULTS_DRAFT.md / tables/number_registry.json missing",
            "T21_dir": "gate1 0 hits, gate2 0, then FileNotFoundError MANUSCRIPT_METHODS_RESULTS_DRAFT.md / tables/number_registry.json missing",
        },
        "lint_retracted_claims_direct_module_gates_1_2": {
            "README.md": {"retracted_hits": 0, "n_doi": 0, "doi_problems": 0},
            "PROJECT_STATE.md": {"retracted_hits": 3, "n_doi": 0, "doi_problems": 0, "hit_lines": [69]},
            "T20_report": {"retracted_hits": 0, "n_doi": 0, "doi_problems": 0},
            "T21_report": {"retracted_hits": 0, "n_doi": 0, "doi_problems": 0},
        },
        "preflight_claim_repro": {"default_path": {"passed": 268, "skipped": 11, "ok": False}, "git_bash_first": {"passed": 273, "skipped": 11, "ok": True}},
    },
    "claims": {"rows": len(rows), "status_counts": dict(claim_status), "statuses": list(Counter(r["status"] for r in rows))},
    "defects": {"total": len(defects), "severity_counts": dict(severity_counts), "ids": [d["id"] for d in defects]},
    "red_team_hazards": {"count": len(red_team), "ids": [r["id"] for r in red_team]},
    "bash_syntax": {"run_il_pan_salmon.sh": 0, "scripts/cloud/00_setup_aws_tomato_env.sh": 0, "scripts/cloud/01_run_sample_worker.sh": 0, "scripts/cloud/02_run_pilot_batch.sh": 0},
    "imports": {"python_scripts_scanned": 80, "third_party_imports": ["numpy","pandas","scipy","sklearn","PIL","matplotlib","torch","requests","gh_checkpoint(local)"], "declared_requirements": ["numpy==2.5.5","pandas==3.1.2","scipy==1.18.1","scikit-learn==1.9.1","pytest==9.2.0"], "missing_from_requirements_used_by_scripts": ["Pillow (PIL)","matplotlib","requests"], "optional_not_installed": ["torch (tests skip cleanly)"], "environment_files_present": ["requirements.txt"], "environment_files_absent": ["environment.yml","pyproject.toml","setup.cfg","setup.py","Pipfile","uv.lock"]},
    "privacy_scan": {"tracked_files_with_windows_abs_paths": 30, "tracked_files_with_home_or_mnt_paths": 6, "private_ipv4_literals_found": 0, "key_like_secret_patterns_found": 0, "tracked_deliverables_files": 9, "gitignore_ignores_deliverables": False, "note": "No live secret or private IP found in tracked 0dc1d9d files. Hardcoded absolute paths are privacy/portability leaks, not credentials. .env.example contains only empty key names."},
    "two_pass_probe": {"LA_PAV_no_coords": True, "LA_PAV_interval_in_AA": True, "M82_PAV_interval_in_BB": False, "M82_PAV_no_coords": True, "M82_strict_in_AA": True, "LA_strict_in_AA": False, "AB_M82": True, "AB_LA": True},
    "self_report_preflight": {"path": "REPORT_T22_M1_AUDIT.md", "ok": True, "problems": [], "retraction_guard_ok": True},
    "key_limitations": ["T21 claims are synthetic-fixture only; no real IL12-2 libraries/quant outputs in repo.", "T20 Wave-2 merge is synthetic-only; real wave2 TPM/QC not in repo.", "Private deliverables not inspected per T22 instruction."],
}

(AUDIT / "audit_defects.json").write_text(json.dumps({"audit": "T22-M1", "base_commit": BASE, "severity_legend": {"P0-Blocker": "must fix before verified/acceptance", "P1-High": "invalidates or risks a core claim/reproducibility", "P2-Medium": "material documentation/tool/logic risk", "P3-Low": "cleanup/terminology/input hardening"}, "defects": defects, "red_team_hazards": red_team}, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
(AUDIT / "metrics.json").write_text(json.dumps(metrics, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print("rows", len(rows), "status", dict(claim_status))
print("defects", len(defects), "severity", dict(severity_counts), "red_team", len(red_team))
print("wrote", AUDIT)
