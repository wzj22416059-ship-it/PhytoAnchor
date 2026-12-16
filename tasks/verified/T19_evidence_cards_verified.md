# T19 验收单：Multi-GSE 确定性去重、结构化共表达证据卡与 `SlASAT1` 序列实锤（VERIFIED）

- **Target-Agent**: `pc-deepseek`（commits `0c72066`, `4b1e4b5`）
- **验收结论**：**PASS / VERIFIED（本地 WSL `starling` 独立复跑 `tests/test_evidence_cards.py` 13 passed、全库 `254 passed / 11 skipped`、`preflight_selfaudit.py` 0 problems、`verify_t19_scores.py` 10 次乱序全不变）**
- **核验要点**：
  1. **Multi-GSE 确定性去重（`study_dedup.py`）**：260 样本跨 71 个 GSE，35 个 multi-GSE 样本（6 个连通分量）确定性归并为 **64 个 canonical studies**；10 次行乱序下映射、研究数、分区、M3 分数与 LOSO fold 分区 100% 逐元素一致。
  2. **17 折零泄露 `tissue_v2` LOSO 稳定**：用 canonical study 重跑与 T18 逐列完全相等（`DataFrame.equals == True`；Group A 单样本 `BA = 0.8235 / Macro-F1 = 0.7607` vs Group B `0.7418–0.7908`）。
  3. **结构化共表达证据卡（`evidence_cards.py` + `query_coexpr_card.py`）**：逐基因对输出 `r_global`、`r_within`（M3 `nan_mask`）、`r_leaf_within`、`r_fruit_within`、`n_valid_studies`、`N_eff`、DerSimonian-Laird `tau2`/`I2`、`simpson_conflict`、`drop-1` 区间与符号稳定性、嵌套技术敏感性 `delta_r_proto_rrna / +chloro`。成功拆解跨器官反号（如 `LCYE–PSY1` leaf `+0.507` / fruit `-0.491`；`PSY1–RIN` fruit `+0.744` / leaf `+0.093`；`ASAT3–ASAT4` `r_within = +0.689` / leaf `+0.714`）。
  4. **`SlASAT1` 序列实锤 + Phase 3A × 3B 闭环发现**：基于 NCBI `NM_001329403.1` / `NP_001316332.1`（UniProt `A0A3Q7JRD5`, 426 aa）全库扫 34,075 条 `ITAG4.0_cds.fasta` 确认 **`SlASAT1 (Solyc12g006330)` 在 ITAG4.0 CDS 中真正缺失**（0 精确匹配，最高 8-mer 仅 `5/419 = 1.2%`），且正式撤销 T17 暂定候选 `Solyc12g006820`（`0/419` 8-mer，非 `SlASAT1`）。总控交叉核对 Track A `M82_T2T × LA0716_T2T` 双亲泛转录组证实：**`M82_T2T`（`Solyc.M82.12G000132`, `419/419` = 100% 匹配，桥接 `Solyc12g006330`）与 `LA0716_T2T`（`Spen.LA0716.12G000140`, `353/419`）已自动恢复为 `HIGH` 级 1:1 直系同源组 `OG17837`**！
