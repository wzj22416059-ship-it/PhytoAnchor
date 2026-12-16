# T17 验收单：M4 共表达帕累托测试、SlASAT1 审计与表皮毛/IL 队列清单（VERIFIED）

- **Target-Agent**: `pc-deepseek`（commits `0721a99`, `64cdb2d`）
- **验收结论**：**PASS / VERIFIED（193 passed / 11 skipped）**
- **核验要点**：
  - `M4b w50` 在 421 GO 通路上中位 AUROC `0.6427` vs `M2 0.6400`（配对差中位 `+0.00054`, `p = 0.185` 不显著——**不宣称显著优于 M2，仅作候选权重**）；
  - `Solyc12g006*` 邻域 103 基因中筛出唯一 `GO:0016747` 候选 `Solyc12g006820 (CANDIDATE_PENDING_BLAST)`；
  - 整理 `data/manifests/tomato_trichome_il_coexpr_v1.csv`（`1,516` 唯一 GSM，含 40 表皮毛、282 果皮成熟期、357 M82 亲本与 859 跨源 `DAT01` IL/BIL）。
