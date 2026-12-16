# T14 验收单：GSE65242 法医纠偏、跨研究 k-mer 证伪、玉米演示与 LOCO 防线（VERIFIED）

- **Target-Agent**: `pc-deepseek`（commits `1ff5834`, `bef494f`, `7d5a1a8`, `b551147`, `97cbed6`）
- **验收结论**：**PASS / VERIFIED（132 passed / 11 skipped）**
- **核验要点**：
  1. **GSE65242 纠偏 + 闸门固化**：中性 14 样本面板下 IBS 为 `0.02049 (WARN_BORDERLINE)`，确认 Moneymaker 背景轻度分化；固化 `isogenic_guard.py`、`flag_low_mapping.py`、`preflight_selfaudit.py` 及 `requirements.txt`。
  2. **无参 Tier-2 k-mer 跨研究证伪**：8 样本跨 4 研究 `AUROC = 0.495–0.526`（同批 Tier-1 R2 `AUROC = 1.000, p = 5e-6`），永久将 Tier-2 k-mer 限定为「单研究内工具」。
  3. **玉米跨物种演示（`GSE39232`, 2+2）**：`AUROC = 0.75 (p = 0.267)`，方向一致、样本小定性为可行性演示。
  4. **LOCO 留一品种面板防线**：4/4 品种在不含自身变异的面板上均 `AUROC > 0.5`（Ailsa Craig `1.00`、M82 `1.00`、Moneymaker `0.80`、Micro-Tom `0.75`），粉碎面板自建过拟合质疑。
