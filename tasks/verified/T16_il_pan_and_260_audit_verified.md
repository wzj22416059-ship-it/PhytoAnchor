# T16 验收单：M82 × LA0716 双亲泛转录组引擎、AWS-260 审计与 Fig 6（VERIFIED）

- **Target-Agent**: `pc-zcode`（commits `65c0e7b`, `ef839ca`）
- **验收结论**：**PASS / VERIFIED（全库 241 passed / 11 skipped；Fig 6 视觉抽检 PASS）**
- **核验要点**：
  1. **双亲泛转录组引擎（`scripts/sandbox/il_pan/`）**：纯 Python 标准库 + Salmon，含 21 项单测；统一 TPM 保留双方 PAV 且 1:1 仅求和一次，输出 `LA/(M82+LA)` 等位比、Viterbi 平滑 `AA/AB/BB` 断点与显式 CSV samplesheet + 链特异性回读（待用真实 M82/LA0716/IL 文库校准 `0.15/0.85` 阈值）。
  2. **AWS-260 审计**：`260/272 PASS (95.6%)`，均耗时 `541 s/样本`（推算 1,000 样本 `\$10.32` Spot / 3,206 样本 `\$33.10` Spot）；两项诚实纠偏：① 5% 协议线非严格双峰；② 260 份栽培种纯 polyA 间无显著 Heinz 4.0 参考偏倚（`p = 0.80`），低比对尾实为 `rRNA-depleted` 文库。
  3. **Fig 6**：严格 180.02 mm 宽、最小字号 7.0 pt（`width_check_fig6.json` 与视觉抽检全过）。
