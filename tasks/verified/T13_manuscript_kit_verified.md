# T13 验收单：自动化论文表、撤回数字 Linter 与矢量母版（VERIFIED）

- **Target-Agent**: `pc-zcode`（commit `3680a31`, `fbb3030`）
- **验收结论**：**PASS / VERIFIED**
- **核验要点**：
  - 产出运行时自动生成的 `Table1–3`（`.md/.tsv/.tex` + `number_registry.json`），零手打数字；
  - `lint_retracted_claims.py` 实现三道门禁（撤回旧数、DOI 溯源、正文-表格数值一致），扫描 0 告警且负测试全过；
  - 发现并更正全 20×89 列联表 `Cramér's V = 0.847`（原 `0.822` 跳过空单元格），已同步更新 `PROJECT_STATE.md`；
  - 诚实记录 Fig 1–5 矢量母版在缩至 180 mm 时字号偏小（`2.3–4.5 pt`），后续投稿前需按 Fig 6 (`T16`) 标准统一重排。
