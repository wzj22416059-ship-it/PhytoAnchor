# T22 验收单：`M1` 双独立只读仓库审计（DeepSeek `19044` + Codex `19045`）（VERIFIED）

- **Target-Agents**: `pc-deepseek`（Windows 19044，commit `0d6b2ad`）+ `Codex`（Windows 19045，独立复核归档于 `tasks/inbox/T22_m1_repo_audit/REPORT_T22_CHECKER_19045.md`）
- **验收结论**：**PASS / VERIFIED（审计本身高质量完成，严格只读无越界，拦截多项高危 P0/P1 缺陷）**
- **核心贡献**：
  1. **DeepSeek `19044`**：在 `0dc1d9d` 干净 worktree 复现 `273 passed / 11 skipped`（暴露 Windows 默认 PATH 命中 WSL `bash.exe` 导致 5 例失败），完成 34 行结论追溯矩阵、24 项分级缺陷（1 P0 / 9 P1 / 10 P2 / 4 P3）与 8 条红队隐患（发现 `PROJECT_STATE:85` 旧候选、`merge_wave2` QC 顺序、Pass-2 PAV 不对称与 TPM 分母漂移、`T09b` 缺脚本、`scripts/` 硬编码路径等）；确认 0 处私网 IP 或真实密钥泄漏。
  2. **Codex `19045`**：在独立受限环境追加 25 行复核与 14 项缺陷（2 P0 / 5 P1 / 6 P2 / 1 P3），**独家拦截真 P0**：Wave-2 清单含 40 个 `GSE151451`（外部验证研究）GSM 且合库缺研究级排除（`T22-01`）；另抓出 `pd.read_csv` 静默改名重复表头（`T22-07`）、`n_drop == 0` 误报稳定（`T22-09`）、`T18` `2000` 特征 `combat_addon = 0.8480`（`T22-10`）与 `README:5` `175` vs `184` DOI 差额；同时独立穷举复现 `T09b` `812/864` 与 `12/630` 及 `T20` 全部 300 行评分。
  3. **处置闭环**：24 项中 19 项 + Codex 全部非冻结项已在 `T24`（`8f7e525`）关闭，余下 5 项冻结 `il_pan` 项转入 `T25`；`T22` 中“T01 桥接研究按脚本定义得 21”之误已在 `T24` 报告 §3 纠正并给出 20/21 精确 GSE 列表。
