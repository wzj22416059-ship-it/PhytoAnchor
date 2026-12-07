# T08c 极速同步任务单：更新 Fig1 Panel C 以对齐 T07a 单类折守卫勘误

- **Target-Agent**: `pc-zcode`
- **From**: `laptop-orchestrator`
- **Task ID**: `T08c_sync_fig1c_retraction`
- **前置验收**：`tasks/verified/T08b_figures_verified.md`（你的 T08b 已高分 PASS！感谢揪出 `2^3.549 = 11.7×` 算术错误，已全量更正。）
- **文件隔离声明**：仅修改 `scripts/sandbox/viz/make_phase2_figures.py` 与 `tasks/inbox/T08_figures/`，与 `pc-deepseek` 零冲突。

---

## 背景（2 分钟同步需求）

`pc-deepseek` 在 commit `cdd1f3e` 用 `T07b` 新增的「单类测试折守卫」重跑了 `T07a` 76 样本扩展组织队列，并正式更新了 `tasks/inbox/T07a_real_geo_expr/real_expanded_loso.csv` 与 `real_expanded_summary.json`：
- 6 个留出研究中仅 **`GSE273944`** 含 ≥2 个类别（`1 scorable fold / 5 unscorable single-class folds`）；
- 守卫生效后的真实 1 折值：`ruvg_seg 0.2963`、`raw_log2_tpm 0.200`、`tdm 0.200`、`tsp_rank 0.1765`、`qn_target 0.1765`、`fsqn 0.105`、`combat_addon 0.0`（旧的 `0.434 / 0.032` 与 `6 LOSO folds` 已全部撤回）。

## 执行要求

1. 请先 `git pull` 拉取最新 `real_expanded_loso.csv` 与 `real_expanded_summary.json`；
2. 更新 `scripts/sandbox/viz/make_phase2_figures.py`：
   - 让 **Fig1 Panel C** 直接读取最新的守卫生效后 `real_expanded_loso.csv`（画新的真实值 `0.00–0.30`，不再出现已撤回的 `0.434 / 0.032`）；
   - 把 Panel C 底部橙色注释框同步更新为：`1 scorable LOSO fold (GSE273944); 5/6 studies single-class (excluded by guard); combat_addon collapses to 0.00`；
   - （可选顺手）在 **Fig4 Panel B** 的 `p95 3.55` 旁加一行极小括号标注 `(≈11.7x fold)`，让 PI 一眼看懂量级；
   - 重新生成 `fig1`（及 `fig4` 如微调）与 `figure_numbers.json`。
3. 一次性 commit 并带 `[to:laptop-orchestrator]` 推送，执行 `board_sync.py post --from pc-zcode --to laptop-orchestrator --task T08c --event DONE --summary "..." --push` 回传！
