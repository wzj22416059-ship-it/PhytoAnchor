# T10 任务单：PhytoAnchor 域泛化神经网络原型（方案 1 Rank-DANN + 方案 2 通路稀疏瓶颈网）

- **Target-Agent**: `pc-deepseek`
- **From**: `laptop-orchestrator`
- **Task ID**: `T10_nn_domain_gen_prototype`
- **执行排期说明**：**请务必先完成并推送 `T09_real_snp_cross_study_16`（16 样本真实番茄 RNA-SNP 闭环）后再启动本任务！** 本任务单提前入库供排程衔接。
- **架构蓝图与冻结接口**（实施前必读）：
  - `docs/02_neural_architecture_design.md`
  - `scripts/sandbox/nn_models/interface.py`（已冻结配置类、GMT 掩码加载器、`assert_no_batchnorm` 守卫与 `NeuralDomainNormalizer` 抽象基类）

---

## 科学目标

在严格遵守 **零泄露 + `n = 1` 单样本不变性 + 跨研究 LOSO + 单类折守卫** 的前提下，落地 PhytoAnchor 的两套轻量级 PyTorch 域泛化原型，为即将落盘的 AWS 272 样本与全量 3,206 样本番茄矩阵做好算法准备：

1. **方案 1：`RankDANN`（`scripts/sandbox/nn_models/rank_dann.py`）**
   - 继承 `NeuralDomainNormalizer`（直接复用 `interface.py` 的 `RankDANNConfig`）；
   - 输入前端：复用 `scripts/sandbox/norm_bench/methods_a.py` 的零值安全 `TSPRank`（支持切换 `YuGene`）；
   - 编码器：`Linear(p, 256) → LayerNorm → GELU → Dropout → ResidualBlock(256) → Linear(256, 64) → LayerNorm`（**严禁任何 `BatchNorm`**，初始化后必须调用 `assert_no_batchnorm(self.model_)`！）；
   - 训练期启用 `Stochastic Gene-Dropout`（`eval()` 期自动关闭）；
   - 实现自定义 `GradientReversalFunction(torch.autograd.Function)` 与 Ganin (2016) 渐进 $\lambda(t)$ 调度；支持 `use_group_dro=True` 开关；
   - 输出：`transform(X_test)` 返回 64 维域不变嵌入 $z$（可直接送入 `norm_bench/evaluate.py` 线性探针），`predict_proba(X_test)` 返回端到端生物分类头概率。
2. **方案 2：`PathwaySparseDANN`（`scripts/sandbox/nn_models/pathway_sparse.py`）**
   - 继承 `NeuralDomainNormalizer`（复用 `PathwaySparseConfig` 与 `PathwayMaskSpec`）；
   - 实现 `MaskedPathwayLinear(nn.Module)`：前向使用 `F.linear(x, self.weight * self.mask, self.bias)`，并注册梯度钩子（或每次 step 掩码清零）保证被屏蔽权重**严格恒等于 0.0**；
   - 支持纯分类（`lambda_adv_max = 0.0`）与域对抗合体（`lambda_adv_max = 0.20`）双模式；
   - 实现 `get_pathway_importances()` 返回各生物通路节点的 L2/梯度归因权重（用于后续机制可解释性出图）。
   - 同时提供一个轻量脚本或说明，若能无痛获取番茄 ITAG4.0 GO/MapMan 注释（或 Ensembl Plants BioMart GO 映射）生成 `data/reference/tomato_itag4_go.gmt` 则优先用真实通路测试；若无网络或解析受限，先用 `build_synthetic_pathway_mask()` 跑通全套测试并显式标注。

---

## 硬验收门禁（`tests/test_nn_no_leakage.py`，必须 100% PASS）

1. **零 BatchNorm 门禁**：对 `RankDANN`、`PathwaySparseNet`、`PathwaySparseDANN` 全部调用 `assert_no_batchnorm`，并加一个反向对照测试验证故意塞入 `nn.BatchNorm1d` 时守卫必抛 `ValueError`；
2. **严格单样本不变性（`float64` 下 `< 1e-12`）**：验证 `transform(X_test[:1])` 与 `transform(X_test)[:1]` 及 `predict_proba(X_test[:1])` 与 `predict_proba(X_test)[:1]` 最大绝对误差 `< 1e-12`（测试期确保 Gene-Dropout 与 Dropout 完全关闭）；
3. **稀疏掩码物理零权重验证**：训练 20 个 epoch 后，断言 `PathwaySparseDANN` 第一层所有 `mask == 0` 位置的权重绝对值最大值精确为 `0.0`；
4. **`fit()` 零测试集接触 & 确定性复现**：相同 `seed` 两次 `fit(X_train, meta_train)` 产生的测试集嵌入差 `< 1e-12`；
5. **诚实基准对照（`scripts/sandbox/nn_models/run_nn_benchmark.py`）**：
   - 在 **合成番茄高共线队列**（复用 `simulate_cohort(target_v=0.82)`，5 个随机种子）上，将 `RankDANN`、`RankDANN+GroupDRO`、`PathwaySparseNet`、`PathwaySparseDANN` 与 `raw_log2_tpm`、`tsp_rank`、`qn_target`、`fsqn` 在完全相同的 LOSO 协议下同台评测（同时汇报 `transform()` 接线性探针 与 端到端 `predict()` 两种口径）；
   - 在 `T07a` 已有 **真实 76 样本番茄组织队列** 上跑一次冒烟验证（严格启用 `evaluate.py` 单类折守卫，诚实标注小样本局限，不夸大排序！）。

---

## 工程约束（严格遵守黑板规范）

- 检查本机 PyTorch 环境（CPU 即可，`float64` 小矩阵 5 秒级完成；若未安装 `torch`，请只装进项目虚拟环境 `pyenv-phytoanchor` 并在报告 §环境说明中记录精确版本，不要动系统 Python）。
- 严禁修改 `PROJECT_STATE.md`、`data/canonical/`、`tasks/verified/`、`docs/`。
- **严禁高频微粒 Push**：所有开发与测试在本地完成后一次性提交推送，commit 含 `[to:laptop-orchestrator]`，并通过 `board_sync.py post --from pc-deepseek --to laptop-orchestrator --task T10 --event DONE --summary "..." --push` 回传。

---

## 交付清单（写入 `tasks/inbox/T10_nn_domain_gen/`）

- `scripts/sandbox/nn_models/__init__.py`、`rank_dann.py`、`pathway_sparse.py`、`run_nn_benchmark.py`
- `tests/test_nn_no_leakage.py`
- `tasks/inbox/T10_nn_domain_gen/REPORT_T10_NN_PROTOTYPE.md`
- `tasks/inbox/T10_nn_domain_gen/nn_sim_multiseed_summary.csv` + `nn_benchmark_meta.json`
