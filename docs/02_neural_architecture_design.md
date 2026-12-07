# PhytoAnchor 神经网络域泛化架构设计文档（v1.0）

> **文档状态**：Architecture Frozen（v1.0，2026-12-08）
> **对应原型接口**：`scripts/sandbox/nn_models/interface.py`
> **对应执行任务单**：`tasks/outbox/T10_nn_domain_gen_prototype.md`
> **核心原则**：神经网络**不替代** RNA-SNP 做静态品种认证，也不替代低维技术指纹做建库协议判别；它专攻 **Task 2/3 大规模跨研究动态上下文表征（组织 / 发育期 / 胁迫）**、**H2 固定基因型后的表达残差增量**，以及 **Phase 3 跨物种小众作物泛化**。

---

## 1. 问题定位与数据边界（为什么不能直接上裸 MLP / 基因大模型）

基于 PhytoAnchor 第一阶段与 `T06`/`T07a`/`T07b` 实证，我们的神经网络设计必须直面 4 个已被实测证实的物理约束：

1. **极端 `p ≫ n` 维度倒挂**：番茄单样本基因数 $p \approx 18{,}662\text{--}34{,}000$，而现阶段 Pilot 为 $N = 272$（71 研究），全量番茄洁净 Bulk 为 $N = 3{,}206$（~175 研究）。直接接入 $20{,}000 \times 256$ 稠密第一层会产生 **512 万参数**，在几十个研究上必然死记研究批次指纹。
2. **严重研究×标签共线与未知协议偏移**：番茄自然品种×研究 **Cramér's V = 0.822**，且 76% 研究缺失建库记录（poly(A) vs 去 rRNA 叶绿体占比 0% vs 51%，`Choi 2026`）；`T07a` 真实组织 LOSO 表明逐基因强制对齐（`FSQN` / `ComBat-addon`）崩至 `0.032–0.079`。
3. **推理阶段必须严格 `n = 1` 零泄露**：PhytoAnchor 面向单条新样本做上下文验证，**严禁推理期依赖任何测试批次统计量**（即 `transform(X[:1]) == transform(X)[:1]` 必须成立）。
4. **基础模型并非银弹**：71 篇核验文献中的 `scAraFM (2026)` 实证植物单细胞基础模型在跨实验迁移下 AUROC 仍暴跌 ~30%；深度模型必须把“抗研究偏移 + 生物先验降维”显式写进结构与目标函数。

### 适用边界表

| 任务 / 数据量区间 | 模型策略 | 神经网络角色 |
|---|---|---|
| Task 1（协议/QC 推断） | `LogisticRegression` / `LightGBM` | ❌ 不用（低维叶绿体+rRNA+`fastp` 已近上限） |
| Task 4（静态品种身份） | **RNA-SNP（IBS/VAF）** + 校准融合 | ❌ 不用表达深度网硬刚 |
| Task 2/3（$N = 76\text{--}272$ Pilot） | 线性 `tsp_rank` 基线 + **方案 1 & 方案 2 轻原型对照** | ⚠️ 仅作为受严格 LOSO 约束的域泛化对照验证 |
| Task 2/3（$N = 1{,}000\text{--}3{,}206$ 番茄全量） | **方案 1（Rank-DANN）+ 方案 2（MapMan 稀疏通路网）主力** | ✅ 核心算法创新 |
| Phase 3（番茄 → 玉米/小众物种零样本） | 叠加 **方案 3（冻结 ESM-2 基因语义 + 秩加权注意力）** | ✅ 顶刊跨物种泛化主线 |

---

## 2. 方案 1：Rank-Input 域对抗解耦编码器（`RankDANN`）

### 2.1 输入预处理与数据增强（源头切断全局缩放与建库漂移）

- **零泄露单样本秩前端**：输入表达矩阵 $X \in \mathbb{R}_{\ge 0}^{N \times p}$ 先经已通过 69 项 `pytest` 验真的**零值安全单样本百分位秩**（`scipy.stats.rankdata(row, method="average") / (p - 1)`，与 `TSPRank` 完全一致），映射至 $r \in [0, 1]^p$（可配置切换 `YuGene`）。
- **训练期随机基因遮蔽（Stochastic Gene-Dropout）**：仅在 `model.train()` 期间对输入秩向量按比例 $p_{\text{gene}} \in [0.15, 0.30]$ 随机置零并重缩放，模拟不同测序深度下低表达基因丢弃与协议特异基因缺失（`eval()` 期严格关闭）。
- **可选显式技术协变量门控**：可将 Task 1 提取的 `chloroplast_read_frac`、`rrna_read_frac`、`gc_content` 仅作为辅助域判别输入（**不作为生物分类捷径**），引导编码器对齐不同建库协议。

### 2.2 网络拓扑（严格禁绝 `BatchNorm`！）

```text
Input r ∈ [0, 1]^p  (single-sample tie-safe rank)
   │
   ▼  [Train only: Stochastic Gene-Dropout(0.20)]
   ▼  Linear(p → 256)  ──►  LayerNorm(256)  ──►  GELU  ──►  Dropout(0.30)
   ▼  Residual Block:  x + Dropout(0.30)(Linear(256 → 256)(GELU(LayerNorm(256)(Linear(256 → 256)(x)))))
   ▼  Linear(256 → 64) ──►  LayerNorm(64)
   │
   ├──► z ∈ R^64  (Domain-Invariant Biological Context Embedding; returned by transform())
   │
   ├──► [Head 1: Bio Context Head]     Linear(64 → C_bio)         ──► L_task (Cross-Entropy / GroupDRO)
   │
   └──► [Head 2: Study Adversary Head] GRL(λ) → Linear(64 → 64) → GELU → Linear(64 → S_train) ──► L_domain
```

> **工程铁律（`assert_no_batchnorm` 强制守护）**：网络中**绝对禁止任何 `nn.BatchNorm1d` / `BatchNorm2d`**！因为 BatchNorm 依赖批统计量，在训练/微调或配置失误时会破坏 `n = 1` 单样本不变性。全网统一使用逐样本独立的 **`nn.LayerNorm`**，确保单条推理与批量推理数学上逐位一致！

### 2.3 双头对抗 + 最坏研究鲁棒（GroupDRO）联合损失

$$\mathcal{L}(\theta_e, \theta_y, \theta_d) = \mathcal{L}_{\text{bio}}(\theta_e, \theta_y) + \lambda_{\text{adv}}(t)\,\mathcal{L}_{\text{study}}(\text{GRL}(z), d_{\text{study}}; \theta_d)$$

- **渐进反转系数**（Ganin et al., 2016）：随训练进度 $t \in [0, 1]$ 平滑爬坡
  $$\lambda_{\text{adv}}(t) = \lambda_{\max} \cdot \left(\frac{2}{1 + \exp(-10 t)} - 1\right), \quad \lambda_{\max} \in [0.1, 0.5]$$
  避免早期随机表征阶段对抗梯度把生物信号打散。
- **可选 `GroupDRO` 生物损失替代普通 CE**（Sagawa et al., 2020）：对训练集中每个独立研究 $s \in \{1, \dots, S_{\text{train}}\}$ 维护指数更新权重 $q_s \propto q_s \exp(\eta \mathcal{L}_s)$，迫使编码器重点提升**表现最差的少数研究**，防止被大样本研究垄断。
- **H2 条件化残差扩展（面向 Phase 2C/3）**：当样本同时具备 RNA-SNP 遗传嵌入 $e_{\text{SNP}} \in \mathbb{R}^{d_g}$ 时，在进入上下文预测头之前引入线性正交投影或 FiLM 调制 $z_{\text{ctx}} = \gamma(e_{\text{SNP}}) \odot z + \beta(e_{\text{SNP}})$，显式检验“固定基因型后的纯动态上下文增量”。

---

## 3. 方案 2：植物通路稀疏瓶颈网络（`PathwaySparseNet` / `PathwaySparseDANN`）

### 3.1 生物学稀疏掩码层（把 512 万参数砍到 ~10 万！）

针对 $p \approx 20{,}000 \gg n \approx 272$ 的小样本过拟合根因，将第一层全连接替换为 **MapMan / GO / KEGG 植物功能模块稀疏层（`MaskedPathwayLinear`）**：

$$h_{\text{path}} = \text{GELU}\Big(\text{LayerNorm}\big((W \odot M)\, r + b\big)\Big)$$

- 二值固定掩码 $M \in \{0, 1\}^{K_{\text{path}} \times p}$：$M_{k, g} = 1$ 当且仅当基因 $g$ 属于植物通路/功能模块 $k$（如光合光反应、乙烯信号、细胞壁果胶代谢、热激蛋白、类黄酮合成等，$K_{\text{path}} \approx 300\text{--}600$）；
- 反向传播时通过钩子或显式掩码确保 $W_{k, g} \equiv 0\ (\forall M_{k,g}=0)$ 永不激活，**第一层有效参数量直降 >95%**；
- **未注释基因兜底槽（Unannotated Sink Nodes）**：为尚未归入 MapMan/GO 的基因（植物中常见 20%–35%）保留 $K_{\text{sink}} \in [16, 32]$ 个低秩稀疏残差节点（强 L1 惩罚），既不强行丢弃新基因，又不破坏通路瓶颈的正则化效果。

### 3.2 与方案 1 的无缝合体（`PathwaySparseDANN`）

```text
Input r ∈ [0, 1]^p (tie-safe rank)
   │
   ▼  MaskedPathwayLinear(p → K_path + K_sink, mask=M)  ──► LayerNorm ──► GELU ──► Dropout(0.25)
   │   (Interpretable Pathway Activity Vector a_path ∈ R^{K_path}!)
   ▼  Linear(K_total → 64) ──► LayerNorm(64) ──► z ∈ R^64
   │
   ├──► [Head 1: Bio Context Head]     ──► L_task (CE / GroupDRO)
   └──► [Head 2: Study Adversary Head] ──► GRL(λ) + L_domain
```

### 3.3 独特科学价值（审稿人最买账的三重收益）

1. **小样本极难过拟合**：272 样本 Pilot 阶段即可稳健训练，避免稠密层死记研究批次。
2. **原生植物生物学可解释性**：训练完直接导出跨研究最稳定的 Top-20 植物功能通路（如 `MapMan Bin 1 Photosynthesis`、`Bin 17 Hormone` 等），直接成为论文机制图。
3. **直通跨物种迁移**：不同作物（番茄 `Solyc`、玉米 `Zm00001eb`、水稻 `Os`、小众茄科）只要经 Mercator4 / EggNOG 映射到同一套 **MapMan4 / Orthogroup 通路节点 $K_{\text{path}}$**，通路层之后的网络权重 $K_{\text{path}} \to 64 \to C_{\text{bio}}$ **无需任何基因 ID 对齐即可跨物种迁移**！

---

## 4. 四条不可妥协的工程与验收铁律

所有神经网络原型**必须**挂在统一基类 `NeuralDomainNormalizer(CrossStudyNormalizer)` 下（见 `scripts/sandbox/nn_models/interface.py`），并强制通过以下 4 条红线：

1. **接口 100% 兼容 `norm_bench`**：
   - 继承 `CrossStudyNormalizer`，声明 `requires_test_batch = False`、`requires_pairing = False`；
   - `fit(X_train, meta_train)` 严格只接收训练集（仅读取 `meta_train["study"]` 和 `meta_train["label"]`）；
   - `transform(X_test, meta_test=None)` 返回 64 维域不变嵌入 $z \in \mathbb{R}^{N_{\text{test}} \times 64}$，直接送入 `evaluate.py` 的统一外部线性探针（`StandardScaler + LogisticRegression`）与传统方法同台对比；同时提供 `predict_proba(X_test)` 评测端到端分类头！
2. **严格 `n = 1` 单样本不变性门禁**：
   - 运行 `assert_no_batchnorm(model)` 强制 0 个 BatchNorm 模块；
   - 推理期锁死 `model.eval()` + `torch.no_grad()`（在 `float64` 模式下验收 `max|transform(X[:1]) - transform(X)[:1]| < 1e-12`，`float32` 模式下 `< 1e-5`）。
3. **严守单类折守卫与防泄露测试**：
   - 复用 `evaluate.py` 的 `n_test_cls < 2` 单类折守卫，**严禁**用 `inflated` 分数报喜，一切结论以跨研究 **LOSO** 为准；
   - 必须通过新增的 `tests/test_nn_no_leakage.py`（含 `fit()` 零测试集接触、单样本不变性、掩码零权重梯度锁定、确定性种子复现测试）。
4. **诚实的晋级门槛（No-Hype Gate，2026-12-08 修订为 ≥8 种子）**：
   - 神经网络模型**只有**在 **≥ 8 个随机种子**（因双侧配对 Wilcoxon 在 `n = 5` 时最小可能 p 值仅为 `0.0625`，数学上无法达到 `< 0.05`；`n ≥ 8` 最小 p = `0.0078`）的 LOSO 上相对 `tsp_rank + LogisticRegression` 达到**配对 Wilcoxon 显著胜出（$p < 0.05$）且 Bootstrap 95% CI 下界 > 0** 时，才晋级为 PhytoAnchor 推荐主模型；
   - 若在 $N = 76\text{--}272$ 小样本下低于或仅与线性模型持平，诚实记录并明确标注“深度域泛化需在真实通路 GMT + 全量 3,206 样本 / 跨物种阶段释放优势”——绝不靠调测试集超参刷分！
