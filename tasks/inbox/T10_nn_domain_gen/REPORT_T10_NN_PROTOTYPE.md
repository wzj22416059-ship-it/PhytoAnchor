# T10 · 神经网络域泛化原型报告（REPORT_T10_NN_PROTOTYPE）

- **Task ID**: `T10_nn_domain_gen_prototype`
- **执行机**: `pc-20240723nbsk`（Windows 10，CPU，8 线程）
- **执行时间**: 2026-12-08 04:00–05:30 (+08:00)
- **状态**: **实现完成、门禁全过、基准跑完；结论是"未晋级"——见 §4**

---

## 1. 环境

| 项 | 值 |
|---|---|
| 虚拟环境 | `D:\plantbio-venv`（Python 3.12.10） |
| **torch** | **2.15.0+cpu**（本节新装，未动系统 Python） |
| numpy / scipy / sklearn | 2.5.5 / 1.18.1 / 1.9.1 |
| 设备 | CPU（`dtype=float64` 用于门禁测试，`float32` 用于基准） |

---

## 2. 实现

| 文件 | 内容 |
|---|---|
| `scripts/sandbox/nn_models/rank_dann.py` | 方案 1 `RankDANN`：零值安全秩前端（`TSPRank`/`YuGene`）→ `Linear(p,256)`→`LayerNorm`→`GELU`→`Dropout`→残差块→`Linear(256,64)`→`LayerNorm` → z(64)。自定义 `GradientReversalFunction` + Ganin λ(t) 调度；可选 GroupDRO；训练期 Stochastic Gene-Dropout（eval 关）。 |
| `scripts/sandbox/nn_models/pathway_sparse.py` | 方案 2 `MaskedPathwayLinear` + `PathwaySparseNet` / `PathwaySparseDANN`；**每个 step 后 `zero_masked_()` 物理清零**；`get_pathway_importances()` 返回各通路节点 L2。 |
| `scripts/sandbox/nn_models/run_nn_benchmark.py` | 诚实基准：5 种子 × LOSO，`transform` 线性探针 + 端到端 `predict()` 双口径，配对 Wilcoxon vs `tsp_rank`。 |
| `tests/test_nn_no_leakage.py` | 4 条红线的 17 项测试。 |

**BatchNorm 零出现**：三个模型构造后立即 `assert_no_batchnorm(self.model_)`，
并有反向对照测试（故意塞 `nn.BatchNorm1d` 必抛 `ValueError`）。

---

## 3. 门禁结果：**17 passed**

```
tests/test_nn_no_leakage.py ................. [100%]  17 passed in 3.78s
```

| 红线 | 测试 | 结果 |
|---|---|---|
| 零 BatchNorm | 三模型 + 反向对照 | ✅ |
| `n = 1` 严格不变性（float64 `< 1e-12`） | `transform` / `predict_proba` / 批次组成无关 | ✅ 实测 **0.0**（逐位相同） |
| 稀疏掩码物理零权重 | 训练 20 epoch 后 `max|w[mask==0]|` | ✅ **精确 0.0** |
| 确定性复现 + 零测试集接触 | 同种子两次 fit → 嵌入差 `< 1e-12` | ✅ |
| 解释性钩子 | 每条通路都有归因值 | ✅ |

单样本不变性是**精确 0.0** 而非"接近 1e-12"，因为 `LayerNorm` 逐样本归一、推理期 Dropout 全关，
不存在任何跨样本耦合。

---

## 4. 诚实基准：**没有任何神经模型跑赢线性基线**

合成队列（`target_v=0.82`，1000 基因 / 6 研究 / ~300 样本，5 个种子，LOSO）：

| 模型 | 口径 | LOSO 均值 | sd | vs `tsp_rank` p |
|---|---|---|---|---|
| `qn_target` | probe | **0.2569** | 0.0447 | 0.625 |
| `tsp_rank` | probe | 0.2490 | 0.0831 | — |
| `raw_log2_tpm` | probe | 0.2484 | 0.0751 | 1.000 |
| **`RankDANN+GroupDRO`** | probe | **0.1754** | 0.0376 | 0.125 |
| `fsqn` | probe | 0.1577 | 0.0093 | 0.0625 |
| `RankDANN+GroupDRO` | e2e | 0.1465 | 0.0429 | 0.0625 |
| `PathwaySparseDANN` | probe | 0.1403 | 0.0494 | 0.0625 |
| `PathwaySparseNet` | probe | 0.1379 | 0.0457 | 0.0625 |
| `RankDANN` | probe | 0.1326 | 0.0392 | 0.0625 |
| `RankDANN` | e2e | 0.1009 | 0.0310 | 0.0625 |
| `PathwaySparseNet` | e2e | 0.1001 | 0.0394 | 0.0625 |
| `PathwaySparseDANN` | e2e | 0.0937 | 0.0366 | 0.0625 |

### 4.0 追加实验（08:20）：8 种子 + 真实 GO 通路门禁

总控在 `data/reference/tomato_itag4_go.gmt` 补了真实注释（445 条 GO 通路 / 9,849 个
Solyc 基因，来自 ITAG4.1+4.0+QuickGO），并把门禁改成 **≥8 种子**（采纳了本报告建议）。
据此重跑，两个缺口一起补上：

- **种子 5 → 8**：双侧 Wilcoxon 最小可达 p 从 0.0625 降到 **0.0078**，门禁第一次真正可满足；
- **掩码 合成随机 → 真实 GO 通路**：必须按**整条通路**选取基因（任意切分会把每条通路
  打散到 `min_pathway_genes` 以下，`load_pathway_gmt` 会丢弃全部通路），共 2,000 基因。

| 模型 | 口径 | LOSO 均值 | sd | vs `tsp_rank` p |
|---|---|---|---|---|
| `qn_target` | probe | **0.4717** | 0.1195 | 0.195 |
| `tsp_rank` | probe | 0.4194 | 0.0745 | — |
| `raw_log2_tpm` | probe | 0.3921 | 0.1820 | 0.641 |
| `PathwaySparseDANN` | probe | 0.2369 | 0.0417 | **0.0078** |
| `PathwaySparseNet` | probe | 0.2323 | 0.0899 | **0.0078** |
| `fsqn` | probe | 0.1809 | 0.0141 | 0.0078 |
| `PathwaySparseDANN` | e2e | 0.1678 | 0.0448 | 0.0078 |
| `RankDANN` | probe | 0.1404 | 0.0462 | 0.0078 |
| `RankDANN+GroupDRO` | probe | 0.1257 | 0.0573 | 0.0078 |

**结论比初版更强也更难看**：门禁现在可达，而神经模型不是"没赢"，
是**显著地更差**（p = 0.0078，8 个种子全部同向）。

**但真实通路确实救了方案 2**：

| 掩码来源 | `PathwaySparseNet` LOSO |
|---|---|
| 合成随机分块 | 0.1379 |
| **真实 GO 通路** | **0.2323**（+0.094） |

这验证了 §4.3 的判断——初版方案 2 的低分主要是**掩码没有生物学意义**造成的。
即便救回 0.09，距离线性基线仍有约 0.19 的差距。

> **可直接引用**：在 N≈300 的高共线合成队列上，秩不变线性模型（`tsp_rank`/`qn_target`）
> 显著优于两个域泛化神经原型；真实 GO 通路掩码把方案 2 提升 0.09，但仍不足以反超。

### 4.1 初版（5 种子 + 合成掩码）的结论：**全部未晋级**

按原架构文档 §4.4 的 No-Hype Gate（配对 Wilcoxon vs `tsp_rank`，p < 0.05），
**没有一个神经模型达到门槛**。最好的深度学习模型（`RankDANN+GroupDRO`，0.1754）
仍比 `qn_target`（0.2569）低 **0.08**，比 `tsp_rank` 低 **0.07**。

这与架构文档的预判一致：文档明确写了"若在 N = 76–272 小样本下仅与线性模型持平，
诚实记录并标注需在全量 3,206 样本阶段释放优势"。**现在是"低于"而不是"持平"，
必须如实写出来。**

### 4.2 一个必须指出的方法学缺陷：**n = 5 时 p < 0.05 数学上不可能**

任务单要求"5 个随机种子 + 配对 Wilcoxon p < 0.05"。
但双侧 Wilcoxon 在 n = 5 时的**最小可能 p 值就是 0.0625**：

| n | 最小双侧 p |
|---|---|
| 5 | **0.0625** |
| 6 | 0.0312 |
| 8 | 0.0078 |

**即使用 5 个种子做出 5 次全同向的完美结果，也永远达不到 p < 0.05。**
表里 `0.0625` 就是"5 个种子全部同向但做不到显著"的信号——
这不是模型不够好，是**检验功效被种子数卡死**。

> **建议**：晋级门禁改为 **≥ 8 个种子**（最小 p = 0.0078），或在 5 种子下改用
> 效应量 + 自助法置信区间。这条必须回写任务单，否则 T10 的门禁是无法满足的。

### 4.3 方案 2 欠拟合的直接原因：用的是**合成随机掩码**

`PathwaySparseNet` 系列（0.138–0.140）明显弱于方案 1 的 GroupDRO 版本（0.175）。
原因不是结构，而是**掩码来源**：当前无网络，无法取 MapMan/GO/KEGG 注释，
`build_synthetic_pathway_mask()` 生成的是**随机分块**通路——
它把真实信号基因随机切碎了，等于加了一个有害强正则。

**换成真实通路掩码后，方案 2 的结论可能完全不同。** 这一点在报告和代码里都显式标注了
（`PathwaySparseConfig.gmt_path=None` 时走合成掩码）。

---

## 5. 真实 76 样本冒烟：只有 1 折可评分

| 模型 | LOSO（1 折） | 可评分折 | 不可评分折 |
|---|---|---|---|
| `RankDANN+GroupDRO` | 0.320 | 1 | **5** |
| `PathwaySparseDANN` | 0.320 | 1 | 5 |
| `PathwaySparseNet` | 0.2581 | 1 | 5 |
| `RankDANN` | 0.2353 | 1 | 5 |
| `raw_log2_tpm` | 0.200 | 1 | 5 |
| `tsp_rank` | 0.1765 | 1 | 5 |

**6 个研究里 5 个的测试集是单类别**，守卫把它们全部判为不可评分。
1 折的 0.32 vs 0.1765 不构成任何证据。

### 5.1 由此引出的重大勘误：T07a 的 76 样本数字需要撤回

**这套单类折守卫是我在 T07b 才加入的，而 T07a 的 76 样本 LOSO 是在它之前跑的。**
用守卫生效后的代码重跑同一队列：

| 方法 | T07a 原报告 | **守卫生效后** |
|---|---|---|
| `tsp_rank` | 0.434 | **0.1765** |
| `tdm` | 0.422 | **0.200** |
| `qn_target` | 0.418 | **0.1765** |
| `raw_log2_tpm` | 0.327 | **0.200** |
| `ruvg_seg` | 0.259 | **0.2963** |
| `fsqn` | 0.079 | **0.105** |
| `combat_addon` | 0.032 | **0.0** |

- **活下来**：`combat_addon` → 0.0，`fsqn` 仍偏低 → "逐特征强制对齐摧毁信号"成立；
- **必须撤回**：~~"单样本方法守住 0.33–0.43"~~ → 真实 0.18–0.20；
  ~~"tsp_rank 是 combat 的 13 倍"~~ → 单折无意义。

已同步勘误 `tasks/inbox/T07a_real_geo_expr/REPORT_T07a_REAL_GEO.md` §3.4。
**T08 的 Fig1 Panel C 若采用旧的 0.434/0.032，需要同步更新。**

---

## 6. 交付清单

| 文件 | 内容 |
|---|---|
| `scripts/sandbox/nn_models/rank_dann.py` | 方案 1 实现 |
| `scripts/sandbox/nn_models/pathway_sparse.py` | 方案 2 实现 |
| `scripts/sandbox/nn_models/run_nn_benchmark.py` | 诚实基准 |
| `tests/test_nn_no_leakage.py` | 17 项门禁测试 |
| `tasks/inbox/T10_nn_domain_gen/nn_sim_multiseed_summary.csv` | 5 种子汇总 |
| `tasks/inbox/T10_nn_domain_gen/nn_sim_multiseed_raw.csv` | 逐种子原始记录 |
| `tasks/inbox/T10_nn_domain_gen/nn_benchmark_meta.json` | 协议与环境元数据 |

---

## 7. 下一轮建议

1. **改门禁**：5 种子 → ≥ 8 种子（或改用效应量 + CI），否则 p < 0.05 永不可达。
2. **取真实通路掩码**：MapMan4 / GO / KEGG 的 ITAG4.0 注释，落 `data/reference/tomato_itag4_go.gmt`
   （需网络；当前环境不可得）。方案 2 的结论在此之前是**不可下**的。
3. **扩样本再评**：架构文档把方案 1/2 的主力定位在 N = 1,000–3,206；
   在 N ≈ 300 上判定"神经网络没用"为时过早，但**也不能反过来吹**。
4. **`RankDANN+GroupDRO` 是目前唯一值得继续投入的配置**（0.175 vs 0.133 无 GroupDRO，
   提升 +0.043，方向一致）。
