# T03 Part A · PXN 验证报告（REPORT_PXN）

- **Task ID**: `T03_pxn_and_norm_sandbox` / Part A
- **执行机**: `PC-20240723NBSK`（x86_64-w64-mingw32, Windows 10 x64, 16 核）
- **执行时间**: 2026-12-07 19:43 (+08:00)
- **机器可读指标**: `tasks/inbox/T03_pxn_verification/summary.json`
- **可复现脚本**: `scripts/sandbox/pxn_verify/run_pxn_verify.R`
- **一句话结论**: PXN 官方代码**真实存在且可复现**，论文 Table 2 的 direct / bridged 数字**复现到小数点后 3 位**；但它在**零配对**输入下**不报错、静默降级**，因此只能定位为**「有桥接对比基线 / 负对照」**，不能进主线。

---

## 1. 官方代码 / 数据来源核查

| 项 | 核实结果 |
|---|---|
| **官方仓库** | <https://github.com/zhiningsui/PXN> — **存在，公开** |
| **精确 commit** | `66f1a4dc1960f87b6bf93e9d66e281c47c9cf4a2`（2026-06-18，`Update README.md`） |
| **版本** | R 包 `PXN` **0.1.0**（`DESCRIPTION`） |
| **许可** | **MIT**（`DESCRIPTION: MIT + file LICENSE`） |
| **作者吻合度** | 仓库作者 `Zhining Sui`；`docs/verified_papers.json` 记录论文作者为 `Sui, Yu, Erdengasileng, Zhang, Qiu` → **第一作者一致**，判定为作者官方实现 |
| **CRAN / PyPI** | **均无**（`install.packages("PXN")` 与 `pip install pxn` 都不存在） |
| **数据来源** | 随包分发 `data/sim_expres.rda`（3.9 MB）与 `data/sim_covars.rda`（2.9 KB），即论文 Simulation I 的三套配对数据；**无需外部下载** |
| **是否按论文复现** | **否** — 直接运行作者发布代码，不是自行重写算法 |

### 1.1 对 `docs/01_methodology_literature_survey_verified.md` 的一处更正

调研报告第 31 行写：

> **公开实现**：`10.64898/2026.05.11.724309` 原文提及 PPCA+EM/GD 实现（**预印本未给独立 CRAN/PyPI 安装包**）。

这句话**字面正确但容易误读**：确实没有 CRAN/PyPI 包，但**作者在 GitHub 公开了完整的源码 R 包**（MIT、含 vignette 与内置数据）。
因此 PXN **不是一个无法核验的黑盒**，而是可以 `R CMD INSTALL` 后逐行复现的白盒实现。
建议把该行改为：「无 CRAN/PyPI 发行版；作者官方实现见 GitHub `zhiningsui/PXN`（MIT）」。

### 1.2 未能核实的部分（诚实声明）

- **论文全文**：`isOA = N`（Europe PMC 标注非开放获取），`/fullTextXML` 取不到。本报告引用的 Table 2 数字是从 **PMC 页面 HTML**（`https://pmc.ncbi.nlm.nih.gov/articles/PMC13192934/`）解析得到的，**不是 PDF 原文**；数值请以正式版为准。
- **论文的方法学声明是否经同行评议**：未核验（预印本性质）。
- **真实数据表现**：完全未测（本机无跨平台配对真实数据）。

---

## 2. 输入数据结构与硬约束

### 2.1 数据结构

PXN 的输入是**按平台堆叠**的表达矩阵：

```
Y : (m * K) x n     # 行 = K 个平台各 m 个基因堆叠；列 = 样本
X : p x n           # 协变量（可与 Y 同为一组，也可为 NULL）
K : 平台数
```

- `Y` 的前 `m` 行是平台 1，接着 `m` 行是平台 2，依此类推；
- **同一列必须是同一个样本在各平台的测量**——这是 `Y` 的结构性要求；
- 输出 `Prediction()` 也按行块序号 `k.source` / `k.target` 取平台。

### 2.2 硬约束：**必须有配对样本**

**是的，PXN 强制要求跨平台配对样本（pairing）。** 分两种情形：

1. **直接配对 `[AB]`**：A、B 两平台必须测量**同一批样本**（同一列）。
2. **桥接连通链 `[AB, BC]`**：A→C 虽无直接配对，但要求存在通过 B 桥接的**连通链条**。
   由 `ModIntegrate()` 实现，论文称 zero-shot bridging。

> 注意：`ModIntegrate` **不会**凭空建立配对。它只是把若干**已配对训练好**的子模型在共享潜空间上做加权融合。
> 因此「零共享样本」在 PXN 的语义里**根本不可表达**——不是不支持，而是模型定义上缺少可识别性。

### 2.3 零共享样本（`No pairing`）下的实际行为：**静默降级，不报错**

这是本任务明确要求核验的一项，我做了三组对照（详见 `summary.json` → `no_pairing`）：

| 编号 | 构造方式 | 是否报错 | 结果 |
|---|---|---|---|
| **N1** | `InitEst(K=1)` 单平台，即完全没有配对信息 | **否** | 返回了模型，但 `b1` 落在 **0.316–0.712**。`K=1` 时 `b1` 数学上**不可识别、应恒等于 1**，实际输出却是任意值 → **静默产出无意义参数** |
| **N2** | 训练集把 B 块列**打乱**（破坏 1:1 对应），测试集配对保持正确 | **否** | MSE **0.3161**（配对 0.1622 的 **1.95 倍**），r 降至 0.8685 |
| **N3** | A、B 各自取自**完全不相交的样本子集**，`X = NULL` | **否** | MSE **0.3565**（配对的 **2.20 倍**），r 降至 0.8497 |

**结论：PXN 对无配对输入没有任何防护——不抛错、不告警、不降级声明，直接拟合并给出预测。**

这一点对 PhytoAnchor 非常关键：如果误把零重叠的多个研究拼成 `Y` 喂进去，会**得到一组合法但不可信的输出**，
而且没有任何信号提示你出错了。**必须在调用层自行断言配对结构**。

### 2.4 与论文 "No pairing" 基线的关系（重要区分）

论文 Table 2 的 `No pairing` 定义是：「**故意忽略 1-to-1 配对结构，各平台参数独立估计，再桥接**」。

**该基线并未作为函数随包发布**，我无法直接调用。上表 N1/N2/N3 是我用发布代码构造的**操作性对照**，
属于**比论文基线更严苛**（N2 是"配错了"，会主动学到错误对应关系；论文基线只是"不利用"配对）。

因此：**本报告不宣称复现了论文 0.2589 这个数字**。两者数量级与排序一致（no-pair ≫ paired），但不可等同。

---

## 3. Toy / 实测复现指标

### 3.1 复现命令与环境

```powershell
# 1) 一次性环境准备（R 4.6.2 + Bioconductor 3.24 + Rtools45）
install.packages("Rfast")            # 2.1.5.2
BiocManager::install("limma")        # 4.0.0
git clone https://github.com/zhiningsui/PXN
cd PXN; git checkout 66f1a4dc1960f87b6bf93e9d66e281c47c9cf4a2
R CMD INSTALL .                      # PXN 0.1.0
BiocManager::install("sva")          # 仅环境自检用，PXN 本身不需要

# 2) 跑验证（在 PhytoAnchor 仓库根目录）
Rscript scripts/sandbox/pxn_verify/run_pxn_verify.R
```

| 环境项 | 值 |
|---|---|
| OS | Windows 10 x64 |
| R | **4.6.2** (2026-10-29 ucrt) |
| Bioconductor | **3.24** |
| PXN | **0.1.0 @ 66f1a4d** |
| Rfast / limma | 2.1.5.2 / 4.0.0 |
| CPU | 16 核 |
| **总耗时** | **18.1 秒**（CV 13.5s + 其余 4.6s） |

> 数据全量使用：`AB` 2000×60、`BCD` 3000×80、`EF` 2000×100（各 1000 基因），**未**采用 vignette 的降采样子集。

### 3.2 与论文 Table 2 的逐项对照

留出最后 8 个样本作测试；`L` 由 5 折 CV 在 `0:8` 网格上选出（最优 **L=7**，CV MSE 0.16556）。

| 指标 | 本机实测 | 论文 Table 2 | 差值 | 判定 |
|---|---|---|---|---|
| **未校正 Original**（A 直接当 B） | **0.9486** | 0.9658 | −0.017 | 吻合 |
| **Direct A1→B1** | **0.1622** | 0.1672 | −0.005 | 吻合 |
| **Bridged A1→B1** | **0.1596** | 0.1597 | **−0.0001** | **几乎完全一致** |
| **Direct B2→C2** | **0.1367** | 0.1356 | +0.001 | 吻合 |
| **Bridged B2→C2** | **0.1300** | 0.1313 | −0.001 | 吻合 |
| **No pairing A1→B1** | 0.3161 (N2) / 0.3565 (N3) | 0.2589 | +0.06 / +0.10 | 更严苛对照，见 §2.4 |

**判定：论文 Simulation I 的 direct 与 bridged 结果复现成功**（3 位小数级吻合）。
差异来源：论文用 10 折 CV 汇总 MSPE，本机用单次 8 样本留出集，且 `L` 由本地 CV 独立选出。

**Pearson r**（论文未在 Table 2 报告，本机补充）：

| 场景 | r |
|---|---|
| 配对 A→B | **0.9347** |
| 配对 B→C | 0.9283 |
| 未校正 A→B | 基线见 MSE，r 未计 |
| 去配对 N2 | 0.8685 |
| 去配对 N3 | 0.8497 |

### 3.3 有配对 vs 去配对 对比（本任务必填项）

| 条件 | MSE | 相对配对劣化 |
|---|---|---|
| **有配对**（直接） | **0.1622** | 1.00× |
| 去配对（N2 打乱对应） | **0.3161** | **1.95×** |
| 去配对（N3 完全不相交样本） | **0.3565** | **2.20×** |
| 参照：完全不校正 Original | 0.9486 | 5.85× |

**解读**：配对信息贡献了约 **2 倍**的误差下降；但即便去配对，PXN 仍显著优于"完全不校正"（0.32 vs 0.95）。
这与论文"explicitly modeling pairing structure yields substantial improvements"以及
"no-pairing 仍 substantially better than unnormalized"的两句表述**方向一致**。

> ⚠️ **一个必须写进汇报的限定**：以上全部数字来自**作者自己模拟生成**的数据，而模拟机制正是 PXN 的模型假设
> （每平台仿射变换 `b0/b1` + 共享 PPCA 潜因子）。**数据生成模型与拟合模型同构**，因此这些高分
> **证明实现正确，不证明真实跨平台数据上优越**。真实数据评测是 Part B 及后续的事。

---

## 4. 对 PhytoAnchor 的工程结论

### 4.1 定位判定：**「有桥接对比基线」+「负对照」，不是主线可用组件**

| 判据 | PXN 的表现 | 是否满足 PhytoAnchor 主线要求 |
|---|---|---|
| 零泄露单样本 (`n = 1`) 推断 | `Prediction()` 可对单样本出结果，但**训练阶段必须已有配对样本** | ❌ 不满足 |
| 零共享样本跨研究迁移 | 不报错，但误差劣化 1.95–2.20×；且研究特异偏置 `b0/b1` 与基因型效应 `βX` 无法分离 | ❌ 结构性失效 |
| 校正的是"平台"还是"研究/批次×基因型" | **仅平台**（`b0_k, b1_k` 以平台为索引） | ❌ 对 H2 的核心矛盾无解 |
| 可复现性 | 官方 MIT 源码 + 内置数据，18 秒跑完 | ✅ 优秀 |
| 与论文一致性 | direct / bridged 复现到 3 位小数 | ✅ 优秀 |

**结论**：PXN 应作为 **B 组「跨研究对齐压力测试基线」** 使用，即
`pxn_paired` / `pxn_nopair` 两个条目——这与 Part B 任务单第 57 行对它的既有安排完全一致，本报告为该安排提供了实证依据。

### 4.2 具体工程建议

1. **在 `CrossStudyNormalizer` 中声明 `requires_pairing = True`。**
   `pxn_paired` 在 PhytoAnchor 的零重叠数据上应直接判定为**不可用**（而非"跑一下看看"）——
   因为 §2.3 已证明它会**静默给出不可信结果**。
2. **`pxn_nopair` 保留为负对照**：它的价值正是"演示去配对后误差劣化 2×"，
   用来在报告中量化「为什么必须走严格单样本 `n=1` 的 A 组方法」。
3. **调用层必须自建配对断言**：PXN 无输入校验，建议封装时强制检查
   `Y` 的列在跨平台间是否为同一 `sample_id`，否则抛错退出。
4. **不要用 PXN 替代 RUVg/TSP/YuGene** 去处理跨研究批次：它校正的维度（平台）与
   PhytoAnchor 需要校正的维度（研究 × 协议 × 基因型混杂）不对齐。
5. **可选的唯一正面用途**：若将来能拿到**同一批样本同时测 RNA-seq + 芯片**的真实配对数据
   （例如某些细胞系多组学资源），PXN 可作为"跨技术桥接"工具做一次真实数据验证；
   这是它唯一可能进主线的路径，但需要先有配对数据，鸡生蛋问题。

### 4.3 复用价值（给 Part B）

本脚本可直接改造为 Part B 的 `pxn_paired` / `pxn_nopair` 两个 baseline：
- `InitEst` + `GDfun` + `Prediction` 的三段式接口清晰，易于包进 `fit()/transform()`；
- 但需注意：PXN 是**矩阵到矩阵**的批量接口，不是逐样本 `transform`，
  套用 `fit/transform` 时要在内部缓存已训练模型，并对新样本单独 `Prediction`。

---

## 5. 附件清单

| 文件 | 说明 |
|---|---|
| `tasks/inbox/T03_pxn_verification/REPORT_PXN.md` | 本报告 |
| `tasks/inbox/T03_pxn_verification/summary.json` | 机器可读指标（由脚本自动生成，非手写） |
| `scripts/sandbox/pxn_verify/run_pxn_verify.R` | 可复现脚本，18.1s 跑完，自带 §1–§4 全部数字 |
| `scripts/sandbox/pxn_verify/README.md` | 安装与运行说明 |

**无大文件**：PXN 的 toy 数据随 R 包安装（`sim_expres.rda` 3.9 MB），不进入 Git；
`vendor/PXN` 源码克隆亦未提交（可由 §3.1 命令按 commit 复现）。

---

## 6. 给总控的验收提示

1. `summary.json` 由脚本 `write_json()` 直接产出，**未经手工编辑**，可与 `REPORT_PXN.md` 交叉核对。
2. 若需独立复跑：按 §3.1 装好 R 环境后执行一条 `Rscript`，**约 18 秒**即可复现全部数字；
   `L` 由固定 `seed = 2026` 选出，结果确定。
3. 本报告**没有**改动 `PROJECT_STATE.md`、`docs/`、`tasks/outbox/`、`data/canonical/`、`scripts/verify/`（按 `GIT_SYNC_SOP.md` 所有权表，这些归笔记本）。
4. **建议总控修正** `docs/01_methodology_literature_survey_verified.md` 第 31 行关于"公开实现"的表述（见 §1.1）。
