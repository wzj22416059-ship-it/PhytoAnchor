# PlantBio 第一阶段方法学调研报告

> **工程约束锚定**：存量公共 bulk RNA-seq（NCBI GEO / ENA，2010–2026，多实验室、多平台）；无外源 spike-in（ERCC 等）；大量研究零共享样本；76% 研究缺失建库方式记录；标签×研究高度共线（品种×研究 Cramér's V = 0.65–0.78 vs 置换基线 0.30–0.45）；目标为**样本级生物学身份与上下文验证**及检验 **H2（RNA 表达相对 DNA 分型是否有独立身份增量）**。

---

## Q1｜跨研究校正：哪些方法在“新研究零共享样本”时可用？

在 PlantBio 当前设定（训练集与新研究**零共享样本**、**零重叠基因型**或高度共线 V = 0.65–0.78、76% 建库协议未知、需面向单条或新研究做推断）下，必须严格区分**结构性失效（参数不可辨识，数学上无解）**与**假设违背导致精度恶化（算法可输出数值，但把真生物信号抹平或引入伪相关）**。

### 1.1 结构性失效（参数不可辨识 / 缺乏必需桥接，数学上不可行）

1. **含生物协变量 `mod` 的线性/计数批次模型：`ComBat`（2007）、`ComBat-seq`（2020）、`ComBat-ref`（2024）、`limma removeBatchEffect`（2015）**
   - **核心假设与需求**：假设线性或负二项 GLM $\log\mu_{ijg} = \alpha_g + \gamma_{ig} + \beta_{c_j g} + \log N_j$ 中批次效应 `γ_{ig}` 与生物分组 `β_{c_j g}` 可分离；Joint fit 需要批内/跨批样本矩阵及已知生物协变量 `X`。`ComBat-ref` 在此基础上选最小离散度批次为固定参考批，仅把其余批次映射到参考批。
   - **零重叠下为何结构性失效**：若将品种标签写入 `mod`，但训练研究与测试研究包含**完全不相交的基因型**，则批次指示变量与基因型指示变量构成**完全共线/分块对角设计矩阵**，设计矩阵降秩，`γ_{ig}` 与 `β_{c_j g}` 在数学上**不可辨识**（`ComBat_seq` 全文明确警告在完全混杂 design 下无法正常运行）。即便部分不平衡保留 `mod`，Nygaard 等（2016，`10.1093/biostatistics/kxv027`）严格证明两步法丢弃了 (γ̂ᵢ − γᵢ) 估计不确定性，按名义样本量 ν₀ 而非有效样本量 ν 计算检验统计量导致 F 统计量虚高。此外，标准版本均不支持 `n = 1` 新样本离线推断。
   - **公开实现**：R/Bioconductor `sva`（`ComBat`, `ComBat_seq`）、`limma`、GitHub `xiaoyu12/Combat-ref`。

2. **依赖重复样本或共享生物亚群的因子移除方法：`RUVs`（2014）、`RUV-III`（2019）、`RUV-III-PRPS`（2023）**
   - **核心假设与需求**：`RUVs` 与 `RUV-III` 通过残差投影算子 $R_M = I - M(M^T M)^{-1} M^T$，从**跨批次的技术重复样本**差值中估计非期望变异 `W`，且 `RUV-III` 额外需要负对照基因矩阵 `Y_c` 回归出 `Ŵ^(k)`。`RUV-III-PRPS` 在无技术重复时，通过跨批次**共享的同质生物亚群**（如乳腺癌 PAM50 亚型）构造伪重复（PRPS）代替真实重复。
   - **零重叠下为何结构性失效**：在零共享样本时，`M` 跨研究没有任何交集，`RUV-III` 全文明确指出**无跨批重复时 `"RUV-III cannot be used"`**；在研究间基因型互不重叠（V = 0.65–0.78）时，也无法用跨研究的“同一基因型伪样本”构建 PRPS（若强行用“同一组织、不同基因型”构造伪重复，会把基因型表达差异直接当成技术噪声 `W` 减去）。
   - **公开实现**：R/Bioconductor `RUVSeq`、`ruv` CRAN 包。

3. **基于显式类别投影/协同分解的方法：`SVA` / `svaseq`（2007/2014）、`RUVr`（2014）、`Rank-In`（2021）、`FAbatch`（2016）**
   - **核心假设与需求**：`SVA`/`svaseq`（无监督/有监督）先拟合 `Y ~ X`，再对残差做 SVD 并回归原矩阵提取代理变量；`RUVr` 对 GLM 残差做 SVD，要求 `W ⊥ X`；`Rank-In` 在 100-bin 内部加权秩转换后，**Step 3 显式减去各组类均值 `Me_{ij}` 并做联合 SVD**；`FAbatch` 用训练集 L2 逻辑回归预测测试样本类别概率 `Pr̂(y | X)` 保护生物信号后再拟合因子模型。
   - **零重叠/未见基因型下为何失效**：联合分解方法（`SVA`、`svaseq`、`RUVr`、`Rank-In`）均不支持真正的单样本增量预测（需测试集已知标签并联合重构全矩阵）；更重要的是当基因型与研究共线（V = 0.65–0.78）时，回归掉 `X` 会直接把研究级技术偏差一起残差掉（`RUVSeq` 全文指出 batch-condition 混杂时 `RUVr`/`RUVs` 失效；`svaseq` 亦证明相关场景下 `RUVr` 表现劣于不校正）。`FAbatch` 的后验概率 `Pr̂(y | X)` 仅定义于训练已知类别，面对测试研究中的**未见基因型（disjoint genotypes）**结构上无法给出合法类别先验。
   - **公开实现**：Bioconductor `sva`、`RUVSeq`；Webserver/脚本 `Rank-In`；CRAN `bapred`（`FAbatch`）。

4. **依赖配对样品连通图的多平台隐因子模型：`PXN`（2026）**
   - **核心假设与需求**：假设 $Y_k = \text{Diag}(b_{1,k})Y^{(0)} + E_k + b_{0,k}\mathbf{1}_N^T$ 且共享生物信号 $Y^{(0)} = \beta X + AZ + \Upsilon$ 服从对数正态线性潜因子结构。单对模型 [AB] **必须依赖跨平台配对样本**；其主打的“zero-shot bridging”（如 A → C）仍需通过配对样本组成的**连通链条**（如 [AB, BC]）桥接平台。
   - **零重叠下为何结构性失效**：作者在 Simulation II 中专门测试了去掉配对关系的 `"No pairing"` 基线，预测误差显著恶化。在存量 GEO/ENA 多研究网中，大量研究互无共享样本，既无配对桥接链也缺乏未混杂的协变量 `X`，导致研究特异偏置 `b_{0,k}, b_{1,k}` 与基因型效应 `βX` **无法通过配对约束分离**。
   - **公开实现**：无 CRAN/PyPI 发行版；作者官方实现见 GitHub `https://github.com/zhiningsui/PXN`（R 包 v0.1.0，MIT 许可，commit `66f1a4d`，已于 2026-12-07 实测验证）。

---

### 1.2 数学上可运行，但在零重叠+高共线场景下严重“精度恶化 / 抹除真信号”

1. **无协变量均值-方差/线性对齐：`ComBat (mod=NULL)`、`ComBat-seq (null)`、`ComBat-ref (null)`、`ComBat-addon`、`M-ComBat`、`DWD`（2004）**
   - **核心机制与假设**：在不提供生物分组协变量下（如 `bapred` 中的 `ComBataddon`/`M-ComBat` 冻结训练集 `α̂_g, σ̂_g²` 并把新批次对齐至训练集均值/方差，或 `DWD` 沿 SVM/二阶锥最大间隔法向量拉齐两组中心），其**隐含数学假设是“测试批次与训练批次的生物学总体均值与组成相同”**，且均要求**测试批次包含多样本**（`n = 1` 无法估计批次均值/方差）。
   - **为何效果恶化而非无解**：Nygaard 等（2016）公式（2.2）给出解析证据：在不平衡/零重叠设计下直接做 batch zero-centering，每个批次的生物学组均值 `β̄_i` 会被等价当作批次偏置减去。当品种×研究 V = 0.65–0.78 时，把测试研究整体拉回训练集中心相当于**结构性抹除跨研究的品种基线差异**。
   - **公开实现**：CRAN `bapred`（含 `ComBataddon`/`M-ComBat`/`meanc`/`stand`）、`sva`、GitHub/Bioconductor `DWD`（如 `genefu`/`CONOR` 等历史封装）。

2. **全基因或单特征跨研究分位数/块分布匹配：`Quantile Normalization (QN)`（2003）、`QN-Target`、`FSQN`（2018）、`TDM`（2016）、`XPN`（2008）、`MNN`（2018）、`Harmony`（2019）**
   - **核心假设与需求**：
     - `QN` / `QN-Target` 假设所有样本/测试集整体基因分布完全一致；`FSQN` 对每个基因特征将测试集分位数对齐至训练集分布（原文指出测试集至少需 ≥ 25 样本才稳定）；
     - `TDM`（Training Distribution Matching）对**整个测试队列（不可单样本运行）**做 IQR 与上下尾比例 `(Q3-max)/IQR`, `(min-Q1)/IQR` 放缩至训练分布，假设测试队列整体生物动态范围与训练集相仿；
     - `XPN`（2008，`10.1093/bioinformatics/btn083`）对跨研究基因/样本做 k-means 分块并在块内拟合线性位移/缩放，假设两研究共享对应的样本亚型簇；
     - `MNN`（`fastMNN`，2018，`10.1038/nbt.4091`） / `Harmony`（2019，`10.1038/s41592-019-0619-0`）假设跨批次存在足够重叠的最近邻生物细胞/样本群。
   - **跨研究零重叠退化机制与实证**：只要新研究出现**训练集未见的基因型、不同组织比例或极端逆境处理**，这些算法强行令测试分布或样本簇与训练集重合，必然把品种/处理真差异扭曲为对齐对象。**实证强证据**：Van 等（2024，`10.1186/s12859-024-05801-x`）用 TCGA（6,295 样本）训练分类器在高度异质的多研究汇总集 ICGC/GEO（876 样本）测试时，**所有跨研究预处理全部跑输裸数据基准（weighted F1 = 0.80）**：`QN` 降至 0.75，`FSQN` 骤降至 **0.50**，`limma` 降至 0.57，`FSQN + Batch correction` 崩跌至 **0.22**（而管道高度统一的 GTEx 则能从 0.71 升至 0.77）。TDM 原文跨完全无重叠的独立队列（COAD CIMP 等）准确率亦仅 ~0.63–0.64。
   - **公开实现**：Bioconductor `preprocessCore`（`QN`/`QN-Target`）、CRAN `FSQN`、CRAN/GitHub `TDM`、R `CONOR`/`inSilicoMerging`（`XPN` 曾实现但已从 Bioconductor 退役）、Bioconductor `batchelor`（`fastMNN`）、CRAN/GitHub `harmony`。

3. **外推潜变量投影与有参控制基因推断：`fSVA`（2014）、`RUVg`（2014）**
   - **`fSVA`（`exact`/`fast`）**：支持真单样本 `n = 1`（`fast` 将新样本直接投影到训练集 `P̂ᵀ X_new`），但假设**新研究的非期望变异完全张成于训练集批次潜空间 `Γ̂` 且基因权重 `Ŵ` 跨研究不变**。不仅 `fSVA` 原文测得训练批次-结果相关性 > 0.85 时失真，Hornung 等（2016，`10.1186/s12859-015-0870-z`；以及后续 `bapred` 系统评测 Hornung 等，2017，`10.1093/bioinformatics/btw650`）在跨批实际预测中直接观察到 `fSVA exact/fast` **把点云推得比未校正时更分散，MCC 暴跌至不如不校正**。在 76% 研究建库协议缺失的植物公共库中，新研究的协议差异大概率正交于训练集 `Γ̂`。
   - **`RUVg`**：不直接需要共享样本，但需要满足 `β_c = 0`（对品种/组织/处理零响应）且加载全部批次因子的对照基因。在无 ERCC 时靠植物看家基因无法保证满足 `β_c = 0`（见 Q2），且无内置标准化的真单样本无泄露投影接口。
   - **公开实现**：Bioconductor `sva`（`fsva`）、`RUVSeq`（`RUVg`）。

---

### 1.3 零样本重叠与任意未见基因型下“数学可用”的方案（但有自身精度天花板）

1. **真单样本内表达标准化：`YuGene`（2014，`10.1016/j.ygeno.2014.03.001`）、`SCAN`（2012，`10.1016/j.ygeno.2012.08.003`） / `UPC`（2013，`10.1073/pnas.1305823110`）**
   - **核心假设与机制**：完全只在**单个样本内部**运行，零跨样本依赖：`YuGene` 计算单样本内排序累积表达占比映射至 [0, 1]；`SCAN`（芯片 GC 混合模型）及多平台推广版 **`UPC`（Universal exPression Code）** 基于单样本内特征长度与 GC 组成建立两成分背景-激活混合模型，输出基因激活后验概率 [0, 1]。两者支持 `n = 1` 在线推理、零训练集泄露、完全免疫于训练集与测试集基因型互不重叠及 V = 0.65–0.78。
   - **精度边界**：这类单样本方法无法消除**基因×建库协议特异性交互偏倚**（例如 `Zhao 2014` 在 mRNA-seq 与 Ribo-Zero 间测得 410 个 FDR=0 差异基因；`Choi 2026` 在植物中发现叶绿体读取占比在 Ribo-Zero 占 ~51% 而在 poly(A) 为 0%）、**参考基因组比对偏倚**（`B73 2016` 非参考单倍型表达低估 5.6%）及**组织主效应**（`Mele 2015` 组织方差 47% vs 个体方差 4%）。
   - **公开实现**：`SCAN.UPC`（Bioconductor 现存）；`YuGene`（原 CRAN 包已归档，GitHub/CRAN archive 可得实现）。
   - *注：`fRMA`（2010，`10.1093/biostatistics/kxp059`）虽支持单样本芯片推断，但需预先在同一 Affymetrix 芯片平台冻结数千张参考芯片的探针效应，不适用于多协议杂陈的公共 bulk RNA-seq。*

2. **非表达校正的样本级序列身份替代范式：RNA-SNP 遗传指纹（`NGSCheckMate` 2017、`MBV` 2017、`topFracCCLE` 2025）**
   - 在外源品种识别任务上，`NGSCheckMate` 利用全转录组约 1.1–2.1 万个外显子 SNP 的等位基因频率（VAF）相关性、`MBV` 直接比对 BAM 与参考基因型 VCF、`Muller 2025`（`topFracCCLE`）用聚腺苷酸化 RNA-seq 变异聚类，均证明单样本内部提取的 **coding SNP 指纹本质上对跨研究表达量缩放、建库深度、芯片/测序批次和生理表达波动高度鲁棒**，无需跨研究表达量对齐。

---

## Q2｜内源锚点：有没有人真的把小 RNA / 稳定基因当归一化锚点？

### 2.1 U6 / 5S / snoRNA / tRNA 在 poly(A) 建库中是否真的可测？

**明确结论**：在标准 poly(A)+ 选择的存量公共 bulk RNA-seq 中，**U6、5S rRNA、tRNA 与绝大多数经典 snoRNA 不可作为归一化锚点**。这不是“没人试过”，而是处于 **① 建库原理上根本贫化 + ② 即使偶有检出亦属于极低信噪比污染或降解假阳性** 的双重不可用区间：

- **依据一（建库捕获与文库制备的物理化学原理）**：
  1. **缺少 3' poly(A) 尾**：U6 snRNA 与 5S rRNA 由 RNA Pol III（植物及真核常规）转录，成熟的 U6、5S rRNA、tRNA 及经典 snoRNA 均无稳态长 poly(A) 尾，oligo(dT) 磁珠富集步骤直接将其洗脱（`Zhao 2018`, `Yang 2011`）。
  2. **片段长度筛选物理丢弃**：标准 Illumina TruSeq mRNA 流程使用 AMPure XP 磁珠或柱式纯化片段筛选，直接丢弃 < 70–100 nt 乃至 < 200 nt 小分子（`Sultan 2014` 实测 Qiagen 柱丢失 < 70 nt、AMPure XP 去除 < 100 bp 的 snRNA/miRNA/部分 snoRNA；`Yang 2011` 全基因组分析 `10.1186/gb-2011-12-2-r16` 排除了 miRNA/tRNA/snRNA；`Zhao 2018` 显示 < 75 bp 如 60 bp `SNORD112` 与 66 bp `miR-4459` 被常规片段筛选丢弃）。
  3. **tRNA 强烈修饰导致常规反转录截断**：`Tian 等 (2025)` 对 tsRNA/tRNA 明确采用专门去甲基化/末端修复的 PANDORA-seq 才能克服标准逆转录酶在 tRNA 高度碱基修饰处的停顿（RT arrest），普通 poly(A) 随机六聚体逆转录严重欠采样。
- **依据二（已发表的直接实测数据）**：
  1. **poly(A)+ 中蛋白编码主导而小 ncRNA 接近本底噪声**：`Zhao 等 (2018, 10.1038/s41598-018-23226-4)` 实测血样 poly(A)+ 文库中 **> 98% reads 来自蛋白编码基因，所有 ncRNA 与小 RNA 合计 < 2%**，且进一步追踪发现看似“检出”的 snoRNA/miRNA reads 实多为跨越**宿主基因内含子 pre-mRNA** 重叠区导致的定量假阳性（poly(A)+ 中实际未检出）。
  2. **非 poly(A) 标定物的千倍落差与微量残留**：`Sultan 等 (2014, 10.1186/1471-2164-15-675)` 测得 poly(A)+ 文库仍有 **~0.3% rRNA 残留污染**，`RN7SL1` / `RPPH1` / `SNORD3A` 在 RiboZero 文库中的富集度高出 poly(A)+ **> 1200×**；`Zhao 等 (2014, 10.1186/1471-2164-15-419)` 在配对对比中找出 410 个 FDR=0 协议差异基因，集中富集于 **snoRNA 与非聚腺苷酸化组蛋白基因**。
  3. **植物体系直接配对实测**：`Choi 等 (2026, 10.3390/ijms27052300)` 对同一份辣椒与大蒜叶片同时做去 rRNA 总 RNA-seq（TR）与 poly(A) 选择 mRNA-seq（MR），实测缺乏典型 poly(A) 尾的**叶绿体转录本在辣椒 TR 中占比达 50.9%–51.6%，而在全部 MR 文库中彻底清零（0%）**；非 poly(A) 植物病毒 TSWV 在 TR 中高出 **> 500×**。
  4. **poly(A)+ 中偶尔真实测到 snoRNA / U6 的生物学真相**：`Losh 等 (2015, 10.1093/nar/gkv005)` 证明在 TRAMP 复合体突变体中 poly(A)+ RNA-seq 确实能测到 43 个 snoRNA、U1/U6 snRNA 及 rRNA，但它们全都是**被 TRAMP 加上极短非典型寡聚腺苷酸尾（野生型仅 3–4 nt 且随即被核外切酶体降解）的核内监测降解中间体**，其丰度反映降解/周转速率且高度随突变和环境波动，完全不能代表细胞内成熟稳定锚点。
- **关于“是否只是没人用它们做 bulk poly(A) 锚点”的区分**：在**小 RNA-seq / RT-qPCR** 领域确实曾普遍尝试 U6/snoRNA 作为内参；在**标准 poly(A)+ bulk RNA-seq** 中，文献确实**未将 U6/5S/snoRNA/tRNA 用作成功锚点**，但其根本原因是①原理不可及与②微量残留实测受宿主内含子假阳性/TRAMP 降解/磁珠残留主宰，而非单纯研究者遗忘。

### 2.2 Housekeeping gene panel 的失效模式

1. **跨发育期、胁迫与不同物种品种间表达不再“稳定”**：`Czechowski 等 (2005, 10.1104/pp.105.063743)` 基于早期 ATH1 芯片提出的拟南芥参考基因打破了传统 GAPDH/Actin 稳态迷思；而近期植物大样本检验更严峻——`Klepikova 等 (2026, 10.3389/fpls.2026.1846139)` 从 5 种被子植物总结出 672 个单拷贝稳定基因（SEGs），随后在 **945 份外部拟南芥**与 **1,213 份玉米**公共 RNA-seq（涵括多品种与多胁迫）独立验证时，仍有 **11% 拟南芥 SEG 与 16% 玉米 SEG 失效（无法维持低 CV 稳定性）**。
2. **传统看家基因在组织与实验室间剧烈变异且不能等比例缩放**：`Eisenberg & Levanon (2013, 10.1016/j.tig.2013.05.010)` 重筛出 3,804 个人类看家基因，但 `Molania 等 (2019, 10.1093/nar/gkz433)` 直接演示按传统看家基因做单因子全局缩放（HKG scaling）无法消除跨研究/试剂盒芯片批次；更关键的是 `Molania 等 (2023, 10.1038/s41587-022-01440-w)` 在 TCGA 发现**大量基因原始计数甚至与总文库大小呈现零或负相关**，因此**任何假设所有基因（或少数 HKG 均值）随文库大小同比例缩放的全局归一化方法都会主动注入技术变异**。
3. **全局转录放大效应（Transcriptional Amplification）击穿所有“恒定总量/恒定看家均值”假设**：`Lovén 等 (2012, 10.1016/j.cell.2012.10.012)` 证明当细胞状态发生全局转录放大（2–3× 总 RNA 变化）时，注入等量总 RNA 后用 RPKM/中位数或无标定看家基因归一化会把全转录组上调歪曲为半升半降。

### 2.3 ERCC 外源 spike-in 的能力边界

1. **文库制备随机与协议依赖效应过大**：`SEQC (2014, 10.1038/nbt.2957)` 实测同一份标准 RNA 在同实验室同平台不同次建库中，ERCC 读取占比仍剧烈波动（HiSeq 2000 为 **1%–2.5%**，SOLiD 为 **2.5%–4.7%**），且不同 ERCC 转录本与标称浓度存在高达 **10 倍的系统性偏差**（序列依赖且在 **poly(A) 选择下比去 rRNA 更严重**，GC 与二级结构仅部分解释）。
2. **在样本与处理间表现与内源基因系统性背离**：`Risso 等 (2014, 10.1038/nbt.2931)` Fig. 4b–d 证明 ERCC 占比受生物样品与处理影响发生漂移，且在 MD 图上 ERCC 拟合的 lowess 曲线与内源基因完全分叉——若直接按 ERCC 做全局比例或 cyclic-loess 归一化，反而会人为把未差异内源基因集体拉偏（**ROC/bias 甚至差于不归一化**）。`Jiang 等 (2011, 10.1101/gr.121095.111)` 同样记录到超越泊松分布的过度离散与末端/随机六聚体位置偏好。
3. **对绝对定量的标定局限**：`TranScale (2026)` 的同台评测显示 ERCC 与 RT-dPCR 绝对定量的相关度仅 **`r = 0.32`**，信噪比（SNR）及 CV 显著差于新标定物。而且对于 PlantBio 的存量公共数据：**历史数据彻底没有 ERCC，无可挽回**。

### 2.4 2026 年 Nature Communications（TranScale）及此类方案的定位

我们已验证并完整阅读该工作：**`TranScale`（Zhang 等，2026，*Nature Communications*，DOI: `10.1038/s41467-026-70582-1`）**。
- **设计原理**：引入 100 条经过**同位素稀释质谱（IDMS）溯源认证**的仿生人工合成 RNA（人类编码区反向序列，长度 500–3800 nt，GC 40%–50%，统一带 28 bp poly(A) 尾，按 1 ng/μg 总 RNA 掺入，占读取数 1.40%–4.57%），在每个文库内部利用通过 ±5% 测量误差及 FPKM > 0.1 门槛的标定物（每样本需 ≥ 20–30 条）独立拟合线性定标曲线（R² > 0.97），将表达值校准为 SI 溯源绝对分子浓度（attomoles/μg total RNA）。
- **它解决了什么**：**前瞻性（prospective）多实验室、多平台（Illumina/DNBSEQ/ONT）、多建库方案（polyA vs rRNA-depleted）下的绝对浓度定量不可比难题**——将内源基因跨实验/平台中位变异系数（CV）从 **> 85% 降至 < 25%**（外源物 < 15%），Quartet D5/D6 样本信噪比 SNR 提升至 **7.9**（混合方案 11.1，同期 ComBat 仅 5.9、SVA 仅 1.2、未校准 ≈ 0），并破解了同一样本不同建库方案之间的表达量反转悖论。
- **它明确不解决什么（与 PlantBio 场景的对位）**：
  1. **无法回溯处理任何历史未掺入数据**：标定物必须在建库/RNA 处理前物理掺入提取后的总 RNA，对 2010–2026 GEO/ENA 零 spike-in 存量数据**彻底无法事后补救**。
  2. **作者明确承认对多拷贝/高同源/高 SNP 密度基因（recalcitrant transcripts）失效**（文中明确提及序列相似性、重复结构域与 SNP 会干扰比对及绝对定标精度）——而作物多倍体化（如玉米古四倍体与基因家族扩张）及多品种 SNP 高多态性正是最典型的高同源/高 SNV 场景。
  3. **未在植物及非人类极复杂组织/叶绿体干扰下验证**，且其单样本物理前提（每 μg 总 RNA 的绝对定量）在组织细胞大小或质体比例差异巨大时仍不等同于单细胞绝对转录量。
- **定位总结**：TranScale 是**未来新建样本跨平台绝对定量基准的黄金协议标准**，但对 PlantBio Phase 1 存量 GEO 整合而言，它证明了“没有建库前 SI 物理锚点时，任何纯事后数学方法在未知建库协议间强行求绝对值都会留存巨大跨平台方差”。

---

## Q3｜从表达谱判品种/基因型：前人做到什么程度？

### 3.1 四大作物代表研究进展（严格区分“群体表达分化”与“监督分类”）

- **玉米（*Zea mays*）**：
  - **监督分类先例（存在但存在数据集划分泄露争议）**：`Wu 等 (2024, 10.1093/nargab/lqae184)` 利用 PlantExp 汇总的 21,612 份玉米公共 RNA-seq 中的 1,546 份（覆盖 6 个主流自交系：A188, B104, B73, Mo17, W22, Wisconsin），用 XGBoost/传统 ML 对品种标签做多分类，报告准确率达 **0.87–0.99**。**关键方法学警告**：该实验采用**整池随机 7:3 划分并重复 5 次**，未做按 BioProject/Study 留一（LOSO）隔离，故高准确率大概率混杂了项目批次效应与品种共线记忆（正如 PlantBio 内部观察到的同研究内 5 基因型 LOO 达 92.9%）。
  - **多组织调控分化**：`Kremling 等 (2018, 10.1038/nature25966)` 对 ~255 份玉米自交系跨越 7 种组织做 3' RNA-seq，揭示了顺式 eQTL 与罕见有害等位基因负荷导致的基因表达失调，证明品种间存在真实表达信号但受组织结构强力塑形。
- **水稻（*Oryza sativa*）**：
  - **品种分类与进化分化**：同一篇 `Wu 等 (2024)` 在 PlantExp 9,965 份水稻样本中也对主栽品种做了表达谱监督分类预测（同样未做跨研究独立检验）；`Groen 等 (2020, 10.1038/s41586-020-1997-2)` 在稻田湿润 vs 干旱环境下测试了 >15,000 个基因跨品种表达可塑性，证明灌溉与干旱条件下表达受选择强度和方差模式截然不同（水田中性/弱稳定选择 vs 干旱强定向选择）。
- **拟南芥（*Arabidopsis thaliana*）**：
  - **自然品系调控图谱**：`Kawakatsu 等 (2016, 10.1016/j.cell.2016.06.044)` 整合 998 个自然生态型（1,203 份叶片转录组，经 RUVSeq 校正）与全基因组重测序/甲基化，识别出遗老类群与非遗老类群间 **5,725 个 DEGs** 及混血组间 **22,085 个 DEGs**，证明自然品系间表达差异庞大；但**文献中未发现以拟南芥公共 bulk RNA-seq 表达谱（TPM/counts）跨研究做多生态型监督分类准确率的专门基准研究**。
  - **亲本起源特例与品系混杂警钟**：`Miller 等 (2024, 10.1186/s12859-024-05728-3)` 用随机森林基于双端比对特征可在**种间杂交（*A. lyrata* × *A. halleri*）**区分亲本来源读段（~95%），但同法在**种内近交系间准确率跌至 56%–57%（几乎等于随机 50%）**。而 `Schmid 等 (2025, 10.7554/eLife.106930)` 直接用**RNA-seq 提取的 SNP 遗传距离**成功抓出先前重磅研究中约 **10.5%（20/190）** 拟南芥样本发生生态型混系（Abd-0 混为 Ws-2、TRE-1 混为 Fei-0）。
- **番茄（*Solanum lycopersicum*）**：
  - **驯化与野生种表达分化**：`Koenig 等 (2013, 10.1073/pnas.1309606110)` 用 RNA-seq 对比栽培番茄与 5 种野生近缘种的序列演化与表达转变（发现数千个表达漂移及光响应共表达网络重构）。**但在已检索文献中，尚无公开的大规模番茄多品种 bulk 表达谱监督分类及跨研究准确率测试论文**。

### 3.2 跨研究迁移性能跌幅有没有人报告？

- **植物 bulk RNA-seq 品种分类领域**：**目前尚未见系统性实测报告**（`Wu 2024` 仅测了跨物种组织迁移：玉米→水稻组织分类 0.50–0.76，水稻→玉米 0.23–0.60，完全未测同物种跨实验室品种分类留一迁移！）。
- **可参考的最近邻领域实测跌幅**：
  1. **植物单细胞跨实验迁移**：`scAraFM (2026, 10.64898/2026.08.21.746324)` 比较了拟南芥单细胞扰动响应的三种切分：单实验随机切分显著虚高模型性能，迁至真正独立实验（cross-experiment shift）时 **AUROC 暴跌高达 ~30 个百分点**。
  2. **人类公共库大跨度迁移**：`Ellis 等 (2018, 10.1093/nar/gky102)` (`phenopredict`) 跨研究做难度远低于“品种识别”的“组织识别”，准确率从 GTEx 内部测试的 **96.6%**、TCGA 正常组织 **92.7%**，跌至 TCGA 肿瘤 **75.3%**，迁入高度异质的 SRA 汇总样本后**直线跌至 51.9%（保守下界，宽容口径 87.5%）**；`Van 等 (2024)` 在 TCGA→ICGC/GEO 上也证明异质汇总测试下连简单组织分类都会受预处理破坏而骤降。

### 3.3 RNA-SNP 样本认证先例（植物 vs 人类 ENCODE / GTEx）

- **人类基因组中心标杆（高度成熟且极端鲁棒）**：
  1. **`NGSCheckMate`（Lee 等，2017，`10.1093/nar/gkx193`）**：基于 ~2.1 万（21,067 / 11,696）个外显子已知 SNP 的 VAF 相关性模型（兼容不平衡等位表达 ASE），在 ENCODE/GTEx 场景跨 RNA-seq↔RNA-seq 与 RNA-seq↔WES 配对认证中，**测序深度低至 0.5× 仍达到 100% 认证准确率**。
  2. **`MBV`（Fort 等，2017，`10.1093/bioinformatics/btx074`）**：`QTLtools` 模块，通过比对 RNA-seq BAM 与 DNA VCF 在杂合位点与纯合非参考位点的一致性，快速检出样本调包、交叉污染与 PCR 扩增偏倚。
  3. **`Muller 等 (2025, 10.1016/j.csbj.2025.10.039)` 对表达聚类 vs RNA-SNP 的直接一比一决胜**：在 2017–2024 年跨越多个独立研究的 90 份 poly(A) RNA-seq（22 个细胞系）测试中，**全转录组表达谱（FPKM 层次聚类）完全按实验批次聚类，彻底失败**（例如 PANC-1 细胞系被撕裂分散进多个无关簇）；而从同一批 RNA-seq 抽取的序列变异指纹（`topFracCCLE`）达成 **100% 准确聚类，且降采样至 50 万 reads 仍维持 100% 准确率**！
- **植物先例（零散但直接证明可行且已抓出重大误差）**：
  1. **玉米 `B73` 公共数据集（Liang & Schnable，2016，`10.1371/journal.pone.0157942`）**：用来自 20 个实验室、跨越年份的 27 套公开号称 “B73” 的 RNA-seq 提取 13,360 个表达 SNP，检出不同实验室维持的 B73 亚系携带 **~2.3% 非 B73 渗入单倍型区块**，清晰还原跨实验室遗传结构。
  2. **拟南芥公共重分析（`Schmid 等，2025, 10.7554/eLife.106930`）**：从 190 份公共原始 RNA-seq 随机抽 1 万个基因抽取 13,418 个高覆盖变异位点比对 `1001 Genomes`，计算 RNA-SNP 遗传距离，**直接以极小距离（平均 0.0019 vs 异源 0.414）精确鉴定出两套实验处理对应的 20 份误标生态型样本**。

### 3.4 已知核心混杂因素（植物中表达信号极易被其淹没）

1. **参考基因型比对与参考基因组缺失偏倚（Reference Bias / PAV）**：`Liang & Schnable (2016)` 实测非 B73 玉米自交系的 RNA-seq 比对到 B73 参考基因组时**总比对率系统性下降约 13%**，且即便在同一批 B73 植株内，处于非参考渐渗区间的基因**实测表达量平均被低估 5.6%**；`Kawakatsu 等 (2016)` 光学图谱测出拟南芥单个生态型相对于 Col-0 参考基因组平均**丢失 ~3.54 Mb 且独有新增 ~3.43 Mb** 基因组序列。这意味着在“多品种共用单一参考基因组”的表达量矩阵里，相当一部分看似“差异表达”实为参考等位基因比对丢失与 CNV/PAV 假象。
2. **组织/器官主导效应远超基因型个体差异**：`Melé 等 (2015, 10.1126/science.aaa0355)` 在 GTEx 混合模型方差拆解测出**组织贡献全部表达方差的 47%，而个体（遗传身份）仅占 4%**；`Hoffman & Schadt (2016, 10.1186/s12859-016-1323-z)`（`variancePartition`）展示在同质细胞系（GEUVADIS LCL）中个体方差可达 55.1%（实验室 6.8%），但只要跨 2 种血细胞（ImmVar）细胞类型立即跃升至 16.4%（4,591 基因 >50% 方差）压倒个体 5.6%。这直接解释了为何单一实验相同组织（如 PlantBio 内部 5 玉米品种 LOO = 92.9%）表现优异，而跨实验室多组织/发育期汇总会急剧坍塌。
3. **发育期与环境胁迫可塑性**：`Azodi 等 (2020, 10.1105/tpc.19.00332)` 明确测试用**幼苗期玉米转录组**预测成熟期复杂性状与遗传标记的关系；`Groen 等 (2020)` 证实干旱彻底改写水稻转录组方差结构与选择响应基因（如 `OsMADS18`）。
4. **建库协议与随机六聚体偏倚**：`Hansen 等 (2010, 10.1093/nar/gkq224)` 证实随机六聚体引物会在全部测序读段 5' 端前 13 bp 造成与物种及实验室无关的强烈核苷酸组成扭曲；`Zhao (2014)` / `Choi (2026)` 证实 poly(A) 与去 rRNA 协议对数以百计基因和叶绿体读取造就巨大系统落差。

---

## Q4｜测序深度的饱和点

### 4.1 已发表的“深度—性能”饱和曲线与定量稳定区间

不同任务对测序深度的饱和阈值截然不同（由低到高分化显著）：

1. **SNP/身份指纹验证层面（所需深度极低，0.5–1M reads 即可饱和）**：
   - `NGSCheckMate (2017)`：在人类外显子 SNP 集合上验证身份相关性在降采样至 **0.5× 覆盖度**仍保持 **100% 准确率**。
   - `Muller 等 (2025)`：用 poly(A) RNA-seq 变异聚类细胞系，降采样至仅 **50 万（500k）reads** 仍达到 **100% 分类准确率**。
2. **基因检出与主要表达谱相关性层面（1M–10M reads 快速趋稳）**：
   - `Alpern 等 (2019, 10.1186/s13059-019-1671-x)`：降采样至 **1M reads**（BRB-seq / TruSeq）即可捕获 **> 97%** 的表达蛋白编码基因，且全基因组定量相关性已达 **r = 0.89–0.92**；深度 > 5M 的增益几乎全部集中在低丰度（CPM ≪ 1）基因检出与弱信号差异检验上。
   - `SEQC (2014, 10.1038/nbt.2957)`：基于 120 亿配对片段标定：**5M 比对片段**即可高置信检出 > 15,000 个 AceView 基因（≥ 16 reads）；**10M 比对片段**检出约 20,000 个基因并足以支持高表达基因的稳定差异分析；在直接对应分类器特征有效性的“单基因互信息（mutual information）”指标上，**5M（对标旧式 HGU133Plus2+MAS5）到 50M（对标新式 PrimeView+affyPLM，视 Cufflinks 等分析工具不同可翻倍）** 即追平芯片信息量上限。
3. **差异表达（DE）功效与建库/生物学重复权衡（10M–20M reads 拐点）**：
   - `Liu 等 (2014, 10.1093/bioinformatics/btt688)`（MCF7）：明确给出 DE 统计功效在 **10M reads** 后出现显著边际收益递减，追加生物学重复对功效的拉升在任意深度都显著优于单纯加测 reads。
   - `Ching 等 (2014, 10.1261/rna.046011.114)`：DE 功效在 **5M–20M reads** 区间饱和（预算最优停留在 **~20M reads**），超过 20M 时增加生物学重复（例如对低表达 lincRNA 在 20M 需 ≥ 5 个重复）回报更高。
   - `Tarazona 等 (2011, 10.1101/gr.124321.111)`（`NOISeq`）指出随着 reads 深度持续增加，传统参数检验的假阳性数会随深度同步膨胀；`Łabaj 等 (2012, 10.1186/1471-2105-13-S13-S5)` 实测重复测量的精度改善速度慢于理想二项分布，建库前期误差是主噪声源，因而深测序仍受制于过离散（beta-binomial）上限。
4. **可变剪接（AS）与稀有异构体精确定量（100M–500M reads，远未在高通量公共库饱和）**：
   - `Toung 等 (2011, 10.1101/gr.116335.110)`：人类 B 细胞需 100M reads 检出绝大多数基因与异构体，但需 **~500M reads** 才能准确定量所有低丰度转录本比例；`SEQC (2014)` 亦估算单一人类剪接事件达到 80% 检出功效需 ~300M 片段。
   - `Ladwig 等 (2026, 10.1261/rna.080915.125)` 统计当前公共 SRA 数据库人类样本中位深度为 **23.8M reads**、小鼠为 **15.9M reads**（ENCODE 为 32.7M reads），并证明局域剪接事件（LSV）在 **30M reads 时仍未饱和**；`Chervontseva 等 (2026, 10.1093/nar/gkag653)` 进一步给出 AS 饱和阈值为 **100–150M reads**（TPM ≥ 1 基因）与 **150–200M reads**（TPM < 1 基因）（并指出植物剪接以内含子保留为主而非人类外显子跳跃）。
   - *注：公共植物多实验室数据（如 SRA 典型 10–30M reads）处于“高/中丰度基因定量已基本稳定、可安全支持 ≥ 5–10M 下采样或低至 0.5× / 500k 的 SNP 提取，但远未达到可变剪接定量饱和”的物理区段。*

### 4.2 只取 FASTQ 文件开头（`head`）会引入什么偏差？

- **测序物理机制与已知硬件空间偏倚（有明确原初实验证据）**：
  1. Illumina 测序仪将流动槽划分为物理 **lane → swath → tile（成像微区）**，原始 FASTQ 文件默认严格按照流动槽几何坐标与 tile 编号顺序写出（例如从顶部起始 tile 依次向下写入），**因此取文件开头（`head`）等价于专门截取少数起始物理 tile 的簇读段，而非对整条泳道的随机采样**（其空间异质性已由下述 tile 级质控实验实证）。
  2. `Dolan & Denver (2008, 10.1186/1471-2105-9-250)`（`TileQC`）直接用 Illumina Solexa 数据实证并绘制了跨越物理 tile 1–200 的空间错误图：边缘 tile 存在显著更高的碱基错误热点、流动槽液路气泡污染块以及**沿物理 tile 编号由上而下的单调“信号衰减/低质量倾斜（lane droop）”**。
  3. 叠加 `Meacham 等 (2011, 10.1186/1471-2105-12-451)` 发现的 Illumina 平台局部碱基系统错误（约 1/1000 bp，集中发生在 `GGT` 基序导致单链方向上 `T>G` 误判，直接混淆杂合 SNP 与测序错误；在 RNA-seq 样本 `SRA012427` 1 号染色体实测检出 991 个显著位点），若截取 `head` 时恰逢起始边缘低质量 tile，其局部碱基错误与比对丢弃率会非线性放大，污染局部低深度基因表达或 SNP 召回率。
- **证据缺口必须声明**：尽管“FASTQ 按 tile 顺序写入”和“Tile 间存在强烈系统错误/质量异质性”已被原始文献确证，但**文献里尚未见到专门通过对照试验直接量化“`head` 截断 vs 整文件均匀随机抽样（`seqtk sample`）究竟造成多大基因 TPM 计数偏差或品种分类掉点”的定量评测论文**（见文末清单）。工程上出于消除空间耦合偏倚的原则，流式抽样必须做跳行均匀抽样或全文件蓄水池/伪随机抽样，切忌直接 `head`。

---

## Q5｜H2：RNA 相对 DNA 的独立增量，有没有先例？

**明确分级判定**：
1. **在“个体/基因型/品种身份验证（Identity）”本身层面：无直接先例（在人类遗传同卵样本外的大规模人群验证及植物公共 bulk RNA-seq 领域均无先例）**。换言之，没有任何发表于植物公共 RNA-seq 的研究证明“在给定准确 DNA 分型后，bulk mRNA 表达谱还能独立且跨研究稳定地提升品种/基因型本身识别率”。
2. **但在“DNA 无法解析的生物学上下文（组织/器官/状态）与表型/杂种优势预测”以及“极特殊人类同卵双胞胎场景”上：存在明确间接证据与近邻先例**：

- **人类最接近先例与反向关联证据**：
  - **`Lindenbergh 等 (2012, 10.1016/j.fsigen.2012.01.009)`（法医学 DNA+mRNA 联合分型）**：是最标准的“RNA 相对 DNA 的**正交独立增量**”先例，但增量的目标**不是供体遗传身份，而是细胞/体液类型与组织上下文**——建立 DNA/RNA 共提取多重体系，用 DNA STR 回答“样本来自哪个人”，用 19-plex mRNA 回答“是血液、唾液、精液、皮肤还是经血（包括 28 年陈旧斑痕）”。即 **RNA 补充的是 DNA 静态序列完全无法提供的高分辨率组织/状态上下文，而非替代或增量遗传身份**。
  - **`Tian 等 (2025, 10.1016/j.fsigen.2025.103242)`（同卵双胞胎 tsRNA 鉴真）**：针对核 DNA STR 完全相同的同卵双胞胎（MZ twins），通过特殊改良的小 RNA 建库（PANDORA-seq，而非常规 bulk mRNA-seq）在外周血找到 10 条在 4 对成人同卵双胞胎中共享差异、并在新生儿中通过 ddPCR/RT-qPCR 验证的 tsRNA（`tRNA-Gly-GCC` 等 6 个候选，180 天血痕与 15 次冻融仍稳定）。这是目前唯一在“DNA 遗传同一”前提下借助 RNA **表达量差异实现个体身份增量区分**的人类直接先例，但依赖特种小 RNA 测序且样本仅 4 对。
  - **`Schadt 等 (2012, 10.1038/ng.2248)`（表达反推 SNP 基因型）**：用顺式 eQTL 贝叶斯反推从表达谱恢复 **90%（跨组织）–99%（同组织）** 个体遗传身份，证明的恰恰是 RNA 表达身份信息的绝大部分主成分只是 DNA 顺式遗传变异（cis-eQTL）的**下游影子**，而非独立于 DNA 之外的增殖身份信息。
- **植物最接近的间接证据**：
  - **`Azodi 等 (2020, 10.1105/tpc.19.00332)` & `Schrag 等 (2018, 10.1534/genetics.117.300374)`（玉米农艺性状与杂种优势预测）**：最接近的植物间接先例——两篇均在玉米中实证：**mRNA 转录组对复杂产量/开花期性状预测能力与全基因组 DNA 标记相当，且“DNA + mRNA 联合模型”预测性能高于单用 DNA**（Azodi 发现高权重转录本对应基因并未聚集在核心重要 SNP 附近，且转录组标出 5/14 已知开花期标杆基因而 DNA 标记仅抓出 1/14）。这证实 RNA 在基因组编码之上承载了**上位互作与发育通路级功能增量（预测表型/状态）**，但两者检验的目标是**农艺表型（trait/yield），不是样本/品种基因型身份验证（cultivar ID）**！
  - **`Schmid 等 (2025, 10.7554/eLife.106930)`（拟南芥遗传 vs 表观遗传之争）**：直接测定同基因型纯合品系内经历 5 代蚜虫选择并在同质环境回代后的真正独立于 DNA 序列的表观/状态分化——结果仅解释 **< 1%** 表型方差、仅 **0.009%** 胞嘧啶呈差异甲基化；远小于被当成表观效应的 **10.5% 品系混系遗传信号**。提示在高度近交或统一遗传型内部，稳定传代且能压倒环境噪声的“非 DNA 独立个体特征”极其微弱。
  - **上下文/微生物组/质体层面**：`Choi 等 (2026)` 证明植物 RNA-seq 还同时编码了宿主 DNA 中不存在的**病毒组/内生菌感染状态及质体活性上下文**（需视建库方案区分）。
- **对 PlantBio 假设 H2 的机理推论**：将表达量拆成“遗传（~4%, `Melé 2015`）+ 组织/环境/批次（>80%）”可见，若用 RNA 表达验证**“这是哪个品种”**，同一品种在不同组织与实验室的表达落差极大可能淹没 DNA 之外的微弱独立身份残差；H2 真正具备极高成功概率的方向，是检验 RNA 表达（结合 RNA-SNP 先锁定基因型后）能否独立提供**品种标签无法携带的“组织来源 + 发育阶段 + 胁迫/生理状态 + 建库类型”增量上下文**。

---

## 交付物一：跨研究校正与识别方法对比表（20 个方法）

| method | 年份 | 核心假设 | 需要配对样本 | 需要重叠基因型 | 零重叠可用 | 公开实现 | DOI |
| :--- | :---: | :--- | :---: | :---: | :--- | :--- | :--- |
| **ComBat** | 2007 | 经验贝叶斯位置-尺度平移；已知批次且可保生物协变量 `mod` | 否 | 含 `mod` 时需要 | **否**（含 `mod` 不可辨识；无 `mod` 抹除跨批均差） | R/Bioc `sva` | `10.1093/biostatistics/kxj037` |
| **ComBat-seq** | 2020 | 负二项 GLM 均值/离散度校正，保留整数计数 | 否 | 含 `mod` 时需要 | **否**（完全混杂时降秩失效；无 `mod` 抹除均差） | R/Bioc `sva` | `10.1093/nargab/lqaa078` |
| **ComBat-ref** | 2024 | 同 NB GLM，固定最小离散度批次为参考，余批向其校准 | 否 | 含 `mod` 时需要 | **否**（共线不可辨识；无 `mod` 强拉向参考批均值） | GitHub `Combat-ref` | `10.1016/j.csbj.2024.12.010` |
| **limma (`removeBatchEffect`)** | 2015 | 线性最小二乘固定效应减去已知批次偏移 | 否 | 含 `design` 时需要 | **否**（共线无解；异质多库实证令 F1 从 0.80 跌至 0.57） | R/Bioc `limma` | `10.1093/nar/gkv007` |
| **SVA / svaseq** | 2007/2014 | 从除去已知效应 `X` 的残差迭代/监督提取正交代理变量 | 否 | 需联合拟合 | **否**（非单样本外推；混杂时移除批次或虚高分类信号） | R/Bioc `sva` | `10.1371/journal.pgen.0030161` / `10.1093/nar/gku864` |
| **fSVA (`exact`/`fast`)** | 2014 | 测试批扰动完全落在训练集估计的异质性子空间 `Γ̂` 内 | 否 | 否（数学可投影） | **理论可但高危失效**（强相关>0.85或新协议失配时精度恶化） | R/Bioc `sva` (`fsva`) | `10.7717/peerj.561` |
| **RUVg** | 2014 | 已知负对照基因/spike-in `β_c = 0` 但张成全部分批效应 `W` | 否 | 否 | **有条件**（无 ERCC 缺真 `β_c = 0` 植物锚点；非原生单样本） | R/Bioc `RUVSeq` | `10.1038/nbt.2931` |
| **RUVr** | 2014 | 生物信号 `X` 已知且残差正交于 `W`（`W ⊥ X`） | 否 | 需联合拟合 | **否**（混杂场景直接失效；不可用于未知标签测试集） | R/Bioc `RUVSeq` | `10.1038/nbt.2931` |
| **RUVs / RUV-III** | 2014/2019 | 依赖跨批次技术重复样本差值（`R_M = I − P_M`）与负对照基因 | **是**（技术重复） | 必须有重复样品 | **否（结构性无解）**（零重叠时原文明确 `"cannot be used"`） | R `RUVSeq` / CRAN `ruv` | `10.1038/nbt.2931` / `10.1093/nar/gkz433` |
| **RUV-III-PRPS** | 2023 | 跨批次存在同一同质生物亚群可平均构造伪重复（PRPS） | 否（用亚群替代） | **是**（需跨批同亚群） | **否（结构性失效）**（品种零重叠无法构建不伤生物的 PRPS） | GitHub/Bioc（R） | `10.1038/s41587-022-01440-w` |
| **Quantile (QN / QN-Target)** | 2003 | 所有样本的边缘表达经验分布完全等同 | 否 | 否（队列同构假设） | **精度恶化**（抹除全局变动/品种边际偏移；不适用 `n = 1`） | R/Bioc `preprocessCore` | `10.1093/bioinformatics/19.2.185` |
| **FSQN** | 2018 | 逐基因将测试队列分位数强行映射至训练集同基因分布 | 否 | 否（n ≥ 25 且组成同构） | **严重精度恶化**（Van 2024 ICGC/GEO 测试 F1 跌至 0.50/0.22） | CRAN `FSQN` | `10.1093/bioinformatics/bty026` |
| **TDM** | 2016 | 整套测试集整体 IQR 与上下尾比值须匹配训练集整体范围 | 否 | 否（整体动态范围一致） | **有条件且精度受限**（无法 `n = 1`；成分偏移时精度下降） | GitHub/CRAN `TDM` | `10.7717/peerj.1621` |
| **Rank-In** | 2021 | 分箱加权秩转换后减类均值再行全矩阵联合 SVD | 否 | 需已知类别联合拟合 | **否（结构性失效）**（Step 3 依赖已知标签且非外推方法） | Webserver / 脚本 | `10.1093/nar/gkab554` |
| **XPN** | 2008 | 两研究跨样本/基因聚类划分为等价 K × L 网格做线性校正 | 否 | 需等价样本亚型簇 | **精度破坏**（零重叠时强制簇匹配抹杀品种；不支持 `n = 1`） | 历史包 `CONOR`（退役） | `10.1093/bioinformatics/btn083` |
| **PXN** | 2026 | 基于配对样本的 PPCA 共享协方差矩阵与 EBLUP 跨平台翻译 | **是**（直连或链式配对） | 需配对样本链条 | **否（结构性失效）**（零重叠无配对桥接时实测误差急剧恶化） | 预印本作者方法 | `10.64898/2026.05.11.724309` |
| **FAbatch (`bapred`)** | 2016 | 位置-尺度平移 + 训练集概率 `Pr̂(y | X)` 保护的批内因子清洗 | 否 | **是**（需训练集已知类） | **否（结构性失效）**（未见基因型超出训练分类概率先验） | CRAN `bapred` | `10.1186/s12859-015-0870-z` |
| **DWD** | 2004 | 利用大间隔超平面方向拉齐两批数据的全局位置中心 | 否 | 否（假设两批均值等价） | **精度坍塌**（V = 0.65–0.78 时超平面与品种差异共线） | R 历史实现 | `10.1093/bioinformatics/btg385` |
| **YuGene / UPC (SCAN)** | 2014 / 2013 | 仅依靠单样本内部累积占比（`YuGene`）或 GC/长度双高斯混合（`UPC`） | **否** | **否** | **是（数学严格可用）**（零泄露/支持 `n = 1`；受基因×协议交互限制） | GitHub `YuGene` / Bioc `SCAN.UPC` | `10.1016/j.ygeno.2014.03.001` / `10.1073/pnas.1305823110` |
| **RNA-SNP (`NGSCheckMate`/`MBV`)** | 2017 | 外显子 SNP VAF/基因型指纹不随表达批次放缩而改变 | **否** | **否**（直接对基因型库） | **是（实测 100% 可用）**（最低 0.5× / 500k 仍 100%，需有比对读段） | GitHub `NGSCheckMate` / `QTLtools` | `10.1093/nar/gkx193` / `10.1093/bioinformatics/btx074` |

---

## 交付物二：1500 字以内核心判断——最可行的两条路径与各自最大风险

在“存量 GEO/ENA 数据、无 spike-in、研究零重叠、品种×研究高共线（V = 0.65–0.78）、76% 建库方式缺失”下，所有依赖跨研究参数借用、配对桥接或分布同构的表达校正算法（`ComBat` 家族、`SVA/svaseq/fSVA`、`RUV-III/PRPS`、`PXN`、`FSQN/QN`、`XPN/DWD`）要么参数不可辨识，要么把品种差异当批次抹平。当前最可行的两条工程路线如下：

### 路径一：序列与表达解耦双轨（RNA-SNP 判基因型 + 单样本表达判上下文与 H2）
- **方案**：品种身份彻底交由从原始读段抽提的 **RNA-SNP 指纹**（`NGSCheckMate`/`MBV`/编码区遗传距离聚类，见 `Schmid 2025`、`Muller 2025`），以极低深度（低至 500k reads/0.5×）跨批次稳健锁死基因型；表达矩阵仅执行零泄露的**单样本内变换**（`UPC`/`YuGene`/样本内基因对秩），先据质体/核糖体/内含子比例识别缺失的建库协议，再检验“固定遗传身份后，表达残差能否独立增量恢复组织、发育期与胁迫上下文（即重塑后的 H2）”。
- **最大风险**：①**仅含表达表的 GEO 记录失去 SNP 输入，且面临参考基因型比对偏倚**：非参考自交系比对降 ~13% 且表达低估 5.6%（`B73 2016`），古四倍体同源族错配易产生假 SNP；若缺外部 DNA VCF 库，只能聚出“是否同系”而无法直接赋品种名。②**建库协议误分类染黑 H2**：76% 缺失建库记录且 poly(A) 与去 rRNA 存在 410 个差异基因及 0% vs 51% 叶绿体落差（`Choi 2026`），一旦协议推断出错即把建库差异误作 H2 独立生物学信号。

### 路径二：禁用跨批对齐，以“单样本不变表达签名 + 严苛 LOSO”仅推上下文并有限试探身份残差
- **方案**：若暂时只使用现成表达表而无法全面回溯 FASTQ，则禁用 `ComBat`/`FSQN`，强制把验证规范由同批 92.9% LOO 切换为 **Leave-One-Study-Out（LOSO）**；全部特征转为纯单样本内秩比或 `UPC` 激活概率，剔除协议/质体/多变基因（`Klepikova 2026` 已证 11%–16% SEGs 不稳），优先构建组织与胁迫分类器，并在少数跨研究重叠品种或高 `cis-eQTL` 特征集上对照检验是否存在表达增量。
- **最大风险**：**遗传信号信噪比极低，纯靠表达做跨研究品种分类大概率失效**。人类多组织中**组织占方差 47% 而个体仅 4%**（`Melé 2015`），跨异质 SRA/GEO 连组织分类都暴跌（`Ellis 2018` 51.9%；`Van 2024` 经校正跌至 0.22–0.59）。在 V = 0.65–0.78 且测试集出现新基因型与不同组织时，表达模型极易退化为“组织/实验条件记忆”，导致品种迁移垮塌与 H2 假阴性。

---

## 交付物三：参考文献列表（全部 DOI 已核验，诚实标注阅读深度）

> **阅读深度标注规则**：“**读过全文**”严格限定为本次调研实际下载并通读过开放获取正文全文（含方法与结果关键章节）的文献；仅读取标题/摘要/检索验证元数据者一律标注“**只读摘要**”。

### A. 读过全文（42 篇）
1. **Zhang 等 (2026)** *A metrological foundation for absolute transcriptomics using International System of Units-traceable calibrators (TranScale).* Nature Communications. DOI: `10.1038/s41467-026-70582-1` — **读过全文**
2. **Zhang 等 (2020)** *ComBat-seq: batch effect adjustment for RNA-seq count data.* NAR Genomics and Bioinformatics. DOI: `10.1093/nargab/lqaa078` — **读过全文**
3. **Zhang (2024)** *Highly effective batch effect correction method for RNA-seq count data (ComBat-ref).* Computational and Structural Biotechnology Journal. DOI: `10.1016/j.csbj.2024.12.010` — **读过全文**
4. **Leek & Storey (2007)** *Capturing Heterogeneity in Gene Expression Studies by Surrogate Variable Analysis.* PLoS Genetics. DOI: `10.1371/journal.pgen.0030161` — **读过全文**
5. **Leek (2014)** *svaseq: removing batch effects and other unwanted noise from sequencing data.* Nucleic Acids Research. DOI: `10.1093/nar/gku864` — **读过全文**
6. **Parker 等 (2014)** *Removing batch effects for prediction problems with frozen surrogate variable analysis (fSVA).* PeerJ. DOI: `10.7717/peerj.561` — **读过全文**
7. **Hornung 等 (2016)** *Combining location-and-scale batch effect adjustment with data cleaning by latent factor adjustment (FAbatch / bapred).* BMC Bioinformatics. DOI: `10.1186/s12859-015-0870-z` — **读过全文**
8. **Nygaard 等 (2016)** *Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses.* Biostatistics. DOI: `10.1093/biostatistics/kxv027` — **读过全文**
9. **Risso 等 (2014)** *Normalization of RNA-seq data using factor analysis of control genes or samples (RUVSeq).* Nature Biotechnology. DOI: `10.1038/nbt.2931` — **读过全文**
10. **Molania 等 (2019)** *A new normalization for Nanostring nCounter gene expression data (RUV-III).* Nucleic Acids Research. DOI: `10.1093/nar/gkz433` — **读过全文**
11. **Molania 等 (2023)** *Removing unwanted variation from large-scale RNA sequencing data with PRPS (RUV-III-PRPS).* Nature Biotechnology. DOI: `10.1038/s41587-022-01440-w` — **读过全文**
12. **Thompson 等 (2016)** *Cross-platform normalization of microarray and RNA-seq data for machine learning analysis (TDM).* PeerJ. DOI: `10.7717/peerj.1621` — **读过全文**
13. **Tang 等 (2021)** *Rank-in: enabling integrative analysis across microarray and RNA-seq for cancer.* Nucleic Acids Research. DOI: `10.1093/nar/gkab554` — **读过全文**
14. **Sui 等 (2026)** *PXN Unlocks the Power of Public Gene Expression Data Through Cross-Technology Integration.* bioRxiv / PMC. DOI: `10.64898/2026.05.11.724309` — **读过全文**
15. **Piccolo 等 (2012)** *A single-sample microarray normalization method to facilitate personalized-medicine workflows (SCAN).* Genomics. DOI: `10.1016/j.ygeno.2012.08.003` — **读过全文**
16. **Van 等 (2024)** *A comparison of RNA-Seq data preprocessing pipelines for transcriptomic predictions across independent studies.* BMC Bioinformatics. DOI: `10.1186/s12859-024-05801-x` — **读过全文**
17. **Hoffman & Schadt (2016)** *variancePartition: interpreting drivers of variation in complex gene expression studies.* BMC Bioinformatics. DOI: `10.1186/s12859-016-1323-z` — **读过全文**
18. **Zhao 等 (2014)** *Comparison of RNA-Seq by poly(A) capture, ribosomal RNA depletion, and DNA microarray for expression profiling.* BMC Genomics. DOI: `10.1186/1471-2164-15-419` — **读过全文**
19. **Zhao 等 (2018)** *Evaluation of two main RNA-seq approaches for gene quantification in clinical research: polyA+ selection versus rRNA depletion.* Scientific Reports. DOI: `10.1038/s41598-018-23226-4` — **读过全文**
20. **Yang 等 (2011)** *Genomewide characterization of non-polyadenylated RNAs.* Genome Biology. DOI: `10.1186/gb-2011-12-2-r16` — **读过全文**
21. **Sultan 等 (2014)** *Influence of RNA extraction methods and library selection schemes on RNA-seq data.* BMC Genomics. DOI: `10.1186/1471-2164-15-675` — **读过全文**
22. **Losh 等 (2015)** *Interaction between the RNA-dependent ATPase and poly(A) polymerase subunits of the TRAMP complex is mediated by short peptides and important for snoRNA processing.* Nucleic Acids Research. DOI: `10.1093/nar/gkv005` — **读过全文**
23. **Choi 等 (2026)** *Library Preparation Biases Plant Virome Detection: Poly(A) mRNA Enrichment vs. rRNA Depletion in Pepper and Garlic.* IJMS. DOI: `10.3390/ijms27052300` — **读过全文**
24. **Lovén 等 (2012)** *Revisiting Global Gene Expression Analysis.* Cell. DOI: `10.1016/j.cell.2012.10.012` — **读过全文**
25. **SEQC/MAQC-III Consortium (2014)** *A comprehensive assessment of RNA-seq accuracy, reproducibility and information content by the Sequencing Quality Control consortium.* Nature Biotechnology. DOI: `10.1038/nbt.2957` — **读过全文**
26. **Klepikova 等 (2026)** *Calm in the midst of the storm: inferring gene expression stability in flowering plants across organs and conditions.* Frontiers in Plant Science. DOI: `10.3389/fpls.2026.1846139` — **读过全文**
27. **Wu 等 (2024)** *Phenotype prediction in plants is improved by integrating large-scale transcriptomic data.* NAR Genomics and Bioinformatics. DOI: `10.1093/nargab/lqae184` — **读过全文**
28. **Liang & Schnable (2016)** *RNA-Seq Based Analysis of Population Structure within the Maize Inbred B73.* PLoS ONE. DOI: `10.1371/journal.pone.0157942` — **读过全文**
29. **Kawakatsu 等 (2016)** *Epigenomic Diversity in a Global Collection of Arabidopsis thaliana Accessions.* Cell. DOI: `10.1016/j.cell.2016.06.044` — **读过全文**
30. **Schmid 等 (2025)** *Weak evidence for heritable changes in response to selection by aphids in Arabidopsis accessions.* eLife. DOI: `10.7554/eLife.106930` — **读过全文**
31. **Miller 等 (2024)** *Machine learning on alignment features for parent-of-origin classification of single-cell RNA-seq reads.* BMC Bioinformatics. DOI: `10.1186/s12859-024-05728-3` — **读过全文**
32. **Melé 等 (2015)** *The human transcriptome across tissues and individuals (GTEx).* Science. DOI: `10.1126/science.aaa0355` — **读过全文**
33. **Ellis 等 (2018)** *Improving the value of public RNA-seq expression data by phenotype prediction (`phenopredict`).* Nucleic Acids Research. DOI: `10.1093/nar/gky102` — **读过全文**
34. **Lee 等 (2017)** *NGSCheckMate: software for validating sample identity in next-generation sequencing studies within and across data types.* Nucleic Acids Research. DOI: `10.1093/nar/gkx193` — **读过全文**
35. **Müller 等 (2025)** *RNA-seq-derived sequence variations are excellent features for cell line identification.* CSBJ. DOI: `10.1016/j.csbj.2025.10.039` — **读过全文**
36. **Hansen 等 (2010)** *Biases in Illumina transcriptome sequencing caused by random hexamer priming.* Nucleic Acids Research. DOI: `10.1093/nar/gkq224` — **读过全文**
37. **Dolan & Denver (2008)** *TileQC: A system for tile-based quality control of Solexa data.* BMC Bioinformatics. DOI: `10.1186/1471-2105-9-250` — **读过全文**
38. **Meacham 等 (2011)** *Identification and correction of systematic error in high-throughput sequence data (`SysCall`).* BMC Bioinformatics. DOI: `10.1186/1471-2105-12-451` — **读过全文**
39. **Ching 等 (2014)** *Power analysis and sample size estimation for RNA-Seq differential expression.* RNA. DOI: `10.1261/rna.046011.114` — **读过全文**
40. **Alpern 等 (2019)** *BRB-seq: ultra-affordable high-throughput transcriptomics enabled by bulk RNA barcoding and sequencing.* Genome Biology. DOI: `10.1186/s13059-019-1671-x` — **读过全文**
41. **Chervontseva 等 (2026)** *RNA sequencing depth guidelines for the study of alternative splicing.* Nucleic Acids Research. DOI: `10.1093/nar/gkag653` — **读过全文**
42. **Ladwig 等 (2026)** *The impact of read depth and read length on RNA-seq splicing analysis.* RNA. DOI: `10.1261/rna.080915.125` — **读过全文**

### B. 只读摘要（29 篇）
1. **Johnson 等 (2007)** *Adjusting batch effects in microarray expression data using empirical Bayes methods (ComBat).* Biostatistics. DOI: `10.1093/biostatistics/kxj037` — **只读摘要**
2. **Ritchie 等 (2015)** *limma powers differential expression analyses for RNA-sequencing and microarray studies.* Nucleic Acids Research. DOI: `10.1093/nar/gkv007` — **只读摘要**
3. **Bolstad 等 (2003)** *A comparison of normalization methods for high density oligonucleotide array data based on variance and bias.* Bioinformatics. DOI: `10.1093/bioinformatics/19.2.185` — **只读摘要**
4. **Franks 等 (2018)** *Feature specific quantile normalization enables cross-platform classification of molecular subtypes using gene expression data (FSQN).* Bioinformatics. DOI: `10.1093/bioinformatics/bty026` — **只读摘要**
5. **McCall 等 (2010)** *Frozen robust multiarray analysis (fRMA).* Biostatistics. DOI: `10.1093/biostatistics/kxp059` — **只读摘要**
6. **Lê Cao 等 (2014)** *YuGene: A simple approach to scale gene expression data derived from different platforms for integrated analyses.* Genomics. DOI: `10.1016/j.ygeno.2014.03.001` — **只读摘要**
7. **Piccolo 等 (2013)** *Multiplatform single-sample estimates of transcriptional activation (UPC).* PNAS. DOI: `10.1073/pnas.1305823110` — **只读摘要**
8. **Shabalin 等 (2008)** *Merging two gene-expression studies via cross-platform normalization (XPN).* Bioinformatics. DOI: `10.1093/bioinformatics/btn083` — **只读摘要**
9. **Benito 等 (2004)** *Adjustment of systematic microarray data biases (DWD).* Bioinformatics. DOI: `10.1093/bioinformatics/btg385` — **只读摘要**
10. **Hornung 等 (2017)** *Improving cross-study prediction through addon batch effect adjustment or addon normalization.* Bioinformatics. DOI: `10.1093/bioinformatics/btw650` — **只读摘要**
11. **Haghverdi 等 (2018)** *Batch effects in single-cell RNA-sequencing data are corrected by matching mutual nearest neighbors (MNN).* Nature Biotechnology. DOI: `10.1038/nbt.4091` — **只读摘要**
12. **Korsunsky 等 (2019)** *Fast, sensitive and accurate integration of single-cell data with Harmony.* Nature Methods. DOI: `10.1038/s41592-019-0619-0` — **只读摘要**
13. **Jiang 等 (2011)** *Synthetic spike-in standards for RNA-seq experiments.* Genome Research. DOI: `10.1101/gr.121095.111` — **只读摘要**
14. **Czechowski 等 (2005)** *Genome-Wide Identification and Testing of Superior Reference Genes for Transcript Normalization in Arabidopsis.* Plant Physiology. DOI: `10.1104/pp.105.063743` — **只读摘要**
15. **Eisenberg & Levanon (2013)** *Human housekeeping genes, revisited.* Trends in Genetics. DOI: `10.1016/j.tig.2013.05.010` — **只读摘要**
16. **scAraFM Preprint (2026)** *On the robustness of scRNA-seq foundation models for plant perturbation response prediction under cross-experiment shift.* bioRxiv. DOI: `10.64898/2026.08.21.746324` — **只读摘要**
17. **Kremling 等 (2018)** *Dysregulation of expression correlates with rare-allele burden and fitness loss in maize.* Nature. DOI: `10.1038/nature25966` — **只读摘要**
18. **Groen 等 (2020)** *The strength and pattern of natural selection on gene expression in rice.* Nature. DOI: `10.1038/s41586-020-1997-2` — **只读摘要**
19. **Koenig 等 (2013)** *Comparative transcriptomics reveals patterns of selection in domesticated and wild tomato.* PNAS. DOI: `10.1073/pnas.1309606110` — **只读摘要**
20. **Fort 等 (2017)** *MBV: a method to solve sample mislabeling and detect technical bias in large combined genotype and sequencing assay datasets.* Bioinformatics. DOI: `10.1093/bioinformatics/btx074` — **只读摘要**
21. **Tarazona 等 (2011)** *Differential expression in RNA-seq: A matter of depth (NOISeq).* Genome Research. DOI: `10.1101/gr.124321.111` — **只读摘要**
22. **Toung 等 (2011)** *RNA-sequence analysis of human B-cells.* Genome Research. DOI: `10.1101/gr.116335.110` — **只读摘要**
23. **Liu 等 (2014)** *RNA-seq differential expression studies: more sequence or more replication?* Bioinformatics. DOI: `10.1093/bioinformatics/btt688` — **只读摘要**
24. **Łabaj 等 (2012)** *Accuracy of RNA-Seq and its dependence on sequencing depth.* BMC Bioinformatics. DOI: `10.1186/1471-2105-13-S13-S5` — **只读摘要**
25. **Azodi 等 (2020)** *Transcriptome-Based Prediction of Complex Traits in Maize.* The Plant Cell. DOI: `10.1105/tpc.19.00332` — **只读摘要**
26. **Schrag 等 (2018)** *Beyond Genomic Prediction: Combining Different Types of omics Data Can Improve Prediction of Hybrid Performance in Maize.* Genetics. DOI: `10.1534/genetics.117.300374` — **只读摘要**
27. **Schadt 等 (2012)** *Bayesian method to predict individual SNP genotypes from gene expression data.* Nature Genetics. DOI: `10.1038/ng.2248` — **只读摘要**
28. **Tian 等 (2025)** *Differences of tsRNA expression profiles efficiently discriminate monozygotic twins in peripheral blood.* Forensic Science International: Genetics. DOI: `10.1016/j.fsigen.2025.103242` — **只读摘要**
29. **Lindenbergh 等 (2012)** *A multiplex (m)RNA-profiling system for the forensic identification of body fluids and contact traces.* Forensic Science International: Genetics. DOI: `10.1016/j.fsigen.2012.01.009` — **只读摘要**

---

## 交付物四：证据薄弱处清单（明确标出文献尚未回答的问题）

1. **零样本且零基因型重叠下的跨研究品种表达分类基准**：**这个问题文献里没有答案。** 现有植物表达谱品种分类代表（如 `Wu 2024`）使用随机 7:3 切分未测试跨研究迁移；跨研究基准测试（`Van 2024`, `Ellis 2018`, `Hornung 2016/2017`）仅考察跨批次的组织、性别或二分类疾病预测（即训练集与测试集共有全部目标类别），迄今未见到评测“未见研究+零重叠基因型+Cramér's V > 0.65”条件下面对新研究做**基因型判别**时，`UPC`/`YuGene`/`TDM`/addon `bapred` 各自掉点多少的实证基准。
2. **拟南芥与番茄等主要作物的跨研究批量表达谱品种监督分类性能**：**这个问题文献里没有答案。** 检索结果显示，拟南芥（`Kawakatsu 2016` 等）与番茄（`Koenig 2013` 等）的大样本公共 RNA-seq 文献集中于群体 eQTL、驯化差异表达或借助 RNA-SNP 追查混系（`Schmid 2025`），缺乏像人类肿瘤分型那样使用 bulk TPM/counts 独立测试品种分类准确率与跨实验室迁移跌幅的基准研究。
3. **只取 Illumina FASTQ 文件开头（`head`）对下游基因定量（TPM/counts）及品种分类准确率的定量偏差**：**这个问题文献里没有答案。** 文献（`TileQC 2008`, `Meacham 2011`）已实证证明 Illumina 流动槽存在显著 tile 边缘光学误差、气泡热点与沿物理通道单调衰退，且按 tile 坐标顺序写入 FASTQ，故生信指南警诫应使用 `seqtk` 随机采样；然而尚无原初实验专门对照测量“前 N 万条 reads（`head`）vs 全文件随机抽样 N 万条 reads”导致的特定基因丰度偏倚方差或下游分类器准确率差值。
4. **植物存量公共 bulk RNA-seq 中 RNA 表达是否能对 DNA 基因型分型提供稳定的独立身份增量（H2）**：**这个问题文献里没有答案。** 迄今在植物领域仅有“RNA 互补 DNA 预测**产量/开花期农艺表型**”（`Azodi 2020`, `Schrag 2018`）及人类体液定位/同卵双胞胎特种 `tsRNA` 鉴真（`Lindenbergh 2012`, `Tian 2025`），没有任何文献检验“给定植物同一品种或遗传背景的准确 DNA 标记后，跨实验室收集的存量 bulk mRNA 表达残差是否能够提供可重复、压倒组织与批次噪声的独立样本身份增量”。
5. **TranScale / SI 溯源定标曲线在多倍体化植物或无先验物理掺入历史库上的等效替代验证**：**这个问题文献里没有答案。** `TranScale (2026)` 明确依赖人类体外合成的 100 条定标物在建库前掺入且仅报告对高同源基因失效，其在古四倍体高度多源基因家族作物（如玉米）中的校准表现，以及完全无掺入的 2010–2026 历史 GEO/ENA 数据能否依靠植物自身内源稳定基因重构类似高精度跨协议标尺，均无实证先例。
