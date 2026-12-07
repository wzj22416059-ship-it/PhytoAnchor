# T04 番茄跨研究均衡抽样清单设计报告（v1）

生成脚本：`scripts/verify/run_T04_tomato_manifests.py`（基于 `T01` 洁净 Bulk 样本，固定随机种子 `42`，强制单研究配额上限）。

## 1. 三套 Pilot 清单总览

| 清单文件 | 科学目标 | 样本数 (GSM) | 独立研究数 (GSE) | 核心设计亮点 |
| :--- | :--- | ---: | ---: | :--- |
| `data/manifests/tomato_task2_tissue_v1.csv` | **Task 2 组织上下文验证** | 107 | 37 | 覆盖 5 大器官，优先纳入全部 **18** 个多组织桥接研究作为批内锚点 |
| `data/manifests/tomato_task4_cultivar_leaf_v1.csv` | **Task 4 双通道品种验证** | 111 | 25 | 四大品种 + Heinz 1706 参考锚点；单研究封顶 4–6 样本；含叶桥接 `GSE206365` 与茎跨器官桥接 `GSE255611` |
| `data/manifests/tomato_h2_isogenic_proxy_v1.csv` | **H2 公共近等基因代理测试床** | 86 | 15 | 同研究同品种同组织的 WT vs 单基因突变/转基因配对（零湿实验先行验证 DNA 相同但表达状态分化的边界） |
| **三表去重并集（AWS Pilot 总样本池）** | **一次计算全覆盖 Task 1–4 + H2** | **284** | **71** | 按 71 篇核验文献的深度饱和结论（RNA-SNP 0.5–1M 饱和，表达 5M 饱和），单样本 5M reads 随机下采样即可跑全套 |

## 2. Task 2（组织清单）分布明细

| 器官 (`tissue_v2`) | 样本数 | 覆盖独立研究数 |
| :--- | ---: | ---: |
| `leaf` | 27 | 14 |
| `fruit` | 20 | 10 |
| `root` | 20 | 10 |
| `stem/shoot` | 20 | 10 |
| `flower/anther` | 20 | 11 |

## 3. Task 4（品种清单）分布明细

| 规范品种 | 样本数 | 覆盖独立研究数 | 角色分布 |
| :--- | ---: | ---: | :--- |
| **Moneymaker** | 36 | 8 | {'leaf_bridge_anchor': 6, 'leaf_cross_study': 24, 'stem_bridge_cross_organ': 6} |
| **M82** | 36 | 8 | {'leaf_bridge_anchor': 6, 'leaf_cross_study': 24, 'stem_bridge_cross_organ': 6} |
| **Micro-Tom** | 28 | 7 | {'leaf_cross_study': 28} |
| **Ailsa Craig** | 7 | 3 | {'leaf_cross_study': 7} |
| **Heinz 1706** | 4 | 1 | {'reference_genome_anchor': 4} |

## 4. H2 近等基因代理配对研究列表

| GSE | 规范品种 | 组织 (`tissue_v2`) | 选中配对数 (WT + Mut/OE) |
| :--- | :--- | :--- | ---: |
| `GSE117766` | M82 | `leaf` | 6 |
| `GSE206363` | Moneymaker | `leaf` | 6 |
| `GSE206365` | Moneymaker | `leaf` | 6 |
| `GSE210589` | Ailsa Craig | `fruit` | 6 |
| `GSE210590` | Ailsa Craig | `fruit` | 6 |
| `GSE215074` | M82 | `root` | 6 |
| `GSE245528` | M82 | `leaf` | 6 |
| `GSE246016` | Micro-Tom | `seed/embryo` | 6 |
| `GSE261229` | Ailsa Craig | `fruit` | 6 |
| `GSE38028` | Moneymaker | `leaf` | 6 |
| `GSE49289` | Ailsa Craig | `fruit` | 6 |
| `GSE65242` | Rutgers | `meristem` | 6 |
| `GSE73300` | Ailsa Craig | `fruit` | 4 |
| `GSE85859` | Rutgers | `flower/anther` | 4 |
| `GSE97697` | Moneymaker | `leaf` | 6 |

## 5. 下一步：GSM → SRR 体积反查与 AWS `us-east-1` Spot 预算核算

运行 `scripts/cloud/estimate_aws_budget.py`（调用 NCBI E-utilities / ENA Portal API）即可自动拉取上述 284 个唯一 GSM 对应的全部 SRR 编号与精确 FASTQ GB 体积，输出给 PI 审批的精确时间/成本报价单。
