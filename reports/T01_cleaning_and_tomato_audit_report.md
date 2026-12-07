# T01 数据清洗与番茄审计规范化报告

生成脚本：`scripts/verify/run_T01_clean_audit.py`（纯确定性规则，零随机性，可复现）。

## 1. 三物种非 Bulk / 异源物种污染清洗汇总

| 物种 | 原始样本数 | `PASS`（洁净 Bulk） | `WARN`（保留但带警示） | `EXCLUDE`（硬剔除） | 剔除占比 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **tomato** | 3,261 | 3,156 | 50 | 55 | 1.69% |
| **maize** | 7,589 | 6,576 | 213 | 800 | 10.54% |
| **rice** | 11,730 | 9,626 | 177 | 1,927 | 16.43% |

### 各物种主要硬剔除原因明细

- **tomato** (`EXCLUDE` = 55):
  - `non_target_organism:Meloidogyne incognita`: 34
  - `scrna_or_spatial_or_single_meristem`: 21
- **maize** (`EXCLUDE` = 800):
  - `non_bulk_strategy:OTHER`: 245
  - `non_target_organism:Aspergillus flavus`: 134
  - `non_bulk_strategy:ncRNA-Seq`: 115
  - `non_bulk_strategy:ChIP-Seq`: 86
  - `non_rna_assay_text`: 77
  - `smallrna_explicit`: 76
  - `non_bulk_strategy:ATAC-seq`: 51
  - `non_bulk_strategy:Bisulfite-Seq`: 48
  - `non_target_organism:Fusarium verticillioides`: 36
  - `non_bulk_strategy:RIP-Seq`: 20
  - `non_target_organism:Cercospora zeina`: 12
  - `non_target_organism:Phyllachora maydis`: 12
- **rice** (`EXCLUDE` = 1,927):
  - `non_bulk_strategy:ChIP-Seq`: 775
  - `non_bulk_strategy:OTHER`: 341
  - `non_bulk_strategy:Bisulfite-Seq`: 237
  - `non_bulk_strategy:ncRNA-Seq`: 228
  - `smallrna_explicit`: 172
  - `non_rna_assay_text`: 111
  - `non_bulk_strategy:RIP-Seq`: 98
  - `non_bulk_strategy:miRNA-Seq`: 91
  - `non_bulk_strategy:ATAC-seq`: 64
  - `scrna_or_spatial_or_single_meristem`: 25
  - `non_bulk_strategy:ChIA-PET`: 24
  - `non_bulk_strategy:Hi-C`: 8

## 2. `p1_manifest_300.csv`（291 样本）污染核查结果

- 总样本数：291，命中 `EXCLUDE` / `WARN` 共 **8** 条（详见 `data/canonical/p1_manifest_300_qc.csv`）：

| GSE | GSM | 标签 | 分组 | QC状态 | 原因 | Title |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `GSE157759` | `GSM4774630` | B73 | A_B73_calibration | **EXCLUDE** | `scrna_in_manifest_title|maize_audit_exclude:scrna_or_spatial_or_single_meristem` | Maize single cell sequencing dataset 2 |
| `GSE157759` | `GSM4774629` | B73 | A_B73_calibration | **EXCLUDE** | `scrna_in_manifest_title|maize_audit_exclude:scrna_or_spatial_or_single_meristem` | Maize single cell sequencing dataset 1 |
| `GSE15286` | `GSM381716` | B73 | A_B73_calibration | **EXCLUDE** | `smallrna_in_manifest_title|maize_audit_exclude:smallrna_explicit` | smRNASeq_shoot |
| `GSE296174` | `GSM8966458` | B73 | A_B73_calibration | **EXCLUDE** | `maize_audit_exclude:non_target_organism:Phyllachora maydis` | Zea mays exposed to Phyllachora maydis environment, 10 day,  |
| `GSE15286` | `GSM381738` | B73 | A_B73_calibration | **EXCLUDE** | `smallrna_in_manifest_title|maize_audit_exclude:smallrna_explicit` | smRNASeq_root |
| `GSE296174` | `GSM8966455` | B73 | A_B73_calibration | **EXCLUDE** | `maize_audit_exclude:non_target_organism:Phyllachora maydis` | Zea mays non-exposed, 24 day, replicate 1 |
| `GSE296174` | `GSM8966459` | B73 | A_B73_calibration | **EXCLUDE** | `maize_audit_exclude:non_target_organism:Phyllachora maydis` | Zea mays exposed to Phyllachora maydis environment, 10 day,  |
| `GSE296174` | `GSM8966460` | B73 | A_B73_calibration | **EXCLUDE** | `maize_audit_exclude:non_target_organism:Phyllachora maydis` | Zea mays exposed to Phyllachora maydis environment, 10 day,  |

## 3. 番茄 `tissue_v2` 修复成果（拯救丢失的 `fruit` 器官！）

原始玉米/水稻组织正则缺失 `fruit/pericarp/mesocarp/peel/floral bud/cotyledon/hypocotyl`，导致大量番茄核心器官被归入 `other/unknown`。升级 `tissue_v2` 后（仅统计非 EXCLUDE 的 3,206 条 Bulk 样本）：

- `other/unknown` 样本数：**677 → 47**（减少 630 条！）
- 含 **≥ 2 种已知组织** 的番茄多组织桥接研究数：**16 → 20**（为 Task 2 组织验证大幅扩充跨研究内锚点！）

| `tissue_v2` 规范组织 | 修复前 (`tissue`) | 修复后 (`tissue_v2`) | 变化 |
| :--- | ---: | ---: | ---: |
| `leaf` | 1,310 | 1,398 | +88 |
| `fruit` | 0 | 549 | +549 |
| `stem/shoot` | 318 | 366 | +48 |
| `root` | 320 | 350 | +30 |
| `flower/anther` | 147 | 220 | +73 |
| `seed/embryo` | 0 | 114 | +114 |
| `meristem` | 52 | 100 | +48 |
| `whole_plant/seedling` | 0 | 50 | +50 |
| `other/unknown` | 677 | 47 | -630 |
| `callus/cell` | 0 | 12 | +12 |
| `seed/kernel` | 284 | 0 | -284 |
| `inflorescence/tassel` | 14 | 0 | -14 |
| `callus/protoplast` | 12 | 0 | -12 |
| `seedling` | 72 | 0 | -72 |

## 4. 番茄 53 个原始品种标签规范化与 Task 4 共线性重算

- 映射字典已输出至 `data/canonical/tomato_label_map.tsv`（全部 53 个原始强标签 100% 显式归类，未映射强标签数 = **0**）。
- **新发现（高危陷阱）**：在原始 1,216 条强标签番茄样本中，有大量样本在 `cultivar` 字段写了自然品种名（如 `Ailsa Craig` / `cv. Moneymaker background`），但 `genotype` 字段实际是**单基因突变体 / RNAi / 转基因过表达株系**（如 `dml2-3 mutant`, `rin/tdr4-1`, `RNAi knock-down`）。本脚本新增 `is_engineered_or_mutant` 标记，严格区分 **自然野生型品种 (`include_for_task4=True`)** 与 **工程改造株系**。
- 规范化后 **自然野生型品种 × 研究 Cramér's V = `0.822`**（N = 1,126，含工程改造株系全集 Cramér's V = `0.822`，N = 1,250）。证实番茄同样存在严重品种×研究共线（>0.80），**必须采用 RNA-SNP + 严格跨研究 LOSO 评测**。

### 四大核心番茄品种分布（Bulk 洁净样本）

| 规范品种 | WT 总样本 (研究数) | 含突变/转基因总样本 (研究数) | WT Leaf 样本 (研究数) | WT Fruit 样本 (研究数) |
| :--- | :---: | :---: | :---: | :---: |
| **Moneymaker** | 372 (27) | 407 (27) | 177 (14) | 33 (2) |
| **M82** | 203 (19) | 222 (19) | 113 (11) | 0 (0) |
| **Micro-Tom** | 179 (17) | 187 (17) | 93 (8) | 48 (4) |
| **Ailsa Craig** | 89 (12) | 143 (12) | 15 (3) | 38 (7) |

### 含 ≥ 2 个自然野生型品种的番茄桥接研究（共 7 个）

| GSE | 组织 (`tissue_v2`) | 野生型品种及样本数 |
| :--- | :--- | :--- |
| `GSE135232` | leaf | {'NC 714': 4, 'NC CELBR1': 4, 'PI 270443': 4} |
| `GSE139405` | leaf, root | {'Guizhen No.1': 24, 'Guozhen No.1': 24} |
| `GSE206365` | leaf | {'M82': 6, 'Moneymaker': 6} |
| `GSE255611` | stem/shoot | {'M82': 40, 'Moneymaker': 46} |
| `GSE64981` | fruit | {'Ailsa Craig': 7, 'HG6-61': 7} |
| `GSE75273` | fruit | {'Heinz 1706': 6, 'San Marzano': 6, 'Vesuviano': 6} |
| `GSE80556` | flower/anther | {'Moneymaker': 4, 'Red Setter': 4} |
