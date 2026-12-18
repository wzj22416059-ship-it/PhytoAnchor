# PhytoAnchor 项目 · 新电脑环境配置与任务交接书

> **交接日期**：2026-12-07
> **环境说明更新**：2026-12-19（T24：Python 3.11–3.12；Windows 复核需 Git Bash 前置；核心/可选依赖与外部二进制分列）
> **目标读者**：另一台电脑上的开发者 / 本地 AI 编程助手（如 Antigravity / Zcode / DeepSeek Harness 等）
> **核心指令**：请先按本文档 **§2–§4** 在当前电脑上完成开发与运行环境配置并通过全部自检；完成后，再阅读 `PROJECT_STATE.md` 与 `docs/ARCHITECTURE_COLLAB.md`，无缝接手 **§5** 的本周冲刺任务。

---

## 1. 我要干什么（项目背景与已拍板路线）

本项目是 **PhytoAnchor 第一阶段**：为公共植物 bulk RNA-seq（GEO / SRA / ENA）建立**可信的样本身份与生物学上下文**，最终检验核心科学假设 **H2（RNA 表达谱相对 DNA 分型是否存在可跨研究泛化的独立身份增量）**。

### 已拍板的技术路线（不要再推翻或反复讨论）
1. **主战物种**：**番茄（*Solanum lycopersicum*）**为主（实验室主攻物种、无参考基因型陷阱），玉米仅作方法学对照/压力测试床。
2. **数据入口铁律**：GEO 补充表达矩阵普遍缺少 GSM 级键且不可靠，正式定量一律回 SRA/ENA 原始读段重定量；禁止使用 FASTQ 前缀截断（有 Illumina lane/tile 偏差），必须全文件均匀随机抽稀。
3. **双通道解耦架构（Task 2 + Task 4）**：
   - **RNA-SNP 通道**：承担 Task 4 跨研究/跨平台品种身份硬认证（并面向无参小众物种预留“单参考保守编码区 SNP → 无参 k-mer SNP-pair”降级方案）；
   - **表达谱通道**：承担 Task 2（组织识别）、Task 3（扰动/发育期上下文）、无 FASTQ 时的降级验证，以及 H2 增量检验。
4. **归一化与校正路线**：主攻 **路线 A**（冻结参考映射 / Rank-In / 基因对相对排序 TSP / TDM）+ **路线 B**（`fastp` 技术指纹协变量 + 稳定 mRNA 面板 RUVg）；同步在独立沙盒中验证 **PXN**（2026 预印本）的真实可用性。
5. **计算分工**：
   - **本机（当前正在配置的电脑）负责**：数据清洗、元数据 LLM 批量抽取（调 API）、文献/数据库官方 API 检索、归一化方法 R/Python 基准沙盒、跨研究 LOSO 建模与画图、云端脚本编写与结果汇总；
   - **AWS `us-east-1` 云端 Spot 实例负责**（待老板审批后启用）：就近零流量费拉取 `s3://sra-pub-run-odp` 完整 `.sra` → `fasterq-dump` → `seqtk` 真随机抽稀 → `fastp` → `Salmon` 定量 → 轻量 RNA-SNP 提取，仅回传 MB 级矩阵到本机。**本机做单元测试/core 分析不需要重型生信工具；但当前仓库的 `scripts/sandbox/il_pan/run_il_pan_salmon.sh` 及部分复算脚本会直接调用 salmon、bash/seqtk 等外部程序，若要在本机重跑这些路径需按 §3.2 安装相应二进制（或只在云端/WSL 运行）。**
6. **多模型协同模式**：通过 `phytoanchor/` 目录下的“文件系统黑板（`tasks/outbox/` → `tasks/inbox/` → `scripts/verify/` → `data/canonical/`）”拉通总控 AI、DeepSeek API/Harness、Zcode（GLM）等工具。

---

## 2. 需要同步过来的目录

请确保将原电脑的整个 `phytoanchor/` 目录（以及只读历史快照 `PACKAGE_2026-12-07/`）完整拷贝或通过 Git 同步到本机工作区（路径尽量不含中文和空格，且所在磁盘预留 **≥30 GB** 空闲空间）：

```text
phytoanchor/
├── HANDOFF_ENV_SETUP.md      # 本交接文件
├── PROJECT_STATE.md          # 全局状态账本（唯一真相源）
├── README.md                 # 工作区目录说明
├── requirements.txt          # Python 依赖清单
├── .env.example              # API Key 环境变量模板
├── .gitignore                # 防止泄露 .env 和大生信文件
├── docs/                     # 调研报告、原始 IDEA、协同拉通协议
├── data/raw/                 # 已同步的三物种 GEO 审计表与标签表（只读约定）
├── data/canonical/           # 验收通过的干净数据表（待生成）
├── data/manifests/           # 跨研究抽样清单与 SRA 映射（待生成）
├── tasks/{outbox,inbox,verified}/
└── scripts/{dispatch,verify,cloud}/
```

---

## 3. 本机环境配置清单（请逐项安装配置）

### 3.1 基础工具（必装）
- **Git**：用于工作区版本控制与多机同步。
- **Python 3.11 或 3.12**：强烈推荐使用 **`uv`** 或 **`Miniconda` / `Miniforge`（mamba）** 创建独立虚拟环境 `phytoanchor`（避免裸用系统 Python）。
- **SSH 客户端 + AWS CLI v2**：用于后续连接 AWS `us-east-1` 实例和拉回结果矩阵（暂不需要配置正式 AWS 密钥，先装好 CLI 即可）。
- **Windows 必装：Git Bash**（Git for Windows 自带的 `C:\Users\<user>\AppData\Local\Programs\Git\bin\bash.exe` 或 `C:\Program Files\Git\bin\bash.exe`）。先执行 `where bash` 确认 `windows\system32\bash.exe`（WSL 启动器）**不是唯一** bash；若存在 WSL2 仅可作备用，不能把 `C:/...` 路径传给它。`tests/test_il_pan.py` 会优先找 Git Bash，找不到时明确 skip。
- *(Linux/macOS)*：系统 `bash` 即可；若需 WSL2 请在 WSL 内另建 Python 环境运行 shell runner。

### 3.2 Python 环境安装（必装）
创建并激活虚拟环境后，在 `phytoanchor/` 目录下直接安装 `requirements.txt`：

```bash
# 方式 A：使用 conda / mamba（推荐，后续与 R 环境最兼容）
conda create -n phytoanchor python=3.11 -y
conda activate phytoanchor
pip install -r requirements.txt

# 方式 B：使用 uv
uv venv --python 3.11
# Windows: .venv\Scripts\activate   |   Linux/macOS: source .venv/bin/activate
uv pip install -r requirements.txt
```

`requirements.txt`（T24 核实）**只** pin 当前测试/核心分析实际需要的五个包：`numpy==2.5.5`, `pandas==3.1.2`, `scipy==1.18.1`, `scikit-learn==1.9.1`, `pytest==9.2.0`。旧版文档所说 statsmodels/httpx/pydantic 等并非当前 requirements 内容；不要再把旧清单当作已安装。

可选 Python extras 单独列在 `requirements-optional.txt`：`matplotlib==3.11.2`、`Pillow==13.0.0`（import 名 `PIL`）、`requests==2.34.2`、`torch==2.15.0+cpu`。**不安装 torch 时，`tests/test_nn_no_leakage.py` 的 17 条测试会跳过**（不是失败）；缺 matplotlib/Pillow/requests 只影响可视化/部分 fetch 脚本，不影响核心 pytest。

**外部二进制依赖（按用途，T24）**：
- **核心 pytest / 轻量分析**：Git、Python 3.11–3.12；Windows 另需 Git Bash（见 §3.1）。
- **raw RNA-seq 定量 / IL pan**：`salmon`（必需；云脚本还会用 `fastp`, `seqtk`, `fasterq-dump`/sra-tools, `minimap2`, `bcftools`, `samtools`；`seqtk` 缺失时 il_pan 有 Python Algorithm-R fallback）。
- **可重复性/系统工具**：`bash`、`curl`（云 worker）、`tar`/`gzip`（Python 标准库 gzip 为主）；AWS CLI 仅云路径需要。
- **R 可选**：`Rscript` + R 4.3+ 仅用于 `scripts/sandbox/norm_bench/run_r_crosscheck.py` 和 `scripts/sandbox/pxn_verify/` 的独立 R 交叉核验；找不到时 Python 主线不受影响，相关脚本会报明确错误。R 包见 §3.3。
- 当前仓库没有 `environment.yml`/`pyproject.toml`/`setup.py`；`requirements.txt` + `requirements-optional.txt` 是唯一声明清单，外部二进制需按上面清单自行提供。

### 3.3 R 沙盒环境安装（用于 `T03` 归一化与跨研究校正对比）
为了跑通 `Rank-In`、`TDM`、`RUVg`（RUVSeq）、`ComBat / ComBat-seq`（sva）、`Quantile / FSQN` 以及核验 2026 预印本 **`PXN`**，请安装 **R 4.3+ 或 4.4+**（推荐用 conda 安装 `r-base` 或官网安装包；Windows 下如装源码包建议配好 Rtools）：

```r
# 在 R 中安装核心 CRAN 与 Bioconductor 依赖
install.packages(c("BiocManager", "remotes", "data.table", "ggplot2", "Matrix", "jsonlite"))
BiocManager::install(c("sva", "RUVSeq", "preprocessCore", "edgeR", "limma"))
```

> **注意**：`TDM`、`Rank-In`、`FSQN` 和 `PXN` 属于 GitHub / 论文配套包，留待 `T03` 任务时由沙盒逐一核验真实仓库地址后再安装，**不要在此阶段盲目安装来源不明的包**。

### 3.4 多模型 API 密钥配置（安全红线）
在 `phytoanchor/` 根目录复制 `.env.example` 为 `.env`，由用户自行填入真实 API Key（**严禁将 `.env` 或明文 Key 写入任何代码或提交 Git**）：
- **DeepSeek API**（主力批量元数据抽取 + 红队审计）：`DEEPSEEK_API_KEY`、`DEEPSEEK_BASE_URL`
- **智谱 GLM / Zcode API**（交叉复核 + 批量任务）：`GLM_API_KEY`、`GLM_BASE_URL`
- **可选扩展**：`QWEN_API_KEY`（代码交叉审计）、`KIMI_API_KEY`（长文 PDF 文献摘录）、`NCBI_API_KEY` + `NCBI_EMAIL`（提高 NCBI E-utilities 并发限额，免费申请）

### 3.5 网络连通性检查（避免踩旧机器的坑）
旧机器曾出现 Windows `curl` schannel TLS 报错（`SEC_E_NO_CREDENTIALS`）以及外网接口超时问题。新电脑务必用 **Python** 实测以下 5 个官方端点的 HTTPS 连通性：
1. `https://api.deepseek.com`（DeepSeek API）
2. 智谱 GLM API 端点（`https://open.bigmodel.cn/api/paas/v4`）
3. `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi`（NCBI 元数据与 SRA 映射）
4. `https://www.ebi.ac.uk/ena/portal/api/fields?result=read_run`（ENA 精确文件大小查询）
5. `https://api.openalex.org/works?per-page=1`（免费文献元数据检索）

---

## 4. 环境验收清单（请本机 AI 逐项跑完并汇报 PASS/FAIL）

请在新电脑终端依次运行以下自检命令，全部通过即表示环境配置完成：

```bash
# 1. 检查基础工具与磁盘空间
git --version
python --version
aws --version
Rscript --version

# 2. 检查 Python 核心依赖与工作区数据完整性（requirements.txt）
python -c "
import pathlib, pandas, numpy, scipy, sklearn, pytest
p = pathlib.Path('data/raw/audit/tomato_samples_audit_ext.csv')
assert p.exists(), f'Missing {p}'
df = pandas.read_csv(p)
print('Python env OK! Tomato audit rows:', len(df))
"
# 可选 extras（不装 torch 时仅 test_nn_no_leakage.py 的 17 条 skip）:
# python -c "import matplotlib, PIL, requests; print('optional viz/fetch OK')"

# 3. 检查 R 核心生信包
Rscript -e "pkgs <- c('sva', 'RUVSeq', 'preprocessCore', 'edgeR', 'limma', 'data.table'); print(sapply(pkgs, requireNamespace, quietly=TRUE))"

# 4. 检查 .env 与核心端点连通性（不打印任何密钥明文）
python -c "
import os, httpx
from dotenv import load_dotenv
load_dotenv()
for k in ['DEEPSEEK_API_KEY', 'GLM_API_KEY']:
    print(k, 'SET' if os.getenv(k) else 'NOT_SET')
for name, url in [
    ('NCBI', 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?retmode=json'),
    ('ENA', 'https://www.ebi.ac.uk/ena/portal/api/fields?result=read_run&format=json'),
    ('OpenAlex', 'https://api.openalex.org/works?per-page=1'),
]:
    try:
        r = httpx.get(url, timeout=15)
        print(name, r.status_code)
    except Exception as e:
        print(name, 'FAIL:', type(e).__name__, e)
"
```

---

## 5. 环境通过后，下一步立刻要干什么（本周冲刺队列）

环境全部 PASS 后，请阅读 `PROJECT_STATE.md` 和 `docs/ARCHITECTURE_COLLAB.md`，按以下顺序推进（本周目标是产出给老板看的硬成果并申请 AWS `us-east-1` 预算）：

1. **`T01_clean_audit_and_tomato_labels`（本地确定性脚本）**
   - 修复原审计表漏洞：剔除三物种中漏网的单细胞/空间转录组（scRNA/10x/Visium）和 small RNA/Ribo-seq（尤其清理 `p1_manifest_300.csv` 中的污染样本）；
   - 完成番茄 53 个原始标签的规范化表，入库 `data/canonical/tomato_label_map.tsv`。
2. **`T02_tomato_meta_llm_extract`（统一 API 调度器 + 机械验收）**
   - 在 `scripts/dispatch/` 编写兼容 DeepSeek & GLM 的统一调度脚本（支持断点续跑、JSON Schema 校验、异常不丢已收结果）；
   - 重挖番茄 3,261 条样本的 `title` 与 `chars` 自由文本，把目前标为 `not_stated` 的 59% 扰动和 73% 发育阶段元数据尽可能救回来，并用 `scripts/verify/` 验收，输出前后覆盖率对比报告。
3. **`T03_pxn_and_norm_sandbox`（R/Python 归一化基准沙盒）**
   - 核验 `PXN`（DOI `10.64898/2026.05.11.724309`）真实代码仓库并尝试跑通玩具集；
   - 搭建统一的跨研究校正接口，集成 `Raw TPM` / `Rank-In` / `TSP（基因对相对排序）` / `Frozen Quantile & TDM` / `RUVg` / `PXN`，挂 `pytest` 防泄漏单元测试。
4. **`T04_tomato_sra_manifest_and_budget`（跨研究抽样清单 + AWS 测算）**
   - 遵循“每研究限额抽样（3–6 样本/研究）”原则，冻结番茄 **Task 2 组织集（~80 样本，含多组织同框研究）** 与 **Task 4 叶片品种集（~100–120 样本，覆盖 4 大主力非参考品种 + 同框研究 `GSE206365`）**；
   - 通过 NCBI/ENA API 映射到 SRA Run accession 与真实文件 GB 大小，出具精确的 AWS `us-east-1` Spot 费用与耗时测算书（供汇报立项）。
5. **`T05_aws_pipeline_v1`（云端就近定量流水线代码）**
   - 编写可直接部署在 AWS `us-east-1` Linux（Conda/Docker）上的无人值守脚本：`aws s3 cp --no-sign-request s3://sra-pub-run-odp/...` → `fasterq-dump` → `seqtk sample`（真随机抽稀）→ `fastp`（技术指纹）→ `Salmon`（decoy-aware 定量）→ 轻量保守编码区 `RNA-SNP` 提取 → 仅回传矩阵并清理临时大文件。

---

## 6. 附：未来 AWS `us-east-1` 云端生信环境参考清单（本机不装，仅作 `T05` 备查）

待预算获批在 AWS `us-east-1` 启动 Linux Spot 实例（建议 `c6i.4xlarge` / `c7i.4xlarge`，16 vCPU / 32 GB RAM / 100 GB 临时卷）时，云端只需一个 `conda/mamba` 环境：
- `awscli`、`sra-tools`（`fasterq-dump`）、`seqtk`、`fastp`、`salmon`、`hisat2`、`samtools`、`bcftools`
- 参考资产：番茄 `Heinz 1706`（SL4.0 / ITAG4.0 或 Ensembl Plants 对应版本）基因组 + cDNA + 高表达保守单拷贝基因 BED 面板。
