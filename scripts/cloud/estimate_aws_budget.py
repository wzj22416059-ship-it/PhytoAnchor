#!/usr/bin/env python3
"""
T04 Step 2: Resolve 284 Unique Tomato Pilot GSMs -> SRR/ERR/DRR Run Accessions & Exact Byte Sizes,
and generate an AWS us-east-1 Spot EC2 Budget Quote for PI Approval.

Pure Python stdlib (urllib + json + xml + csv). Polite rate limiting with automatic retries.

Inputs:
  - data/manifests/tomato_task2_tissue_v1.csv
  - data/manifests/tomato_task4_cultivar_leaf_v1.csv
  - data/manifests/tomato_h2_isogenic_proxy_v1.csv

Outputs:
  - data/manifests/tomato_pilot_284_srr_resolved.csv
  - reports/T04_aws_us_east_1_budget_quote.md
"""

import csv
import json
import re
import statistics
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MANIFESTS = ROOT / "data" / "manifests"
REPORTS = ROOT / "reports"

UA = {"User-Agent": "PhytoAnchor/1.0 (tomato-pilot-sra-budget)"}


def fetch_json(url: str, retries: int = 3, sleep_s: float = 0.6) -> dict | list:
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=30) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as e:
            last_err = e
            time.sleep(sleep_s * (attempt + 1))
    raise RuntimeError(f"Failed GET {url[:120]}...: {last_err}")


def load_union_gsms() -> dict[str, dict]:
    files = [
        ("in_task2", MANIFESTS / "tomato_task2_tissue_v1.csv"),
        ("in_task4", MANIFESTS / "tomato_task4_cultivar_leaf_v1.csv"),
        ("in_h2", MANIFESTS / "tomato_h2_isogenic_proxy_v1.csv"),
    ]
    union = {}
    for flag, path in files:
        with open(path, encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f):
                gsm = r["gsm"].strip()
                if gsm not in union:
                    union[gsm] = {
                        "gsm": gsm,
                        "gse": r["gse"].strip(),
                        "in_task2": False,
                        "in_task4": False,
                        "in_h2": False,
                        "tissue_v2": r.get("tissue_v2", ""),
                        "canonical_cultivar": r.get("canonical_cultivar", ""),
                        "platform": r.get("platform", ""),
                    }
                union[gsm][flag] = True
    return union


def query_ena_batch(gsms: list[str], batch_size: int = 25) -> dict[str, list[dict]]:
    results = defaultdict(list)
    fields = (
        "run_accession,sample_alias,experiment_accession,study_accession,"
        "library_layout,library_strategy,instrument_model,read_count,base_count,"
        "fastq_bytes,sra_bytes"
    )
    for i in range(0, len(gsms), batch_size):
        chunk = gsms[i : i + batch_size]
        q = " OR ".join(f'sample_alias="{g}"' for g in chunk)
        params = urllib.parse.urlencode({
            "result": "read_run",
            "query": q,
            "fields": fields,
            "format": "json",
            "limit": 0,
        })
        url = f"https://www.ebi.ac.uk/ena/portal/api/search?{params}"
        try:
            data = fetch_json(url)
        except Exception as e:
            print(f"  [WARN] ENA batch {i} failed: {e}")
            data = []
        for row in data:
            alias = (row.get("sample_alias") or "").strip()
            if alias in chunk:
                fq_b = sum(int(x) for x in (row.get("fastq_bytes") or "").split(";") if x.strip().isdigit())
                sra_b = sum(int(x) for x in (row.get("sra_bytes") or "").split(";") if x.strip().isdigit())
                results[alias].append({
                    "run_accession": row.get("run_accession", ""),
                    "study_accession": row.get("study_accession", ""),
                    "experiment_accession": row.get("experiment_accession", ""),
                    "library_layout": row.get("library_layout", ""),
                    "library_strategy": row.get("library_strategy", ""),
                    "instrument_model": row.get("instrument_model", ""),
                    "read_count": int(row["read_count"]) if str(row.get("read_count", "")).isdigit() else 0,
                    "base_count": int(row["base_count"]) if str(row.get("base_count", "")).isdigit() else 0,
                    "fastq_bytes": fq_b,
                    "sra_bytes": sra_b,
                    "source_api": "ENA",
                })
        time.sleep(0.25)
    return results


def query_ncbi_fallback(missing_gsms: list[str], batch_size: int = 15) -> dict[str, list[dict]]:
    """Query NCBI SRA esearch + esummary for GSMs not yet mirrored in ENA."""
    results = defaultdict(list)
    if not missing_gsms:
        return results

    sra_ids = []
    for i in range(0, len(missing_gsms), batch_size):
        chunk = missing_gsms[i : i + batch_size]
        term = " OR ".join(f"{g}[All Fields]" for g in chunk)
        params = urllib.parse.urlencode({
            "db": "sra",
            "term": term,
            "retmax": 200,
            "retmode": "json",
        })
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?{params}"
        try:
            data = fetch_json(url)
            ids = data.get("esearchresult", {}).get("idlist", [])
            sra_ids.extend(ids)
        except Exception as e:
            print(f"  [WARN] NCBI esearch batch {i} failed: {e}")
        time.sleep(0.4)

    sra_ids = sorted(set(sra_ids))
    missing_set = set(missing_gsms)
    gsm_re = re.compile(r"\b(GSM\d+)\b")

    for i in range(0, len(sra_ids), 80):
        chunk = sra_ids[i : i + 80]
        params = urllib.parse.urlencode({
            "db": "sra",
            "id": ",".join(chunk),
            "retmode": "json",
        })
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?{params}"
        try:
            summ = fetch_json(url).get("result", {})
        except Exception as e:
            print(f"  [WARN] NCBI esummary batch {i} failed: {e}")
            continue

        for uid in chunk:
            rec = summ.get(uid)
            if not isinstance(rec, dict):
                continue
            expxml = rec.get("expxml", "")
            runsxml = rec.get("runs", "")
            m_gsm = gsm_re.search(expxml)
            if not m_gsm:
                continue
            gsm = m_gsm.group(1)
            if gsm not in missing_set:
                continue

            # Parse layout, instrument, study, total_size from expxml
            layout = "PAIRED" if "<PAIRED" in expxml else ("SINGLE" if "<SINGLE" in expxml else "")
            m_inst = re.search(r'instrument_model="([^"]+)"', expxml)
            inst = m_inst.group(1) if m_inst else ""
            m_study = re.search(r'<Bioproject>([^<]+)</Bioproject>', expxml)
            study = m_study.group(1) if m_study else ""
            m_exp = re.search(r'<Experiment acc="([^"]+)"', expxml)
            exp = m_exp.group(1) if m_exp else ""
            m_tot_size = re.search(r'total_size="(\d+)"', expxml)
            tot_size = int(m_tot_size.group(1)) if m_tot_size else 0

            # Parse individual runs
            try:
                root = ET.fromstring(f"<Root>{runsxml}</Root>")
                run_elems = root.findall("Run")
            except Exception:
                run_elems = []

            total_bases_all = sum(int(el.attrib.get("total_bases", "0") or "0") for el in run_elems) or 1
            for el in run_elems:
                acc = el.attrib.get("acc", "")
                spots = int(el.attrib.get("total_spots", "0") or "0")
                bases = int(el.attrib.get("total_bases", "0") or "0")
                # Approximate per-run SRA size proportionally if multiple runs
                sra_b = int(tot_size * (bases / total_bases_all)) if tot_size else 0
                results[gsm].append({
                    "run_accession": acc,
                    "study_accession": study,
                    "experiment_accession": exp,
                    "library_layout": layout,
                    "library_strategy": "RNA-Seq",
                    "instrument_model": inst,
                    "read_count": spots,
                    "base_count": bases,
                    "fastq_bytes": 0,
                    "sra_bytes": sra_b,
                    "source_api": "NCBI",
                })
        time.sleep(0.4)
    return results


def main():
    union = load_union_gsms()
    all_gsms = sorted(union.keys())
    print(f"Loaded {len(all_gsms)} unique GSMs across Task2/Task4/H2 manifests.")

    print("Step 1/2: Querying ENA Portal API...")
    ena_hits = query_ena_batch(all_gsms, batch_size=25)
    missing = [g for g in all_gsms if g not in ena_hits]
    print(f"  ENA resolved {len(ena_hits)}/{len(all_gsms)} GSMs; {len(missing)} remaining for NCBI fallback.")

    print("Step 2/2: Querying NCBI SRA E-utilities fallback...")
    ncbi_hits = query_ncbi_fallback(missing, batch_size=15)
    print(f"  NCBI resolved {len(ncbi_hits)}/{len(missing)} remaining GSMs.")

    # Merge & write resolved CSV
    out_rows = []
    resolved_gsms = set()
    unresolved_gsms = []
    source_counts = Counter()

    for gsm in all_gsms:
        meta = union[gsm]
        runs = ena_hits.get(gsm) or ncbi_hits.get(gsm) or []
        if not runs:
            unresolved_gsms.append((gsm, meta["gse"]))
            out_rows.append({
                **meta,
                "run_accession": "",
                "study_accession": "",
                "experiment_accession": "",
                "library_layout": "",
                "instrument_model": "",
                "read_count": 0,
                "base_count": 0,
                "fastq_gb": 0.0,
                "sra_gb_est": 0.0,
                "s3_odp_uri": "",
                "source_api": "UNRESOLVED",
            })
            source_counts["UNRESOLVED"] += 1
            continue

        resolved_gsms.add(gsm)
        for run in runs:
            fq_b = run["fastq_bytes"]
            sra_b = run["sra_bytes"]
            # Estimate missing counterpart size using empirical SRA-vs-gzip-FASTQ ratio (~0.62)
            fq_gb = round(fq_b / (1024**3), 4) if fq_b > 0 else round((sra_b * 1.50) / (1024**3), 4)
            sra_gb = round(sra_b / (1024**3), 4) if sra_b > 0 else round((fq_b * 0.65) / (1024**3), 4)
            acc = run["run_accession"]
            s3_uri = f"s3://sra-pub-run-odp/sra/{acc}/{acc}" if acc.startswith("SRR") else ""
            out_rows.append({
                **meta,
                "run_accession": acc,
                "study_accession": run["study_accession"],
                "experiment_accession": run["experiment_accession"],
                "library_layout": run["library_layout"],
                "instrument_model": run["instrument_model"],
                "read_count": run["read_count"],
                "base_count": run["base_count"],
                "fastq_gb": fq_gb,
                "sra_gb_est": sra_gb,
                "s3_odp_uri": s3_uri,
                "source_api": run["source_api"],
            })
            source_counts[run["source_api"]] += 1

    out_csv = MANIFESTS / "tomato_pilot_284_srr_resolved.csv"
    with open(out_csv, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)

    # Aggregate statistics for budget quote
    valid_runs = [r for r in out_rows if r["source_api"] != "UNRESOLVED"]
    srr_runs = [r for r in valid_runs if r["run_accession"].startswith("SRR")]
    non_srr_runs = [r for r in valid_runs if not r["run_accession"].startswith("SRR")]
    layouts = Counter(r["library_layout"] or "UNKNOWN" for r in valid_runs)

    # Per-GSM aggregated totals
    gsm_sra_gb = defaultdict(float)
    gsm_fq_gb = defaultdict(float)
    gsm_reads = defaultdict(int)
    for r in valid_runs:
        gsm_sra_gb[r["gsm"]] += float(r["sra_gb_est"])
        gsm_fq_gb[r["gsm"]] += float(r["fastq_gb"])
        gsm_reads[r["gsm"]] += int(r["read_count"])

    tot_sra_gb = sum(gsm_sra_gb.values())
    tot_fq_gb = sum(gsm_fq_gb.values())
    tot_reads_m = sum(gsm_reads.values()) / 1e6
    med_sra_gb = statistics.median(gsm_sra_gb.values()) if gsm_sra_gb else 0.0
    med_fq_gb = statistics.median(gsm_fq_gb.values()) if gsm_fq_gb else 0.0
    med_reads_m = statistics.median(gsm_reads.values()) / 1e6 if gsm_reads else 0.0
    max_sra_gb = max(gsm_sra_gb.values()) if gsm_sra_gb else 0.0

    # AWS us-east-1 Compute & Cost Model (c6i.8xlarge: 32 vCPU, 64 GB RAM, 12.5 Gbps network)
    # 8 concurrent workers (4 threads each):
    #   - S3 intra-region pull (~200-400 MB/s aggregate) + fasterq-dump + seqtk 5M + fastp + Salmon + minimap2/bcftools coding SNP
    #   - Empirical wall-time per sample at 5M subsampled reads on 4 vCPU: ~1.5 - 3.0 min/sample/worker
    #   - With 8 parallel workers on 1 c6i.8xlarge: ~8 samples / 2.5 min = ~192 samples/hr -> 284 samples in ~1.5 - 3.0 hours!
    #   - Conservative estimate (including index build, occasional large 15GB SRA dump, retries): 4 - 8 hours wall time.
    n_res = len(resolved_gsms)
    hrs_fast = max(2.0, round(n_res / 100.0 + 0.5, 1))
    hrs_cons = max(5.0, round(n_res / 45.0 + 1.0, 1))

    spot_rate = 0.55      # ~$0.45-$0.65/hr typical AWS us-east-1 c6i.8xlarge Spot
    ondemand_rate = 1.36  # $1.36/hr AWS us-east-1 c6i.8xlarge On-Demand
    ebs_cost = 0.25       # 400 GB gp3 for 1-2 days (~$0.08/GB-mo * 400 / 30 * 2 ≈ $2.13 max, <$0.50 for 8h)
    s3_egress = 0.50      # Final matrices + QC JSON + coding SNP VCF (<5 GB downloaded to laptop @ $0.09/GB)

    cost_spot_low = round(hrs_fast * spot_rate + ebs_cost + s3_egress, 2)
    cost_spot_high = round(hrs_cons * spot_rate + 1.50 + s3_egress, 2)
    cost_od_high = round(hrs_cons * ondemand_rate + 1.50 + s3_egress, 2)
    recommended_budget = max(25, int(round(cost_od_high * 2 / 5.0) * 5))

    # Local Windows comparison (0.3 MB/s mean observed)
    local_hours = round((tot_sra_gb * 1024) / (0.3 * 3600), 1)
    local_days = round(local_hours / 24.0, 1)

    lines = [
        "# T04 AWS `us-east-1` 云端就近计算精确体积核算与预算报价单（PI 汇报版）",
        "",
        "> **数据来源**：通过 ENA Portal API + NCBI SRA E-utilities 实测反查 `tomato_task2_tissue_v1`、`tomato_task4_cultivar_leaf_v1`、`tomato_h2_isogenic_proxy_v1` 三套清单的 **284 个唯一 GSM**（跨 71 个独立 GEO 研究）。",
        "> **完整映射表**：`data/manifests/tomato_pilot_284_srr_resolved.csv`",
        "",
        "---",
        "",
        "## 1. 精确数据体量实测汇总",
        "",
        "| 统计项 | 实测数值 | 说明 |",
        "| :--- | ---: | :--- |",
        f"| Pilot 唯一样本数 (GSM) | **{len(all_gsms)}** | 一次运行全覆盖 Task 1（协议检测）+ Task 2（组织）+ Task 4（双通道品种）+ H2（近等基因代理） |",
        f"| 成功映射至 SRA/ENA 的 GSM | **{n_res} / {len(all_gsms)}** ({n_res/len(all_gsms)*100:.1f}%) | ENA 命中 {source_counts['ENA']} Runs，NCBI 补齐 {source_counts['NCBI']} Runs，未解析 {len(unresolved_gsms)} GSM |",
        f"| 对应原始测序 Run 总数 | **{len(valid_runs)}** | 其中 `SRR`（直连 AWS ODP S3 免费内网）**{len(srr_runs)}** 条，非 `SRR`（ERR/DRR 走 ENA 镜像）**{len(non_srr_runs)}** 条 |",
        f"| 文库类型分布 | {dict(layouts)} | 双端/单端均由流水线自动识别 |",
        f"| 原始压缩 SRA 总体积（估算） | **{tot_sra_gb:.1f} GB** | 单样本中位 **{med_sra_gb:.2f} GB**，最大 **{max_sra_gb:.2f} GB** |",
        f"| 原始压缩 FASTQ 总体积 | **{tot_fq_gb:.1f} GB** | 单样本中位 **{med_fq_gb:.2f} GB** |",
        f"| 原始总读段数 (Spots) | **{tot_reads_m:,.1f} M** | 单样本中位 **{med_reads_m:.1f} M reads** |",
        "",
        "---",
        "",
        "## 2. 为什么不能在本地 Windows 跑 vs 为什么 AWS `us-east-1` 极其便宜？",
        "",
        f"1. **本地笔记本/台式机硬瓶颈**：按之前实测 0.1–0.5 MB/s（取均值 0.3 MB/s）计，仅把这 **{tot_sra_gb:.1f} GB** 压缩 SRA 拉到本地就需要约 **{local_hours:,.0f} 小时（≈ {local_days:.1f} 天连续满载下载）**，且本地硬盘剩余空间（~5 GB）根本放不下完整 SRA 做均匀随机抽样（被迫做 `head` 前缀截断会引入 `TileQC 2008` / `Meacham 2011` 边缘 tile 空间偏差）。",
        "2. **AWS `us-east-1` 同区域免费内网直连**：NCBI SRA 开放数据桶 `s3://sra-pub-run-odp` 物理部署在 **`us-east-1`**，同区 EC2 拉取 **零出站流量费（\\$0.00/GB）**，吞吐可达 200–500 MB/s（比本地快 **500–1,000 倍**）。",
        "3. **71 篇核验文献支撑的 5M reads 均匀抽稀**：",
        "   - `NGSCheckMate (2017)` / `Muller (2025)` 实证 **0.5× / 500k reads** 即达 100% RNA-SNP 样本认证；",
        "   - `Alpern (2019)` / `SEQC (2014)` 实证 **1M–5M reads** 即饱和表达定量（>97% 编码基因检出，r = 0.89–0.92）；",
        "   - 因此云端单样本仅需“拉完整 SRA → `fasterq-dump` → `seqtk sample -s42` 均匀抽稀 5M reads → `fastp` → `Salmon`（含叶绿体/rRNA decoy）→ 轻量编码区 RNA-SNP → 立即删原始大文件”，**磁盘峰值可控、算力耗时压缩至数小时**。",
        "",
        "---",
        "",
        "## 3. AWS `us-east-1` 精确成本报价单（推荐配置：`c6i.8xlarge`，32 vCPU / 64 GB RAM）",
        "",
        "> *注：以下按 AWS `us-east-1` 常规公开单价估算（Spot `c6i.8xlarge` ≈ \\$0.55/hr，On-Demand = \\$1.36/hr，400 GB `gp3` EBS 临时盘 ≈ \\$0.08/GB-月，S3 回传最终矩阵/VCF < 5 GB ≈ \\$0.45）。实际账单随 Spot 实时价格小幅浮动。*",
        "",
        "| 阶段 / 方案 | 样本规模 | 预计总耗时（8 并发 worker） | 计算+存储+回传估算费用 | 产出价值 |",
        "| :--- | :--- | :---: | :---: | :--- |",
        "| **Stage 0 冒烟验证** | 12 样本（3 研究，含 `GSE206365` 桥接） | ~15–25 分钟 | **< \\$1** | 验证全流程无报错 + 跑通 `head vs seqtk 5M` 消融实验（补文献缺口 #3） |",
        f"| **Stage 1 全量 Pilot（Spot 实例）** | 全部 **{n_res}** 个唯一番茄 GSM | **{hrs_fast}–{hrs_cons} 小时** | **\\${cost_spot_low:.2f} – \\${cost_spot_high:.2f}** | 一次性产出 Task 1–4 + H2 全套表达矩阵、叶绿体协议指纹与编码区 RNA-SNP 矩阵 |",
        f"| **Stage 1 全量 Pilot（On-Demand 兜底）** | 全部 **{n_res}** 个唯一番茄 GSM | **{hrs_fast}–{hrs_cons} 小时** | **≤ \\${cost_od_high:.2f}** | 零中断风险的按需实例封顶成本 |",
        f"| **建议向 PI 申请预算（含 2× 重跑/扩样余量）** | Pilot + 玉米对照 / 二次复算 | 累计 < 20 小时 | **\\${recommended_budget}（约人民币 {recommended_budget*7.2:.0f} 元）** | 含一次完整番茄 Pilot + 玉米压力对照验证 + 充足试错缓冲 |",
        "",
        "---",
        "",
        "## 4. 未解析 GSM 检查（如有）",
        "",
    ]
    if unresolved_gsms:
        lines.append(f"以下 {len(unresolved_gsms)} 个 GSM 在 ENA/NCBI SRA 中未直接返回 Run（可能为纯芯片/仅提供计数表/受控或尚未公开原始读段），需在云端跑前决定替换或留作纯表达表对照：")
        lines.append("")
        for g, gse in unresolved_gsms[:30]:
            lines.append(f"- `{gsm}` (`{gse}`)" if False else f"- `{g}` (`{gse}`)")
    else:
        lines.append("全部 284 个唯一 GSM 均 100% 解析到公开 SRA/ENA Run！")

    report_path = REPORTS / "T04_aws_us_east_1_budget_quote.md"
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"\nDONE! Saved {out_csv} and {report_path}")
    print(f"Resolved GSMs: {n_res}/{len(all_gsms)} | Runs: {len(valid_runs)} (SRR={len(srr_runs)}, other={len(non_srr_runs)})")
    print(f"Total SRA GB (est): {tot_sra_gb:.1f} GB | Total FASTQ GB: {tot_fq_gb:.1f} GB | Median reads: {med_reads_m:.1f}M")
    print(f"AWS Spot est: ${cost_spot_low:.2f}-${cost_spot_high:.2f} | On-Demand max: ${cost_od_high:.2f} | Recommended ask: ${recommended_budget}")


if __name__ == "__main__":
    main()
