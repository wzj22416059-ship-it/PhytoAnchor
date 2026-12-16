#!/usr/bin/env python3
"""
Build & resolve AWS Wave-2 Tomato Manifest (~400 high-value samples):
  - All 34 new trichome samples (4 studies: fixes ASAT1-4 trichome gap)
  - All 265 new pericarp/ripening samples (25 studies: fruit ripening & carotenoid)
  - ~100 curated real IL/BIL samples from DAT01_metadata (GSE151451, GSE87162, GSE245472, GSE23562)

Output schema strictly matches scripts/cloud/02_run_pilot_batch.sh:
  gsm,gse,in_task2,in_task4,in_h2,tissue_v2,canonical_cultivar,platform,
  run_accession,study_accession,experiment_accession,library_layout,
  instrument_model,read_count,base_count,fastq_gb,sra_gb_est,s3_odp_uri,source_api
"""

import csv
import json
import random
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
IN_CSV = ROOT / "data" / "manifests" / "tomato_trichome_il_coexpr_v1.csv"
OUT_CSV = ROOT / "data" / "manifests" / "tomato_wave2_trichome_pericarp_il_srr_resolved.csv"
SUMMARY_JSON = ROOT / "data" / "manifests" / "tomato_wave2_summary.json"
UA = {"User-Agent": "PhytoAnchor/2.0 (tomato-wave2-srr-resolver)"}


def fetch_json(url: str, retries: int = 3) -> list:
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=30) as resp:
                txt = resp.read().decode("utf-8").strip()
                return json.loads(txt) if txt else []
        except Exception:
            if attempt == retries - 1:
                return []
            time.sleep(1.0 * (attempt + 1))
    return []


def select_wave2_gsms() -> list[dict]:
    rows = []
    with IN_CSV.open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            if str(r.get("already_in_pilot260", "")).lower() in ("true", "1", "yes"):
                continue
            rows.append(r)

    rng = random.Random(42)
    selected: dict[str, dict] = {}

    # 1. ALL 34 trichome samples
    for r in rows:
        if r["category"] == "trichome":
            selected.setdefault(r["gsm"], r)

    # 2. ALL 265 pericarp_ripening samples
    for r in rows:
        if r["category"] == "pericarp_ripening":
            selected.setdefault(r["gsm"], r)

    # 3. Curated real DAT01_metadata IL/BIL samples (~100 total)
    il_by_gse = defaultdict(list)
    for r in rows:
        if r["category"] == "il_bil" and r.get("source") == "DAT01_metadata":
            il_by_gse[r["gse"]].append(r)

    key_bil_tokens = ("6182", "6279", "6280", "6521", "6522", "6565", "6681", "6682", "6695", "IL12-2", "IL12_2", "M82", "LA0716", "pennellii")
    caps = {"GSE151451": 40, "GSE87162": 40}
    for gse, grp in sorted(il_by_gse.items()):
        cap = caps.get(gse, 25)
        grp_sorted = sorted(grp, key=lambda x: x["gsm"])
        priority = [r for r in grp_sorted if any(tok.lower() in (r.get("line_name", "") + " " + r.get("match_basis", "")).lower() for tok in key_bil_tokens)]
        rest = [r for r in grp_sorted if r not in priority]
        rng.shuffle(rest)
        picked = (priority + rest)[:cap]
        for r in picked:
            selected.setdefault(r["gsm"], r)

    return sorted(selected.values(), key=lambda x: (x["category"], x["gse"], x["gsm"]))


def query_ena_batch(gsms: list[str], batch_size: int = 30) -> dict[str, list[dict]]:
    results = defaultdict(list)
    fields = (
        "run_accession,sample_alias,experiment_accession,study_accession,"
        "library_layout,instrument_model,read_count,base_count,fastq_bytes,sra_bytes"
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
        data = fetch_json(url)
        for rec in data:
            alias = (rec.get("sample_alias") or "").strip()
            if alias:
                results[alias].append(rec)
        time.sleep(0.2)
    return results


def sum_bytes(val: str) -> int:
    tot = 0
    for part in str(val or "").split(";"):
        part = part.strip()
        if part.isdigit():
            tot += int(part)
    return tot


def main():
    chosen = select_wave2_gsms()
    gsms = [r["gsm"] for r in chosen]
    print(f"Selected {len(gsms)} unique new Wave-2 GSMs:", Counter(r["category"] for r in chosen))

    ena = query_ena_batch(gsms)
    out_cols = [
        "gsm", "gse", "in_task2", "in_task4", "in_h2", "tissue_v2",
        "canonical_cultivar", "platform", "run_accession", "study_accession",
        "experiment_accession", "library_layout", "instrument_model",
        "read_count", "base_count", "fastq_gb", "sra_gb_est", "s3_odp_uri", "source_api",
        "wave2_category", "line_name",
    ]

    out_rows = []
    resolved_gsms = set()
    unresolved_gsms = []
    total_sra_gb = 0.0
    total_fq_gb = 0.0
    srr_count = 0

    for r in chosen:
        gsm = r["gsm"]
        runs = ena.get(gsm, [])
        # Keep only SRR/ERR/DRR runs
        runs = [x for x in runs if (x.get("run_accession") or "").startswith(("SRR", "ERR", "DRR"))]
        if not runs:
            unresolved_gsms.append(gsm)
            out_rows.append({
                "gsm": gsm, "gse": r["gse"],
                "in_task2": r["category"] == "pericarp_ripening",
                "in_task4": r["category"] == "il_bil",
                "in_h2": r["category"] == "trichome",
                "tissue_v2": r.get("tissue_v2", ""),
                "canonical_cultivar": r.get("canonical_cultivar", ""),
                "platform": "",
                "run_accession": "", "study_accession": "", "experiment_accession": "",
                "library_layout": "", "instrument_model": "",
                "read_count": 0, "base_count": 0,
                "fastq_gb": 0.0, "sra_gb_est": 0.0,
                "s3_odp_uri": "", "source_api": "UNRESOLVED",
                "wave2_category": r["category"], "line_name": r.get("line_name", ""),
            })
            continue

        resolved_gsms.add(gsm)
        for run in runs:
            acc = run["run_accession"]
            srr_count += 1
            fq_b = sum_bytes(run.get("fastq_bytes", ""))
            sra_b = sum_bytes(run.get("sra_bytes", ""))
            fq_gb = round(fq_b / 1e9, 4)
            sra_gb = round((sra_b / 1e9) if sra_b > 0 else (fq_gb * 0.65), 4)
            total_fq_gb += fq_gb
            total_sra_gb += sra_gb
            s3_uri = f"s3://sra-pub-run-odp/sra/{acc}/{acc}" if acc.startswith("SRR") else ""
            out_rows.append({
                "gsm": gsm, "gse": r["gse"],
                "in_task2": r["category"] == "pericarp_ripening",
                "in_task4": r["category"] == "il_bil",
                "in_h2": r["category"] == "trichome",
                "tissue_v2": r.get("tissue_v2", ""),
                "canonical_cultivar": r.get("canonical_cultivar", ""),
                "platform": run.get("instrument_model", ""),
                "run_accession": acc,
                "study_accession": run.get("study_accession", ""),
                "experiment_accession": run.get("experiment_accession", ""),
                "library_layout": run.get("library_layout", "SINGLE") or "SINGLE",
                "instrument_model": run.get("instrument_model", ""),
                "read_count": run.get("read_count", 0) or 0,
                "base_count": run.get("base_count", 0) or 0,
                "fastq_gb": fq_gb,
                "sra_gb_est": sra_gb,
                "s3_odp_uri": s3_uri,
                "source_api": "ENA",
                "wave2_category": r["category"],
                "line_name": r.get("line_name", ""),
            })

    with OUT_CSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=out_cols)
        w.writeheader()
        w.writerows(out_rows)

    n_res = len(resolved_gsms)
    cat_res = Counter(r["wave2_category"] for r in out_rows if r["source_api"] != "UNRESOLVED")
    cat_gsm_res = {c: len({r["gsm"] for r in out_rows if r["source_api"] != "UNRESOLVED" and r["wave2_category"] == c}) for c in ("trichome", "pericarp_ripening", "il_bil")}
    # Measured T16 scaling: mean 541s/sample on 1 worker -> 541/3600/8 hours per sample on c6i.8xlarge (8 workers)
    est_hours_8w = round(n_res * 541 / 3600 / 8, 2)
    est_spot_usd = round(est_hours_8w * 0.55, 2)
    est_od_usd = round(est_hours_8w * 1.36, 2)

    summary = {
        "total_selected_gsms": len(gsms),
        "resolved_gsms": n_res,
        "unresolved_gsms": len(unresolved_gsms),
        "resolved_gsms_by_category": cat_gsm_res,
        "total_runs": srr_count,
        "total_sra_gb_est": round(total_sra_gb, 2),
        "total_fastq_gb": round(total_fq_gb, 2),
        "est_c6i_8xlarge_8w_hours": est_hours_8w,
        "est_spot_usd": est_spot_usd,
        "est_ondemand_usd": est_od_usd,
    }
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("WAVE-2 SUMMARY:", json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
