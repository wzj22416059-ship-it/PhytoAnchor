#!/usr/bin/env python3
"""
T02 Deterministic Verifier: Audits LLM-extracted tomato metadata for schema compliance,
controlled-vocabulary validity, and verbatim evidence-quote grounding before merging into data/canonical/.

Inputs:
  - data/canonical/tomato_samples_clean.csv
  - tasks/inbox/T02_tomato_meta/extracted_*.jsonl (passed via --input)

Outputs:
  - data/canonical/tomato_meta_enriched.csv (only verified rows merged; ungrounded flagged)
  - reports/T02_meta_verification_report.md
"""

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CLEAN_CSV = ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
OUT_CSV = ROOT / "data" / "canonical" / "tomato_meta_enriched.csv"
REPORT_MD = ROOT / "reports" / "T02_meta_verification_report.md"

PERTURBATION_ENUM = {
    "control_untreated", "heat", "cold", "drought_osmotic", "salt",
    "pathogen_biotic", "hormone_chemical", "light_photoperiod",
    "nutrient_mineral", "mechanical_wounding_graft",
    "fruit_load_pruning_cultivation", "genetic_perturbation_only",
    "other_perturbation", "not_stated",
}
STAGE_ENUM = {
    "seed_germination", "seedling_cotyledon", "vegetative_young",
    "vegetative_mature", "flowering_anthesis", "fruit_immature_green",
    "fruit_mature_green", "fruit_breaker_turning", "fruit_pink_orange",
    "fruit_red_ripe", "fruit_overripe_postharvest", "senescence", "not_stated",
}
LIB_ENUM = {"polyA", "rRNA_depleted", "total_RNA_unspecified", "not_stated"}


def normalize_ws(s: str) -> str:
    return " ".join((s or "").lower().split())


def main():
    ap = argparse.ArgumentParser(description="Verify T02 LLM metadata extractions")
    ap.add_argument("--input", required=True, help="Path to extracted_*.jsonl")
    args = ap.parse_args()

    in_jsonl = Path(args.input)
    if not in_jsonl.exists():
        print(f"[ERROR] Input not found: {in_jsonl}", file=sys.stderr)
        sys.exit(2)

    with open(CLEAN_CSV, encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        base_fields = list(reader.fieldnames)
        clean_rows = [r for r in reader if r.get("qc_status") != "EXCLUDE"]

    by_gsm = {r["gsm"]: r for r in clean_rows}

    extracted = {}
    parse_errors = 0
    with open(in_jsonl, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                obj = json.loads(line)
                gsm = obj.get("gsm", "").strip()
                if gsm:
                    extracted[gsm] = obj
            except Exception:
                parse_errors += 1

    status_counts = Counter()
    pert_after = Counter()
    stage_after = Counter()
    pert_before_missing = 0
    stage_before_missing = 0
    pert_rescued = 0
    stage_rescued = 0
    hallucination_examples = []

    extra_fields = [
        "t02_verify_status",
        "t02_perturbation_category",
        "t02_perturbation_detail",
        "t02_is_control_or_mock",
        "t02_developmental_stage",
        "t02_stage_detail",
        "t02_library_protocol_hint",
        "t02_confidence",
        "t02_evidence_quote",
    ]

    out_rows = []
    for row in clean_rows:
        gsm = row["gsm"]
        if row.get("treatment") == "not_stated":
            pert_before_missing += 1
        if row.get("stage") == "not_stated":
            stage_before_missing += 1

        rec = extracted.get(gsm)
        nr = dict(row)
        if not rec:
            status_counts["NOT_EXTRACTED"] += 1
            for ef in extra_fields:
                nr[ef] = ""
            nr["t02_verify_status"] = "NOT_EXTRACTED"
            out_rows.append(nr)
            continue

        pert = rec.get("perturbation_category", "")
        stg = rec.get("developmental_stage", "")
        lib = rec.get("library_protocol_hint", "not_stated")
        quote = (rec.get("evidence_quote") or "").strip()

        issues = []
        if pert not in PERTURBATION_ENUM:
            issues.append(f"invalid_pert:{pert}")
        if stg not in STAGE_ENUM:
            issues.append(f"invalid_stage:{stg}")
        if lib not in LIB_ENUM:
            issues.append(f"invalid_lib:{lib}")

        # Verbatim evidence grounding check
        raw_blob = normalize_ws(f"{row.get('title','')} {row.get('source','')} {row.get('chars','')}")
        needs_evidence = (pert != "not_stated") or (stg != "not_stated")
        if needs_evidence:
            if not quote:
                issues.append("missing_evidence_quote")
            elif normalize_ws(quote) not in raw_blob:
                issues.append("ungrounded_evidence_quote")

        if issues:
            vstatus = "FLAGGED:" + "|".join(issues)
            status_counts["FLAGGED"] += 1
            if len(hallucination_examples) < 15:
                hallucination_examples.append((gsm, row["gse"], vstatus, quote[:80]))
            # Do not promote unverified labels
            nr["t02_verify_status"] = vstatus
            nr["t02_perturbation_category"] = "not_stated"
            nr["t02_perturbation_detail"] = ""
            nr["t02_is_control_or_mock"] = ""
            nr["t02_developmental_stage"] = "not_stated"
            nr["t02_stage_detail"] = ""
            nr["t02_library_protocol_hint"] = "not_stated"
            nr["t02_confidence"] = rec.get("confidence", "")
            nr["t02_evidence_quote"] = quote
        else:
            status_counts["VERIFIED"] += 1
            nr["t02_verify_status"] = "VERIFIED"
            nr["t02_perturbation_category"] = pert
            nr["t02_perturbation_detail"] = rec.get("perturbation_detail", "")
            nr["t02_is_control_or_mock"] = str(bool(rec.get("is_control_or_mock", False)))
            nr["t02_developmental_stage"] = stg
            nr["t02_stage_detail"] = rec.get("stage_detail", "")
            nr["t02_library_protocol_hint"] = lib
            nr["t02_confidence"] = rec.get("confidence", "")
            nr["t02_evidence_quote"] = quote
            pert_after[pert] += 1
            stage_after[stg] += 1
            if row.get("treatment") == "not_stated" and pert != "not_stated":
                pert_rescued += 1
            if row.get("stage") == "not_stated" and stg != "not_stated":
                stage_rescued += 1

        out_rows.append(nr)

    with open(OUT_CSV, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=base_fields + extra_fields)
        w.writeheader()
        w.writerows(out_rows)

    n_ext = status_counts["VERIFIED"] + status_counts["FLAGGED"]
    lines = [
        "# T02 番茄元数据 LLM 重抽取确定性验真报告",
        "",
        f"- 审核输入：`{in_jsonl}`（JSON 解析错误行数：{parse_errors}）",
        f"- 洁净番茄 Bulk 总样本数：{len(clean_rows):,}，本次已抽取：{n_ext:,}",
        f"- **VERIFIED（通过枚举 + 原文逐字引证核验）**：**{status_counts['VERIFIED']:,}** ({status_counts['VERIFIED']/max(1,n_ext)*100:.1f}%)",
        f"- **FLAGGED（越界/无引证/幻觉拦截，未合入）**：**{status_counts['FLAGGED']:,}**",
        f"- 抢救原 `treatment=not_stated` 样本数：**{pert_rescued:,}** / {pert_before_missing:,}",
        f"- 抢救原 `stage=not_stated` 样本数：**{stage_rescued:,}** / {stage_before_missing:,}",
        "",
        "## 扰动类别分布（VERIFIED）",
        "",
    ]
    for k, v in pert_after.most_common():
        lines.append(f"- `{k}`: {v:,}")
    lines += ["", "## 发育期分布（VERIFIED）", ""]
    for k, v in stage_after.most_common():
        lines.append(f"- `{k}`: {v:,}")
    if hallucination_examples:
        lines += ["", "## 被拦截样本示例（前 15 条）", ""]
        for gsm, gse, st, q in hallucination_examples:
            lines.append(f"- `{gsm}` (`{gse}`): `{st}` | quote=`{q}`")

    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"[T02 Verify] VERIFIED={status_counts['VERIFIED']}, FLAGGED={status_counts['FLAGGED']}, pert_rescued={pert_rescued}, stage_rescued={stage_rescued}")
    print(f"Saved {OUT_CSV} and {REPORT_MD}")


if __name__ == "__main__":
    main()
