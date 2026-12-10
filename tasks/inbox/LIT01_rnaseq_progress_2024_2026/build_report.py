#!/usr/bin/env python3
"""Render the LIT01 report from registry metadata plus the hand-written curation file.

No bibliographic field is typed by hand: title, journal, year, authors, preprint
status and DOI all come from the verification files written by verify_dois.py
(Crossref / DataCite) and the Europe PMC enrichment.  curation.json holds only the
judgements (pipeline stage, priority, what the paper found, how PhytoAnchor can use
it).  The builder refuses to run if

  * a curated DOI is not in the verified set,
  * a verified DOI is neither included nor listed under "skipped", or
  * an included DOI is already in docs/verified_papers.json.

Inputs (same folder)
  verification_*.json      one file per search topic
  epmc_enrichment.json     Europe PMC abstract / citations / pub types per DOI
  curation_*.json          hand-written judgements, one file per search topic
  report_template.md       narrative with {{...}} placeholders
  library_audit.json       re-check of docs/verified_papers.json

Outputs
  REPORT_LIT01_RNASEQ_2024_2026.md
  proposed_additions_verified_papers.json
  evidence_table.tsv
  build_summary.json

Run isolated (standard library only):
  python -I -X utf8 build_report.py
"""
from __future__ import annotations

import csv
import html
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
LIBRARY = REPO / "docs" / "verified_papers.json"
TEMPLATE = HERE / "report_template.md"
REPORT = HERE / "REPORT_LIT01_RNASEQ_2024_2026.md"
ADDITIONS = HERE / "proposed_additions_verified_papers.json"
EVIDENCE = HERE / "evidence_table.tsv"
SUMMARY = HERE / "build_summary.json"

STAGES = [
    ("S1", "S1_data_acquisition", "数据获取：档案库与再处理可用性"),
    ("S2", "S2_metadata", "元数据：质量、自动抽取、本体"),
    ("S3", "S3_library_protocol", "建库与平台偏差、协议推断"),
    ("S4", "S4_qc", "质控：指标、污染与错标筛查"),
    ("S5", "S5_alignment_quantification", "比对与定量：参考序列、注释版本、算法"),
    ("S6", "S6_depth_sampling", "测序深度与抽样"),
    ("S7", "S7_integration_normalization", "跨研究整合与归一化"),
    ("S8", "S8_evaluation_protocol", "评测协议：泄漏、共线、基线、度量"),
    ("S9", "S9_identity_fingerprint", "身份指纹：RNA-SNP、k-mer、错标检测"),
    ("S10", "S10_prediction_models", "预测模型与基础模型"),
    ("S11", "S11_biological_context", "生物学上下文与 H2：等位基因特异表达、去卷积"),
    ("S12", "S12_downstream_interpretation", "下游复用：差异表达、转录本层级、通路打分"),
    ("S13", "S13_plant_resources", "植物与作物专用资源"),
]
STAGE_LABEL = {key: label for _, key, label in STAGES}
STAGE_ORDER = {key: i for i, (_, key, _) in enumerate(STAGES)}
TOPIC_LABEL = {
    "A1_integration_eval": "跨研究整合、批次效应、评测方法、公共数据再处理",
    "A2_qc_tech": "质控、测序技术、深度与抽样、档案库",
    "A3_models": "基础模型、表型预测、基线",
    "A4_plant_identity": "植物资源、泛基因组、RNA-seq 分型、k-mer、元数据标准",
    "A5_analysis_interpretation": "比对定量算法、差异表达、通路解读、去卷积",
    "A6_metadata": "元数据自动抽取、质量、本体、LLM 可靠性",
    "G_gapfill": "定向补查（Crossref 标题检索）",
    "G2_published_versions": "正式版补核与新发现",
}
PRIORITY_LABEL = {"A": "立即可用", "B": "值得跟进", "C": "背景了解"}
PRIORITY_ORDER = {"A": 0, "B": 1, "C": 2}
READING_LABEL = {"self": "本人读摘要", "self_fulltext": "本人读全文", "agent": "子代理读摘要"}


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def first_surname(authors: list[str]) -> str:
    if not authors:
        return "(无作者信息)"
    return authors[0].split(",")[0].split(" ")[0].strip()


def clean(text: str | None) -> str:
    """Registry strings keep HTML entities (some doubly escaped); collapse whitespace."""
    return re.sub(r"\s+", " ", html.unescape(html.unescape(text or ""))).strip()


def cell(text: str | None) -> str:
    """One table cell on one line."""
    return clean(text).replace("|", "／")


def evidence_label(meta: dict, epmc: dict | None) -> str:
    pub_types = (epmc or {}).get("pubTypes") or []
    parts = ["预印本" if meta.get("is_preprint") else "同行评议"]
    if any("review" in p.lower() for p in pub_types):
        parts.append("综述")
    return "·".join(parts)


def main() -> int:
    verified: dict[str, dict] = {}
    topic_of: dict[str, str] = {}
    for path in sorted(HERE.glob("verification_*.json")):
        for rec in load_json(path):
            if rec.get("status") == "ok" and rec.get("doi"):
                verified[rec["doi"].lower()] = rec
                topic_of.setdefault(rec["doi"].lower(), path.stem.replace("verification_", ""))
    enrichment = {}
    for path in sorted(HERE.glob("epmc_enrichment*.json")):
        enrichment.update(load_json(path))
    curation = {"entries": [], "skipped": {}}
    for path in sorted(HERE.glob("curation_*.json")):  # one file per search topic
        part = load_json(path)
        curation["entries"].extend(part.get("entries", []))
        curation["skipped"].update(part.get("skipped", {}))
    library_dois = {str(it.get("doi")).lower() for it in load_json(LIBRARY)}

    # ---- integrity gates --------------------------------------------------
    problems = []
    included = [c for c in curation["entries"] if c.get("decision", "include") == "include"]
    skipped = {c["doi"].lower(): c for c in curation["entries"] if c.get("decision") == "skip"}
    skipped.update({d.lower(): {"doi": d, "skip_reason": r} for d, r in curation.get("skipped", {}).items()})
    for c in included:                      # a DOI found by several searches is curated once
        skipped.pop(c["doi"].lower(), None)
    curated = {c["doi"].lower() for c in curation["entries"]}
    for doi in curated - set(verified):
        problems.append(f"curated DOI is not in the verified set: {doi}")
    for doi in set(verified) - curated - set(skipped):
        problems.append(f"verified DOI is neither included nor skipped: {doi}")
    for c in included:
        if c["doi"].lower() in library_dois:
            problems.append(f"included DOI is already in docs/verified_papers.json: {c['doi']}")
        if c.get("stage") not in STAGE_LABEL:
            problems.append(f"unknown stage for {c['doi']}: {c.get('stage')}")
        if c.get("priority") not in PRIORITY_LABEL:
            problems.append(f"unknown priority for {c['doi']}: {c.get('priority')}")
        for field in ("finding", "use"):
            if not (c.get(field) or "").strip():
                problems.append(f"empty '{field}' for {c['doi']}")
    if problems:
        print("BUILD REFUSED:")
        for p in problems:
            print("  -", p)
        return 1

    # ---- one row per included paper ---------------------------------------
    rows = []
    for c in included:
        doi = c["doi"].lower()
        meta = verified[doi]["meta"]
        epmc = enrichment.get(doi) or {}
        row = dict(c)
        row.update({
            "meta": meta, "epmc": epmc, "topic": topic_of.get(doi, ""),
            "surname": first_surname([clean(a) for a in meta.get("authors") or []]),
            "year": meta.get("year"), "journal": clean(meta.get("journal")),
            "evidence": evidence_label(meta, epmc),
            "published_version_doi": meta.get("published_version_doi"),
            "reading_label": READING_LABEL.get(c.get("reading", "self"), c.get("reading", "")),
        })
        rows.append(row)
    order = lambda r: (STAGE_ORDER[r["stage"]], PRIORITY_ORDER[r["priority"]], -(r["year"] or 0))
    rows.sort(key=order)

    def cite(r: dict) -> str:
        text = f"{r['surname']} 等 ({r['year']}) **{cell(r.get('short') or r['meta'].get('title'))}**"
        text += f" · {r['journal']} · [{r['doi']}](https://doi.org/{r['doi']})"
        if r.get("reading_note"):
            text += f" {r['reading_note']}"
        return text

    def table(stage: str) -> str:
        lines = ["| 优先级 | 文献 | 发现 | PhytoAnchor 可用之处 | 注意 |", "|---|---|---|---|---|"]
        for r in (x for x in rows if x["stage"] == stage):
            note = cell(r.get("caveat"))
            if r.get("published_version_doi"):
                note = (note + " " if note else "") + f"已有正式版：{r['published_version_doi']}"
            lines.append(
                f"| {PRIORITY_LABEL[r['priority']]} | {cite(r)} | {cell(r['finding'])} | "
                f"{cell(r['use'])} | {note} |")
        return "\n".join(lines)

    def counts_table() -> str:
        lines = ["| 环节 | 立即可用 | 值得跟进 | 背景了解 | 小计 |", "|---|---|---|---|---|"]
        tot = {"A": 0, "B": 0, "C": 0}
        for _, key, label in STAGES:
            n = {p: sum(1 for r in rows if r["stage"] == key and r["priority"] == p) for p in "ABC"}
            for p in "ABC":
                tot[p] += n[p]
            lines.append(f"| {label} | {n['A']} | {n['B']} | {n['C']} | {n['A'] + n['B'] + n['C']} |")
        lines.append(f"| **合计** | **{tot['A']}** | **{tot['B']}** | **{tot['C']}** | **{len(rows)}** |")
        return "\n".join(lines)

    def topics_table() -> str:
        lines = ["| 专题 | 核验通过 | 入选 |", "|---|---|---|"]
        for key, label in TOPIC_LABEL.items():
            n_verified = sum(1 for d in verified if topic_of[d] == key)
            lines.append(f"| {label} | {n_verified} | {sum(1 for r in rows if r['topic'] == key)} |")
        lines.append(f"| **合计** | **{len(verified)}** | **{len(rows)}** |")
        return "\n".join(lines)

    def index_table() -> str:
        lines = ["| 年份 | 文献 | 环节 | 优先级 | 证据 |", "|---|---|---|---|---|"]
        for r in sorted(rows, key=lambda x: (-(x["year"] or 0), STAGE_ORDER[x["stage"]], x["surname"])):
            lines.append(f"| {r['year']} | {cell(r['meta'].get('title'))} · [{r['meta']['doi']}]"
                         f"(https://doi.org/{r['meta']['doi']}) | {STAGE_LABEL[r['stage']].split('：')[0]} | "
                         f"{PRIORITY_LABEL[r['priority']]} | {r['evidence']} |")
        return "\n".join(lines)

    def skipped_table() -> str:
        lines = ["| DOI | 题名 | 不入选原因 |", "|---|---|---|"]
        for doi, s in sorted(skipped.items()):
            meta = (verified.get(doi) or {}).get("meta") or {}
            lines.append(f"| {doi} | {cell(meta.get('title'))} | {cell(s.get('skip_reason'))} |")
        return "\n".join(lines)

    n_preprint = sum(1 for r in rows if r["meta"].get("is_preprint"))
    values = {f"{{{{{k}}}}}": str(v) for k, v in {
        "N_VERIFIED": len(verified), "N_INCLUDED": len(rows), "N_SKIPPED": len(verified) - len(rows),
        "N_PREPRINT": n_preprint, "N_PEER": len(rows) - n_preprint,
        "PRIORITY_A": sum(1 for r in rows if r["priority"] == "A"),
        "PRIORITY_B": sum(1 for r in rows if r["priority"] == "B"),
        "PRIORITY_C": sum(1 for r in rows if r["priority"] == "C"),
        "SELF_ABSTRACT": sum(1 for r in rows if r.get("reading", "self") == "self"),
        "SELF_FULLTEXT": sum(1 for r in rows if r.get("reading") == "self_fulltext"),
        "PRE_2024": sum(1 for r in rows if (r["year"] or 9999) < 2024),
    }.items()}
    text = TEMPLATE.read_text(encoding="utf-8")
    text = re.sub(r"\{\{TABLE:([A-Za-z0-9_]+)\}\}", lambda m: table(m.group(1)), text)
    text = text.replace("{{COUNTS_TABLE}}", counts_table()).replace("{{SKIPPED_TABLE}}", skipped_table())
    text = text.replace("{{TOPICS_TABLE}}", topics_table()).replace("{{INDEX_TABLE}}", index_table())
    for key, val in values.items():
        text = text.replace(key, val)
    dangling = re.findall(r"\{\{[^}]+\}\}", text)
    if dangling:
        print("BUILD REFUSED: unresolved placeholders:", sorted(set(dangling)))
        return 1
    REPORT.write_text(text, encoding="utf-8")

    # ---- proposed additions in the schema of docs/verified_papers.json ----
    additions = []
    for r in rows:
        m, e = r["meta"], r["epmc"]
        abstract = clean(e.get("abstract") or m.get("abstract"))
        if not abstract and r.get("abstract_from_doi"):  # same paper, abstract only deposited for another version
            abstract = clean(verified[r["abstract_from_doi"].lower()]["meta"].get("abstract"))
        entry = {
            "doi": m["doi"], "title": clean(m["title"]), "journal": clean(m["journal"]), "year": m["year"],
            "authors": ", ".join(clean(a) for a in (m.get("authors") or [])[:12]),
            "abstract": abstract, "src": m["agency"],
        }
        if m["is_preprint"]:
            entry["publication_status"] = "preprint"
        if e.get("pmcid"):
            entry["pmcid"] = e["pmcid"]
        if e.get("isOpenAccess"):
            entry["isOA"] = True
        if e.get("pmid"):
            entry["pmid"] = e["pmid"]
        entry["lit01"] = {"stage": r["stage"], "priority": r["priority"], "reading_depth": r.get("reading", "self"),
                          "cited_by_europe_pmc": e.get("citedByCount"),
                          "published_version_doi": r.get("published_version_doi")}
        additions.append(entry)
    ADDITIONS.write_text(json.dumps(additions, ensure_ascii=False, indent=1), encoding="utf-8")

    with EVIDENCE.open("w", encoding="utf-8", newline="") as fh:
        columns = ["stage", "priority", "doi", "title", "year", "journal", "evidence", "cited_by",
                   "pmcid", "reading_depth", "finding", "phytoanchor_use", "caveat", "search_topic"]
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for r in rows:
            writer.writerow({
                "stage": r["stage"], "priority": r["priority"], "doi": r["meta"]["doi"],
                "title": clean(r["meta"]["title"]), "year": r["year"], "journal": clean(r["journal"]),
                "evidence": r["evidence"], "cited_by": r["epmc"].get("citedByCount"),
                "pmcid": r["epmc"].get("pmcid"), "reading_depth": r["reading_label"],
                "finding": r["finding"], "phytoanchor_use": r["use"], "caveat": r.get("caveat", ""),
                "search_topic": r["topic"]})

    summary = {"verified_dois": len(verified), "included": len(rows), "skipped": len(verified) - len(rows),
               "preprints_included": n_preprint,
               "by_priority": {p: sum(1 for r in rows if r["priority"] == p) for p in "ABC"},
               "by_stage": {key: sum(1 for r in rows if r["stage"] == key) for _, key, _ in STAGES},
               "by_year": {str(y): sum(1 for r in rows if r["year"] == y) for y in sorted({r["year"] for r in rows if r["year"]})},
               "with_abstract": sum(1 for a in additions if a["abstract"])}
    SUMMARY.write_text(json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except (AttributeError, ValueError):
        pass
    sys.exit(main())
