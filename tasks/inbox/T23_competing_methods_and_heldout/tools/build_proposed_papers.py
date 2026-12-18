#!/usr/bin/env python3
"""T23 -- assemble proposed_papers.json from the live verification evidence.

Schema is the one used by docs/verified_papers.json (doi, title, journal, year, authors, abstract, src,
plus optional pmid / pmcid / isOA).  Every DOI was resolved live through Crossref or DataCite on
2026-12-19; titles were compared against the registry (similarity 1.0 for all 25).  An extra `t23`
object records the topic, the venue note for arXiv-registered conference papers and the check time.

 usage: python -I -X utf8 build_proposed_papers.py
"""
from __future__ import annotations

import json
from pathlib import Path

TASK = Path(__file__).resolve().parents[1]
EV = TASK / "evidence"
REPO = TASK.parents[2]
CHECKED = "2026-12-19"
VENUE = {  # conference venues: evidence recorded in the report
    "10.48550/arxiv.1705.08500": "NeurIPS 2017 (title listed on papers.nips.cc/paper_files/paper/2017)",
    "10.48550/arxiv.1901.09192": "ICML 2019, PMLR v97 (title listed on proceedings.mlr.press/v97/)",
    "10.48550/arxiv.1805.08206": "ICLR 2019 per arXiv author comment; OpenReview returned 403 at check time",
    "10.48550/arxiv.2211.15259": "ICLR 2023 (oral) per arXiv journal_ref field",
}


def main() -> None:
    enrich = json.loads((EV / "epmc_enrichment.json").read_text(encoding="utf-8"))
    library = {str(it.get("doi")).lower() for it in json.loads((REPO / "docs" / "verified_papers.json").read_text(encoding="utf-8"))}
    lit = {str(it.get("doi")).lower() for it in json.loads((TASK.parent / "LIT01_rnaseq_progress_2024_2026" / "proposed_additions_verified_papers.json").read_text(encoding="utf-8"))}
    out = []
    for name in ("doi_verification_methods.json", "doi_verification_recent_plant.json"):
        for rec in json.loads((EV / name).read_text(encoding="utf-8")):
            if rec.get("status") != "ok":
                continue
            m, src = rec["meta"], rec["input"]
            e = enrich.get(rec["doi"]) or {}
            assert rec["doi"].lower() not in library, rec["doi"]
            out.append({
                "doi": m["doi"], "title": m["title"], "journal": m["journal"], "year": m["year"],
                "authors": ", ".join(m["authors"][:12]),
                "abstract": e.get("abstract") or m.get("abstract"),
                "src": m["agency"], "pmid": e.get("pmid"), "pmcid": e.get("pmcid"), "isOA": e.get("isOpenAccess"),
                "publication_status": "preprint" if m.get("is_preprint") else "peer_reviewed",
                "t23": {"topic": src.get("topic"), "venue": VENUE.get(rec["doi"]), "verified": CHECKED,
                        "registry": m["agency"], "title_similarity": rec.get("title_similarity"),
                        "also_proposed_by_LIT01": rec["doi"].lower() in lit},
            })
    (TASK / "proposed_papers.json").write_text(json.dumps(out, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(f"proposed_papers.json: {len(out)} entries | already in library: 0 | also in LIT01 proposals: "
          f"{sum(1 for o in out if o['t23']['also_proposed_by_LIT01'])} | without abstract: {sum(1 for o in out if not o['abstract'])}")


if __name__ == "__main__":
    main()
