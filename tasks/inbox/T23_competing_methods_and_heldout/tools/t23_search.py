#!/usr/bin/env python3
"""T23 step -- resolve candidate papers to DOIs by Crossref bibliographic search.

A title typed from memory is only a search string. Nothing here is trusted until the
registry returns a record whose title matches; `verify` (verify_dois.py) then re-reads
every DOI and diffs it against docs/verified_papers.json.

 usage: python -I -X utf8 t23_search.py queries.json
 prints the top hits per query and saves them to _work/search_hits.json
"""
from __future__ import annotations

import importlib.util
import json
import sys
import urllib.parse
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("verify_dois", HERE / "verify_dois.py")
vd = importlib.util.module_from_spec(spec)
sys.modules["verify_dois"] = vd
spec.loader.exec_module(vd)

queries = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
opener = vd.make_opener(vd.default_proxy())
hits_all, seen = [], {}
for q in queries:
    url = vd.CROSSREF_SEARCH.format(q=urllib.parse.quote(q["query"]), n=q.get("rows", 5))
    if q.get("since"):
        url += "&filter=from-pub-date:" + q["since"]
    data, status = vd.get_json(url, opener)
    print(f"\n## {q['label']}  (since {q.get('since', '-')})")
    if data is None:
        print("   search failed:", status)
        continue
    for rank, item in enumerate(data["message"].get("items", []), 1):
        m = vd.parse_crossref(item)
        sim = vd.title_sim(q["query"], m["title"])
        first = (m["authors"] or [""])[0]
        print(f" {rank}. {m['doi']:<40} {str(m['year']):>4} sim={sim} [{m['type']}{'/preprint' if m['is_preprint'] else ''}] "
              f"{m['journal'][:45]} | {first}\n      {m['title'][:140]}")
        hits_all.append({"label": q["label"], "query": q["query"], "rank": rank, "sim": sim, "meta": m})
        seen.setdefault(q["label"], []).append(m["doi"])
Path(HERE.parent / "_work" / "search_hits.json").write_text(
    json.dumps(hits_all, ensure_ascii=False, indent=1), encoding="utf-8")
