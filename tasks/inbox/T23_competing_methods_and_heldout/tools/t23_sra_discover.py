#!/usr/bin/env python3
"""T23 -- discover SRA studies matching a design and aggregate them by BioProject (metadata only).

 usage: python -I -X utf8 t23_sra_discover.py "<SRA esearch term>" [n]

Runs one SRA esearch (first n experiment UIDs, most recent first), reads the run summaries and
prints one line per BioProject: runs, layout mix, total Gb and the study title.
"""
from __future__ import annotations

import collections
import json
import re
import sys
import time
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib.util

_spec = importlib.util.spec_from_file_location("t23_lookup", Path(__file__).resolve().parent / "t23_lookup.py")
lk = importlib.util.module_from_spec(_spec)
sys.modules["t23_lookup"] = lk
_spec.loader.exec_module(lk)

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def main(argv: list[str]) -> int:
    term = argv[0]
    n = int(argv[1]) if len(argv) > 1 else 300
    body, st = lk.fetch(E + "esearch.fcgi?db=sra&term=" + urllib.parse.quote(term) + f"&retmode=json&retmax={n}")
    d = json.loads(body)["esearchresult"] if body else {}
    ids = d.get("idlist", [])
    print(f"SRA search: count={d.get('count')} fetched={len(ids)} (http {st})")
    by = collections.defaultdict(lambda: {"runs": 0, "gb": 0.0, "layout": collections.Counter(), "title": "", "study": set()})
    for start in range(0, len(ids), 100):
        chunk = ids[start:start + 100]
        body, st = lk.fetch(E + "esummary.fcgi?db=sra&id=" + ",".join(chunk) + "&retmode=json")
        time.sleep(0.4)
        res = json.loads(body)["result"] if body else {}
        for i in chunk:
            r = res.get(i, {})
            if not isinstance(r, dict):
                continue
            exp = r.get("expxml") or ""
            lay = re.search(r"<LIBRARY_LAYOUT>\s*<(\w+)", exp)
            strat = re.search(r"<LIBRARY_STRATEGY>([^<]+)", exp)
            bases = re.search(r'total_bases="(\d+)"', exp)
            bp = int(bases.group(1)) if bases else 0
            proj = re.search(r"<Bioproject>([^<]+)</Bioproject>", exp)
            study = re.search(r'<Study acc="([^"]+)"', exp)
            title = re.search(r'<Study acc="[^"]+" name="([^"]*)"', exp) or re.search(r"<Title>([^<]*)</Title>", exp)
            key = proj.group(1) if proj else "?"
            rec = by[key]
            rec["runs"] += 1
            rec["gb"] += bp / 1e9
            rec["layout"][(lay.group(1) if lay else "?") + "/" + (strat.group(1) if strat else "?")] += 1
            rec["title"] = rec["title"] or (title.group(1) if title else "")[:110]
            if study:
                rec["study"].add(study.group(1))
    for key, rec in sorted(by.items(), key=lambda kv: -kv[1]["runs"])[:25]:
        print(f"  {key:<16} runs={rec['runs']:<4} {rec['gb']:8.1f} Gb  {dict(rec['layout'])} study={sorted(rec['study'])} | {rec['title']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
