#!/usr/bin/env python3
"""T23 -- GEO DataSets search (metadata only).

 usage: python -I -X utf8 t23_geo_search.py "<esearch term>" [n]

Lists GEO series (GSE) with title, sample count, submission date and PubMed IDs.
"""
from __future__ import annotations

import json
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
    term, n = argv[0], (int(argv[1]) if len(argv) > 1 else 25)
    body, st = lk.fetch(E + "esearch.fcgi?db=gds&term=" + urllib.parse.quote(term) + f"&retmode=json&retmax={n}")
    d = json.loads(body)["esearchresult"] if body else {}
    print(f"GEO search {term!r}: http={st} count={d.get('count')} shown={len(d.get('idlist', []))}")
    ids = d.get("idlist", [])
    time.sleep(0.4)
    if not ids:
        return 0
    body, st = lk.fetch(E + "esummary.fcgi?db=gds&id=" + ",".join(ids) + "&retmode=json")
    res = json.loads(body)["result"] if body else {}
    for i in ids:
        r = res.get(i, {})
        if not isinstance(r, dict) or r.get("entrytype") != "GSE":
            continue
        pm = ",".join(str(p.get("value") if isinstance(p, dict) else p) for p in (r.get("pubmedids") or []))
        print(f"  {r.get('accession')} | n={r.get('n_samples')} | {r.get('pdat')} | tax={str(r.get('taxon'))[:30]} | PMIDs={pm} | {(r.get('title') or '')[:120]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
