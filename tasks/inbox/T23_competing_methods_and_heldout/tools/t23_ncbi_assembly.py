#!/usr/bin/env python3
"""T23 -- look up genome assemblies in the NCBI Assembly database (metadata only).

 usage: python -I -X utf8 t23_ncbi_assembly.py "<esearch term>" ["<term>" ...]

Prints accession, assembly name, organism / strain, status, RefSeq category, BioSample and the
public FTP directories (GenBank / RefSeq) for every hit.  No sequence is downloaded.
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


def esearch(db: str, term: str, retmax: int = 40) -> list[str]:
    body, status = lk.fetch(E + f"esearch.fcgi?db={db}&term={urllib.parse.quote(term)}&retmode=json&retmax={retmax}")
    time.sleep(0.4)
    return json.loads(body)["esearchresult"]["idlist"] if body else []


def esummary(db: str, ids: list[str]) -> dict:
    if not ids:
        return {}
    body, status = lk.fetch(E + f"esummary.fcgi?db={db}&id={','.join(ids)}&retmode=json")
    time.sleep(0.4)
    return json.loads(body)["result"] if body else {}


def show(term: str) -> None:
    ids = esearch("assembly", term)
    print(f"\n## assembly search: {term}  -> {len(ids)} hits")
    res = esummary("assembly", ids)
    for i in ids:
        r = res.get(i, {})
        if not isinstance(r, dict) or "assemblyaccession" not in r:
            continue
        strains = ", ".join(f"{s.get('type','')} {s.get('subtype','')} {s.get('subname','')}" for s in (r.get("infraspecieslist") or []))
        props = r.get("propertylist") or []
        cat = next((p.split(":", 1)[1].strip() for p in props if str(p).startswith("refseq_category")), "")
        print(f"  {r.get('assemblyaccession')} | {r.get('assemblyname')} | {r.get('organism')} | {strains} | {r.get('assemblystatus')} {r.get('assemblytype','')}"
              f" | refseq_cat={cat} | level={r.get('assemblylevel')}")
        print(f"      BioSample={r.get('biosampleaccn')} BioProject={r.get('bioprojectaccn')} submitter={(r.get('submitterorganization') or '')[:40]} "
              f"released={r.get('releasedate')} annotation={r.get('annotationdate')} contigs={r.get('contigcount')} genes={r.get('metagenomestats') or ''}")
        print(f"      FTP={r.get('ftppath_genbank')} | RefSeq={r.get('ftppath_refseq')}")


if __name__ == "__main__":
    for term in sys.argv[1:]:
        show(term)
