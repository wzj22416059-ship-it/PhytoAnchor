#!/usr/bin/env python3
"""T23 -- NCBI Datasets genome reports (metadata only, no sequence).

 usage: python -I -X utf8 t23_ncbi_datasets.py report <accession>[,<accession>...]
       python -I -X utf8 t23_ncbi_datasets.py search "<organism or term>" [--refseq] [--reference]

`report` prints organism, assembly name, level, type, annotation, BioSample and FTP path for each
assembly; `search` lists assemblies by organism name (optionally only RefSeq / reference genomes).
"""
from __future__ import annotations

import json
import sys
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib.util

_spec = importlib.util.spec_from_file_location("t23_lookup", Path(__file__).resolve().parent / "t23_lookup.py")
lk = importlib.util.module_from_spec(_spec)
sys.modules["t23_lookup"] = lk
_spec.loader.exec_module(lk)

API = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome"


def one_line(r: dict) -> None:
    org = r.get("organism") or {}
    ann = (r.get("annotation_info") or {})
    stats = (r.get("assembly_stats") or {})
    bs = (r.get("assembly_info") or {}).get("biosample", {}) or {}
    print(f"  {r.get('accession')} | {org.get('organism_name')} | strain={org.get('infraspecific_names')} | name={r.get('assembly_name')} "
          f"| level={r.get('assembly_level')} | type={r.get('type')} | contig_N50={stats.get('contig_n50')} chr_count={stats.get('number_of_chromosomes')} "
          f"| ann={'Y' if ann else 'N'} {ann.get('name', '')} {ann.get('release_date', '')} | BioSample={bs.get('accession')} "
          f"| date={ (r.get('assembly_info') or {}).get('release_date')} | submitter={(r.get('assembly_info') or {}).get('submitter')}")
    print(f"      ftp={r.get('ftp_path') or (r.get('assembly_info') or {}).get('ftp_path')}")


def main(argv: list[str]) -> int:
    if argv[0] == "report":
        url = API + "/accession/" + argv[1].replace(",", "%2C") + "/dataset_report"
        body, st = lk.fetch(url)
        d = json.loads(body) if body else {}
        for r in d.get("reports", []):
            one_line(r)
        return 0
    term = argv[1]
    url = API + "?search_text=" + urllib.parse.quote(term) + "&page_size=50"
    if "--refseq" in argv:
        url += "&filters.reference_only=true"
    if "--reference" in argv:
        url += "&filters.reference_only=true&filters.type_filter=reference"
    body, st = lk.fetch(url)
    d = json.loads(body) if body else {}
    print(f"search {term!r}: http={st} total={d.get('total_count')}")
    for r in d.get("reports", []):
        one_line(r)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
