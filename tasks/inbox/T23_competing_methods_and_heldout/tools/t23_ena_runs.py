#!/usr/bin/env python3
"""T23 -- live run-level metadata for a sequencing project from the ENA portal API (metadata only).

 usage: python -I -X utf8 t23_ena_runs.py <PRJ...|ERP...|SRP...> [--groups]

Prints run count, layout, strategy, instrument, per-sample bases / SRA bytes (GB) and, with --groups,
one line per (sample accession, sample title).  No read data is requested; only the filereport TSV.
"""
from __future__ import annotations

import collections
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib.util

_spec = importlib.util.spec_from_file_location("t23_lookup", Path(__file__).resolve().parent / "t23_lookup.py")
lk = importlib.util.module_from_spec(_spec)
sys.modules["t23_lookup"] = lk
_spec.loader.exec_module(lk)

FIELDS = ("run_accession,experiment_accession,sample_accession,secondary_sample_accession,scientific_name,sample_title,"
          "study_accession,secondary_study_accession,library_strategy,library_source,library_layout,library_selection,"
          "instrument_model,read_count,base_count,fastq_bytes,sra_bytes,first_public,experiment_title").split(",")


def num(value: str) -> int:
    """ENA returns semicolon-separated values for paired files; sum the parts."""
    return sum(int(p) for p in (value or "0").split(";") if p.strip().isdigit())


def fetch_runs(acc: str, fields: list[str] | None = None) -> list[dict]:
    url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=" + acc + "&result=read_run&fields="
           + ",".join(fields or FIELDS) + "&format=tsv")
    body, status = lk.fetch(url, accept="text/plain")
    if not body:
        raise SystemExit(f"ENA filereport {acc}: http {status}")
    lines = body.decode("utf-8", "replace").rstrip("\n").split("\n")
    hdr = lines[0].split("\t")
    return [dict(zip(hdr, line.split("\t"))) for line in lines[1:]]


def main(argv: list[str]) -> int:
    acc = argv[0]
    rows = fetch_runs(acc)
    print(f"ENA {acc}: runs={len(rows)} study={sorted({r['study_accession'] for r in rows})} "
          f"secondary={sorted({r['secondary_study_accession'] for r in rows})} "
          f"first_public={sorted({r['first_public'] for r in rows})}")
    for field in ("library_strategy", "library_source", "library_layout", "library_selection", "instrument_model", "scientific_name"):
        print(f"  {field}: {dict(collections.Counter(r[field] for r in rows))}")
    print(f"  total sra={sum(num(r['sra_bytes']) for r in rows)/1e9:.2f} GB  fastq={sum(num(r['fastq_bytes']) for r in rows)/1e9:.2f} GB  "
          f"bases={sum(num(r['base_count']) for r in rows)/1e9:.1f} Gb  reads={sum(num(r['read_count']) for r in rows)/1e6:.1f} M")
    if "--groups" in argv:
        by = collections.defaultdict(list)
        for r in rows:
            by[(r["secondary_sample_accession"], r["scientific_name"], r["sample_title"][:70])].append(r)
        for k, v in sorted(by.items(), key=lambda kv: kv[0][2]):
            reads = [num(x["read_count"]) for x in v]
            print(f"  {k[0]:<14} {k[1][:30]:<30} runs={len(v)} bases={sum(num(x['base_count']) for x in v)/1e9:6.2f} Gb "
                  f"sra={sum(num(x['sra_bytes']) for x in v)/1e9:6.2f} GB reads/run={min(reads)/1e6:5.1f}-{max(reads)/1e6:5.1f} M | {k[2]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
