#!/usr/bin/env python3
"""T23 -- sample-level table of a public sequencing project (metadata only, never read data).

ENA portal filereport gives run -> sample, layout, read / base counts and FASTQ byte sizes;
NCBI BioSample records give organism, tissue and stage as the submitter wrote them.  The
genotype is taken from the SRA experiment title (submitters put it there, not in BioSample).

 usage: python -I -X utf8 t23_project_samples.py <PRJ...|ERP...|SRP...> <out.tsv> [--pivot]

The output TSV has one row per sample: sample_accession, srs, n_runs, run_accessions, run_fastq_gb,
experiment_titles, bioproject, study, organism, genotype, tissue, dev_stage, library_layout, instrument,
library_strategy, read_count, base_count, fastq_gb, fastq_ftp, gsm, other_attributes.
"""
from __future__ import annotations

import collections
import json
import re
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib.util

_spec = importlib.util.spec_from_file_location("t23_ena_runs", Path(__file__).resolve().parent / "t23_ena_runs.py")
ena = importlib.util.module_from_spec(_spec)
sys.modules["t23_ena_runs"] = ena
_spec.loader.exec_module(ena)
lk = ena.lk

FIELDS = ena.FIELDS + ["fastq_ftp"]
WANTED = ("genotype", "tissue", "dev_stage", "treatment", "replicate", "biological_replicate", "time_point", "description", "isolate", "cultivar", "ecotype", "source_name")
TITLE_RE = re.compile(r"(?:sequencing:\s*)?(?P<genotype>.+?)_(?P<tissue>[A-Za-z0-9]+)_(?P<stage>[A-Za-z0-9.\-]+?)(?:_rep(?P<rep>\d+))?$")


def num(value: str) -> int:
    return ena.num(value)


def ncbi_biosamples(accessions: list[str]) -> dict[str, dict]:
    """efetch BioSample XML in one request; returns accession -> parsed attributes."""
    out = {}
    for start in range(0, len(accessions), 150):
        chunk = accessions[start:start + 150]
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&rettype=full&retmode=xml&id="
               + ",".join(chunk))
        body, status = lk.fetch(url, accept="application/xml")
        if not body:
            raise SystemExit(f"NCBI efetch biosample: http {status}")
        root = ET.fromstring(body)
        for rec in root.iter("BioSample"):
            acc = rec.get("accession", "")
            ids = {i.get("db"): (i.get("value") or "") for i in rec.iter("Id")}
            attrs = {}
            for a in rec.iter("Attribute"):
                attrs[a.get("attribute_name", "")] = (a.text or "").strip()
            organism = ""
            for o in rec.iter("Organism"):
                organism = o.get("taxonomyname", "") or (o.findtext("OrganismName") or "")
                break
            titles = [t.text.strip() for t in rec.iter() if t.tag in ("Title", "DisplayTitle") and t.text and t.text.strip()]
            out[acc] = {
                "srs": ids.get("SRA", ""), "gsm": ids.get("GEO", ""), "ids": ids,
                "organism": organism, "title": " | ".join(dict.fromkeys(titles)), "attrs": attrs,
                "package": rec.get("package", ""), "access": rec.get("access", ""),
            }
        time.sleep(0.5)
    return out


def build(acc: str) -> list[dict]:
    runs = ena.fetch_runs(acc, FIELDS)
    by_sample = collections.defaultdict(list)
    for r in runs:
        by_sample[r["sample_accession"]].append(r)
    info = ncbi_biosamples(sorted(by_sample))
    rows = []
    for sample, rs in sorted(by_sample.items()):
        rs = sorted(rs, key=lambda x: x["run_accession"])
        rec = info.get(sample, {})
        attrs = rec.get("attrs", {})
        picked = {k: attrs[k] for k in WANTED if k in attrs}
        other = {k: v for k, v in attrs.items() if k not in picked}
        titles = list(dict.fromkeys(x["experiment_title"] for x in rs if x["experiment_title"]))
        genotype, title_tissue, title_stage = "", "", ""
        if titles:
            m = TITLE_RE.search(titles[0])
            if m:
                genotype, title_tissue, title_stage = m.group("genotype").strip(), m.group("tissue"), m.group("stage")
        rows.append({
            "sample_accession": sample, "srs": rec.get("srs", "") or rs[0]["secondary_sample_accession"],
            "n_runs": len(rs), "run_accessions": ";".join(x["run_accession"] for x in rs),
            "run_fastq_gb": ";".join(f"{num(x['fastq_bytes'])/1e9:.2f}" for x in rs),
            "run_base_gb": ";".join(f"{num(x['base_count'])/1e9:.2f}" for x in rs),
            "experiment_titles": " | ".join(titles),
            "bioproject": acc, "study": rs[0]["study_accession"],
            "organism": rec.get("organism", ""), "sample_title": rec.get("title", ""),
            "genotype": genotype or picked.get("genotype", ""),
            "tissue": picked.get("tissue", "") or title_tissue,
            "dev_stage": picked.get("dev_stage", "") or title_stage,
            "treatment": picked.get("treatment", ""),
            "library_layout": rs[0]["library_layout"], "instrument": rs[0]["instrument_model"],
            "library_strategy": rs[0]["library_strategy"],
            "read_count": sum(num(x["read_count"]) for x in rs),
            "base_count": sum(num(x["base_count"]) for x in rs),
            "fastq_gb": round(sum(num(x["fastq_bytes"]) for x in rs) / 1e9, 3),
            "fastq_ftp": rs[0]["fastq_ftp"], "gsm": rec.get("gsm", ""),
            "other_attributes": json.dumps(other, ensure_ascii=False),
        })
    return rows


def main(argv: list[str]) -> int:
    acc, out_path = argv[0], argv[1]
    rows = build(acc)
    if not rows:
        print("no runs")
        return 1
    cols = list(rows[0].keys())
    lines = ["\t".join(cols)] + ["\t".join(str(r[c]) for c in cols) for r in rows]
    Path(out_path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"{acc}: runs={sum(r['n_runs'] for r in rows)} samples={len(rows)}")
    print(f"  organisms={dict(collections.Counter(r['organism'] for r in rows))}")
    print(f"  layout={dict(collections.Counter(r['library_layout'] for r in rows))} strategy={dict(collections.Counter(r['library_strategy'] for r in rows))} "
          f"instrument={dict(collections.Counter(r['instrument'] for r in rows))} fastq_total_GB={sum(r['fastq_gb'] for r in rows):.1f}")
    if "--pivot" in argv:
        key = collections.defaultdict(list)
        for r in rows:
            key[(r["genotype"][:40] or r["sample_title"][:40], r["tissue"][:26], r["dev_stage"][:16], r["treatment"][:20])].append(r)
        for k, v in sorted(key.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2])):
            gb = [float(x) for x in v[0]["run_fastq_gb"].split(";")]
            print(f"  n={len(v):<3} runs/sample={v[0]['n_runs']} gb/run={min(gb):.1f}-{max(gb):.1f} gb/sample={sum(gb):.1f} | {k[0]} | {k[1]} | {k[2]} | {k[3]}")
            print("       " + " ".join(f"{x['sample_accession']}" for x in v[:12]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
