#!/usr/bin/env python3
"""
Build real Tomato ITAG4.0 Gene Ontology pathway GMT for PhytoAnchor Plan 2 (PathwaySparseNet / DANN).
Pure Python stdlib (urllib + json + re). Deterministic and reproducible.

Sources:
  - SolGenomics ITAG4.0_goterms.txt:
    https://solgenomics.net/ftp/tomato_genome/annotation/ITAG4.0_release/ITAG4.0_goterms.txt
  - EBI QuickGO REST API (human-readable GO names & ontology aspect BP/MF/CC):
    https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/{ids}

Outputs:
  - data/reference/tomato_itag4_go.gmt        (canonical base gene IDs Solyc\\d+g\\d+, 5 <= n_genes <= 500)
  - data/reference/tomato_itag4_go_stats.json (audit stats & top pathways)
"""

import json
import re
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REF_DIR = ROOT / "data" / "reference"
REF_DIR.mkdir(parents=True, exist_ok=True)

SGN_GO_URLS = [
    "https://solgenomics.net/ftp/tomato_genome/annotation/ITAG4.1_release/ITAG4.1_goterms.txt",
    "https://solgenomics.net/ftp/tomato_genome/annotation/ITAG4.0_release/ITAG4.0_goterms.txt",
]
QUICKGO_URL = "https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/"
UA = {"User-Agent": "PhytoAnchor/1.0 (tomato-itag4-go-gmt)"}

SOLYC_BASE_RE = re.compile(r"^(Solyc\d+g\d+)")
GO_RE = re.compile(r"GO:\d{7}")


def fetch_text(url: str, timeout: int = 30) -> str:
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def fetch_quickgo_names(go_ids: list[str], batch_size: int = 100) -> dict[str, dict]:
    meta = {}
    for i in range(0, len(go_ids), batch_size):
        chunk = go_ids[i : i + batch_size]
        encoded = urllib.parse.quote(",".join(chunk), safe="")
        url = f"{QUICKGO_URL}{encoded}"
        try:
            req = urllib.request.Request(url, headers={**UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=25) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            for res in data.get("results", []):
                gid = res.get("id", "")
                if gid:
                    meta[gid] = {
                        "name": res.get("name", ""),
                        "aspect": res.get("aspect", ""),
                    }
        except Exception as e:
            print(f"  [WARN] QuickGO batch {i} failed: {e}")
        time.sleep(0.15)
    return meta


def main():
    go_to_genes: dict[str, set[str]] = defaultdict(set)
    all_genes: set[str] = set()
    annotated_genes: set[str] = set()

    for url in SGN_GO_URLS:
        print(f"Downloading {url} ...")
        raw = fetch_text(url)
        for line in raw.splitlines():
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            raw_gene = parts[0].strip()
            m = SOLYC_BASE_RE.match(raw_gene)
            gene = m.group(1) if m else raw_gene
            all_genes.add(gene)
            if len(parts) < 2:
                continue
            gos = GO_RE.findall(parts[1])
            if gos:
                annotated_genes.add(gene)
                for go in gos:
                    go_to_genes[go].add(gene)

    # Filter pathways for neural sparse bottleneck (5 <= n_genes <= 500)
    min_g, max_g = 5, 500
    kept_gos = sorted(
        [go for go, gs in go_to_genes.items() if min_g <= len(gs) <= max_g],
        key=lambda g: (-len(go_to_genes[g]), g),
    )
    print(f"Parsed {len(all_genes)} genes ({len(annotated_genes)} GO-annotated); "
          f"{len(go_to_genes)} total GO terms -> {len(kept_gos)} terms in [{min_g}, {max_g}] genes.")

    print("Fetching human-readable GO term names from EBI QuickGO...")
    go_meta = fetch_quickgo_names(kept_gos, batch_size=100)
    print(f"QuickGO resolved {len(go_meta)}/{len(kept_gos)} GO names.")

    out_gmt = REF_DIR / "tomato_itag4_go.gmt"
    covered_by_kept: set[str] = set()
    aspect_counts = Counter()

    with open(out_gmt, "w", encoding="utf-8", newline="\n") as fh:
        for go in kept_gos:
            genes_sorted = sorted(go_to_genes[go])
            covered_by_kept.update(genes_sorted)
            info = go_meta.get(go, {})
            aspect = info.get("aspect", "unknown")
            name = info.get("name", "") or go
            aspect_counts[aspect] += 1
            desc = f"{aspect}|{name}"
            fh.write("\t".join([go, desc, *genes_sorted]) + "\n")

    sizes = [len(go_to_genes[g]) for g in kept_gos]
    stats = {
        "source_urls": SGN_GO_URLS,
        "gene_id_normalization": "canonical base Solyc\\d+g\\d+",
        "total_itag4_genes": len(all_genes),
        "total_go_annotated_genes": len(annotated_genes),
        "total_raw_go_terms": len(go_to_genes),
        "filter_min_genes": min_g,
        "filter_max_genes": max_g,
        "kept_pathways": len(kept_gos),
        "genes_covered_by_kept_pathways": len(covered_by_kept),
        "coverage_of_all_itag4_genes": round(len(covered_by_kept) / max(1, len(all_genes)), 4),
        "median_pathway_size": sorted(sizes)[len(sizes) // 2] if sizes else 0,
        "max_pathway_size": max(sizes) if sizes else 0,
        "total_nonzero_edges": sum(sizes),
        "sparsity_vs_dense": round(1.0 - sum(sizes) / max(1, len(kept_gos) * len(all_genes)), 6),
        "aspect_breakdown": dict(aspect_counts),
        "top_15_pathways": [
            {
                "go_id": g,
                "name": go_meta.get(g, {}).get("name", ""),
                "aspect": go_meta.get(g, {}).get("aspect", ""),
                "n_genes": len(go_to_genes[g]),
            }
            for g in kept_gos[:15]
        ],
    }
    stats_path = REF_DIR / "tomato_itag4_go_stats.json"
    stats_path.write_text(json.dumps(stats, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"DONE! Wrote {out_gmt} ({len(kept_gos)} pathways, {len(covered_by_kept)} genes covered, "
          f"sparsity={stats['sparsity_vs_dense']*100:.2f}% zeros!)")


if __name__ == "__main__":
    main()
