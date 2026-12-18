#!/usr/bin/env python3
"""DOI verifier for PhytoAnchor (copied from LIT01 for T23; only paths and the UA label differ).

Every DOI that enters a PhytoAnchor document must be checked against its
registration agency.  This script does that lookup in bulk and diffs the
result against the project library (docs/verified_papers.json).

Modes
  verify   candidates.json -> verification.json   (Crossref, DataCite fallback)
  enrich   verification.json -> Europe PMC abstracts, citations, open-access status
  search   free text       -> top Crossref hits, to resolve a DOI-less candidate
  audit    library file    -> re-check every DOI already in the library

Network: HTTPS GET to api.crossref.org, api.datacite.org and the Europe PMC REST API only.  The proxy is
taken from --proxy, then HTTPS_PROXY, then the Windows system proxy.  Responses
are cached in cache_doi_metadata.json next to this file so re-runs are free.

The script needs only the standard library; run it isolated:

  python -I -X utf8 verify_dois.py verify candidates.json --out verification.json
  python -I -X utf8 verify_dois.py search "a paper title" --rows 5
  python -I -X utf8 verify_dois.py audit --out library_audit.json
"""
from __future__ import annotations

import argparse
import difflib
import html
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

MAILTO = "zcode-glm@phytoanchor.local"
UA = f"PhytoAnchor-T23-verify/1.0 (mailto:{MAILTO})"
CROSSREF = "https://api.crossref.org/works/"
CROSSREF_SEARCH = "https://api.crossref.org/works?query.bibliographic={q}&rows={n}&mailto=" + MAILTO
DATACITE = "https://api.datacite.org/dois/"
EPMC_SEARCH = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={q}&format=json&resultType=core&pageSize=1"
TASK_DIR = Path(__file__).resolve().parents[1]   # tasks/inbox/T23_competing_methods_and_heldout
HERE = TASK_DIR
REPO = TASK_DIR.parents[2]  # tasks/inbox/<task> -> repository root
DEFAULT_LIBRARY = REPO / "docs" / "verified_papers.json"
CACHE = TASK_DIR / "_work" / "cache_doi_metadata.json"  # ignored by git
TITLE_SIM_FLOOR = 0.90


# ----------------------------------------------------------------- helpers
def norm(text: str | None) -> str:
    return re.sub(r"[^a-z0-9]+", " ", (text or "").lower()).strip()


def strip_tags(text: str | None) -> str:
    # Crossref abstracts keep HTML entities, some deposited doubly escaped
    plain = html.unescape(html.unescape(re.sub(r"<[^>]+>", " ", text or "")))
    return re.sub(r"\s+", " ", plain).strip()


def title_sim(a: str | None, b: str | None) -> float | None:
    if not norm(a) or not norm(b):
        return None
    return round(difflib.SequenceMatcher(None, norm(a), norm(b)).ratio(), 3)


def default_proxy() -> str | None:
    for key in ("HTTPS_PROXY", "https_proxy", "HTTP_PROXY", "http_proxy"):
        if os.environ.get(key):
            return os.environ[key]
    try:  # Windows: ProxyEnable / ProxyServer from the Internet Settings key
        registry = urllib.request.getproxies_registry()
    except (AttributeError, OSError):
        return None
    proxy = registry.get("https") or registry.get("http")
    if not proxy:
        return None
    # the registry value carries the target scheme; a local HTTP proxy is dialled over http
    return re.sub(r"^https://", "http://", proxy)


def make_opener(proxy: str | None):
    if proxy:
        handler = urllib.request.ProxyHandler({"http": proxy, "https": proxy})
        return urllib.request.build_opener(handler)
    return urllib.request.build_opener()


def get_json(url: str, opener, tries: int = 4, timeout: int = 40):
    """Return (parsed JSON, status); status is 'ok', '404' or an error string."""
    last = None
    for attempt in range(tries):
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
        try:
            with opener.open(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8")), "ok"
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return None, "404"
            last = f"HTTP {exc.code}"
        except Exception as exc:  # URLError, timeout, socket, JSON decode
            last = f"{type(exc).__name__}: {exc}"
        time.sleep(2 * (attempt + 1))
    return None, last


# ------------------------------------------------------------ agency parsers
def _crossref_year(msg: dict, *keys: str) -> int | None:
    for key in keys:
        for part in (msg.get(key) or {}).get("date-parts", []) or []:
            if part and part[0]:
                return int(part[0])
    return None


def parse_crossref(msg: dict) -> dict:
    container = strip_tags(" ".join((msg.get("container-title") or [])[:1]))
    server = next((i.get("name") for i in (msg.get("institution") or []) if i.get("name")), None)
    authors = []
    for a in msg.get("author", []) or []:
        name = f"{a.get('family', '')} {a.get('given', '')}".strip() or a.get("name", "")
        if name:
            authors.append(name)
    relation = msg.get("relation") or {}
    published = [x.get("id") for x in relation.get("is-preprint-of", []) or [] if x.get("id-type") == "doi"]
    preprint = msg.get("type") == "posted-content" or msg.get("subtype") == "preprint"
    return {
        "agency": "crossref",
        "doi": msg.get("DOI"),
        "title": strip_tags(" ".join(msg.get("title") or [])),
        "journal": container or server or msg.get("publisher"),
        "year": _crossref_year(msg, "published", "issued", "posted", "created"),
        "year_print": _crossref_year(msg, "published-print"),
        "year_online": _crossref_year(msg, "published-online"),
        "authors": authors,
        "abstract": strip_tags(msg.get("abstract")) or None,
        "type": msg.get("type"),
        "subtype": msg.get("subtype"),
        "is_preprint": bool(preprint),
        "published_version_doi": published[0] if published else None,
        "publisher": msg.get("publisher"),
        "cited_by": msg.get("is-referenced-by-count"),
        "url": msg.get("URL"),
        "updates": [f"{u.get('type')}:{u.get('DOI')}" for u in (msg.get("update-to") or [])] or None,
    }


def parse_datacite(doi: str, attrs: dict) -> dict:
    types = attrs.get("types") or {}
    text = f"{types.get('resourceTypeGeneral', '')} {types.get('resourceType', '')}".lower()
    published = [r.get("relatedIdentifier") for r in attrs.get("relatedIdentifiers") or []
                 if r.get("relationType") == "IsPublishedIn"
                 and str(r.get("relatedIdentifierType")).lower() == "doi"]
    names = []
    for c in attrs.get("creators") or []:
        name = c.get("name") or f"{c.get('familyName', '')} {c.get('givenName', '')}".strip()
        if name:
            names.append(name)
    return {
        "agency": "datacite",
        "doi": doi,
        "title": strip_tags(" ".join(t.get("title", "") for t in attrs.get("titles") or [])),
        "journal": attrs.get("containerTitle") or attrs.get("publisher"),
        "year": attrs.get("publicationYear"),
        "year_print": None,
        "year_online": None,
        "authors": names,
        "abstract": next((strip_tags(d.get("description")) for d in attrs.get("descriptions") or []
                          if d.get("description")), None),
        "type": types.get("resourceTypeGeneral"),
        "subtype": (types.get("resourceType") or "").lower() or None,
        "is_preprint": "preprint" in text or str(attrs.get("publisher")).lower() == "arxiv",
        "published_version_doi": published[0] if published else None,
        "publisher": attrs.get("publisher"),
        "cited_by": None,
        "url": attrs.get("url"),
        "updates": None,
    }


def lookup(doi: str, opener, cache: dict) -> dict:
    doi = re.sub(r"^(https?://(dx\.)?doi\.org/|doi:\s*)", "", doi.strip(), flags=re.I)
    key = doi.lower()  # DOIs are case-insensitive; the cache is keyed on lower case
    if key in cache and cache[key].get("status") in ("ok", "not_found"):
        return cache[key]
    quoted = urllib.parse.quote(doi, safe="/")
    data, status = get_json(CROSSREF + quoted + "?mailto=" + MAILTO, opener)
    if data is not None:
        out = {"status": "ok", "meta": parse_crossref(data["message"])}
    elif status == "404":  # arXiv and some other servers register with DataCite
        data, status2 = get_json(DATACITE + quoted, opener)
        if data is not None:
            out = {"status": "ok", "meta": parse_datacite(doi, data["data"]["attributes"])}
        else:
            out = {"status": "not_found" if status2 == "404" else f"error (crossref 404; datacite {status2})",
                   "meta": None}
    else:
        out = {"status": f"error ({status})", "meta": None}  # transient: not cached
    if out["status"] in ("ok", "not_found"):
        cache[key] = out
    time.sleep(0.15)
    return out


def load_cache() -> dict:
    if CACHE.exists():
        return {k.lower(): v for k, v in json.loads(CACHE.read_text(encoding="utf-8")).items()}
    return {}


def save_cache(cache: dict) -> None:
    CACHE.write_text(json.dumps(cache, ensure_ascii=False, indent=1), encoding="utf-8")


# ------------------------------------------------------------------- modes
def cmd_verify(args) -> int:
    candidates = []
    for path in args.candidates:  # one file per search topic, merged here
        candidates.extend(json.loads(Path(path).read_text(encoding="utf-8")))
    library = json.loads(Path(args.library).read_text(encoding="utf-8"))
    known = {str(it.get("doi")).lower(): it for it in library}
    opener = make_opener(args.proxy or default_proxy())
    cache = load_cache()
    results = []
    for cand in candidates:
        claimed = (cand.get("doi") or "").strip()
        rec = {"input": cand, "doi": None, "status": "no_doi", "meta": None, "in_library": False,
               "title_similarity": None, "flags": []}
        if claimed and claimed.upper() != "DOI UNVERIFIED":
            found = lookup(claimed, opener, cache)
            rec["doi"] = claimed.lower()
            rec["status"] = found["status"]
            rec["meta"] = found["meta"]
            rec["in_library"] = claimed.lower() in known
            meta = found["meta"]
            if meta:
                rec["title_similarity"] = title_sim(cand.get("claimed_title"), meta["title"])
                if rec["title_similarity"] is not None and rec["title_similarity"] < TITLE_SIM_FLOOR:
                    rec["flags"].append("title_mismatch")
                if cand.get("claimed_year") and meta["year"] and abs(int(cand["claimed_year"]) - int(meta["year"])) > 1:
                    rec["flags"].append("year_differs")
                if meta["is_preprint"]:
                    rec["flags"].append("preprint")
                if meta["published_version_doi"]:
                    rec["flags"].append("preprint_has_published_version")
                    rec["published_version"] = lookup(meta["published_version_doi"], opener, cache)
            if rec["in_library"]:
                rec["flags"].append("already_in_library")
        else:
            rec["flags"].append("no_doi")
        results.append(rec)
    save_cache(cache)
    Path(args.out).write_text(json.dumps(results, ensure_ascii=False, indent=1), encoding="utf-8")

    usable = [r for r in results if r["status"] == "ok" and not r["in_library"] and "title_mismatch" not in r["flags"]]
    print(f"candidates={len(results)}  verified_ok={sum(r['status'] == 'ok' for r in results)}  "
          f"already_in_library={sum(r['in_library'] for r in results)}  usable_new={len(usable)}")
    for r in results:
        meta = r["meta"] or {}
        tag = ",".join(r["flags"]) or "-"
        print(f"[{r['status']:<28}] {str(r['doi']):<40} {str(meta.get('year') or ''):>4}  "
              f"sim={r['title_similarity']}  {tag}\n      {(meta.get('title') or r['input'].get('claimed_title') or '')[:110]}")
    if args.emit and usable:
        additions = []
        for r in usable:
            m = r["meta"]
            src = r["input"]
            additions.append({
                "doi": m["doi"], "title": m["title"], "journal": m["journal"], "year": m["year"],
                "authors": ", ".join(m["authors"][:12]),
                "abstract": m["abstract"],
                "src": m["agency"],
                "publication_status": "preprint" if m["is_preprint"] else "peer_reviewed",
                "lit01_topic": src.get("topic"),
                "lit01_reading_depth": src.get("reading_depth", "abstract"),
                "lit01_source_url": src.get("source_url"),
            })
        Path(args.emit).write_text(json.dumps(additions, ensure_ascii=False, indent=1), encoding="utf-8")
        print(f"wrote {len(additions)} proposed additions -> {args.emit}")
    return 0 if all(r["status"] == "ok" for r in results) else 1


def cmd_search(args) -> int:
    opener = make_opener(args.proxy or default_proxy())
    url = CROSSREF_SEARCH.format(q=urllib.parse.quote(args.query), n=args.rows)
    if args.since:
        url += "&filter=from-pub-date:" + args.since
    data, status = get_json(url, opener)
    if data is None:
        print(f"search failed: {status}")
        return 1
    wanted = norm(args.query)
    for item in data["message"].get("items", []):
        meta = parse_crossref(item)
        print(f"{meta['doi']:<42} {str(meta['year']):>4}  sim={title_sim(args.query, meta['title'])}  "
              f"[{meta['type']}{'/preprint' if meta['is_preprint'] else ''}] {meta['journal']}\n"
              f"    {meta['title'][:150]}")
    return 0


def cmd_audit(args) -> int:
    library = json.loads(Path(args.library).read_text(encoding="utf-8"))
    opener = make_opener(args.proxy or default_proxy())
    cache = load_cache()
    report = []
    for it in library:
        doi = str(it.get("doi"))
        found = lookup(doi, opener, cache)
        meta = found["meta"] or {}
        sim = title_sim(it.get("title"), meta.get("title"))
        row = {"doi": doi, "status": found["status"], "similarity": sim,
               "stored_title": it.get("title"), "registry_title": meta.get("title"),
               "stored_journal": it.get("journal"), "registry_journal": meta.get("journal"),
               "stored_year": it.get("year"), "registry_year": meta.get("year"),
               "is_preprint": meta.get("is_preprint"),
               "published_version_doi": meta.get("published_version_doi"),
               "issues": []}
        if found["status"] != "ok":
            row["issues"].append(found["status"])
        if not it.get("title"):
            row["issues"].append("stored_title_missing")
        elif sim is not None and sim < TITLE_SIM_FLOOR:
            row["issues"].append("title_mismatch")
        if it.get("year") and meta.get("year") and abs(int(str(it["year"])[:4]) - int(meta["year"])) > 1:
            row["issues"].append("year_mismatch")
        report.append(row)
    save_cache(cache)
    Path(args.out).write_text(json.dumps(report, ensure_ascii=False, indent=1), encoding="utf-8")
    bad = [r for r in report if r["issues"]]
    print(f"library entries={len(report)}  with issues={len(bad)}")
    for r in bad:
        print(f"  {r['doi']:<42} {','.join(r['issues']):<34} sim={r['similarity']}\n"
              f"      stored:   {(r['stored_title'] or '')[:100]}\n"
              f"      registry: {(r['registry_title'] or '')[:100]}")
    return 0


def cmd_enrich(args) -> int:
    """Add Europe PMC data (abstract, PMCID, open access, citations, pub types) to verified DOIs."""
    opener = make_opener(args.proxy or default_proxy())
    cache = load_cache()
    dois = []
    for path in args.verification:
        for rec in json.loads(Path(path).read_text(encoding="utf-8")):
            if rec.get("status") == "ok" and rec["doi"] and rec["doi"] not in dois:
                dois.append(rec["doi"])
    enrichment = {}
    lines = []
    for doi in dois:
        entry = cache[doi]
        if "epmc" not in entry:
            query = urllib.parse.quote(f'DOI:"{doi}"')
            data, status = get_json(EPMC_SEARCH.format(q=query), opener)
            hits = ((data or {}).get("resultList") or {}).get("result") or []
            if data is None:
                entry["epmc"] = None  # transient failure: retried on the next run
            else:
                hit = hits[0] if hits else {}
                entry["epmc"] = {
                    "pmid": hit.get("pmid"), "pmcid": hit.get("pmcid"),
                    "isOpenAccess": hit.get("isOpenAccess"), "inEPMC": hit.get("inEPMC"),
                    "citedByCount": hit.get("citedByCount"),
                    "pubTypes": (hit.get("pubTypeList") or {}).get("pubType") or [],
                    "firstPublicationDate": hit.get("firstPublicationDate"),
                    "abstract": strip_tags(hit.get("abstractText")) or None,
                } if hit else {"no_hit": True}
            time.sleep(0.2)
        enrichment[doi] = entry.get("epmc")
        meta = entry["meta"]
        abstract = (entry.get("epmc") or {}).get("abstract") or meta.get("abstract") or "(no abstract available)"
        lines.append(f"### {doi} | {meta.get('year')} | {meta.get('journal')} | "
                     f"{'PREPRINT' if meta.get('is_preprint') else 'peer-reviewed'} | "
                     f"cited_by={(entry.get('epmc') or {}).get('citedByCount')} | "
                     f"{', '.join((entry.get('epmc') or {}).get('pubTypes') or [])}\n"
                     f"{meta.get('title')}\n{abstract}\n")
    save_cache(cache)
    Path(args.out).write_text(json.dumps(enrichment, ensure_ascii=False, indent=1), encoding="utf-8")
    Path(args.abstracts).write_text("\n".join(lines), encoding="utf-8")
    missing = [d for d, e in enrichment.items() if not (e or {}).get("abstract")]
    print(f"enriched={len(enrichment)}  with_abstract={len(enrichment) - len(missing)}  "
          f"no_epmc_hit={sum(1 for e in enrichment.values() if e and e.get('no_hit'))}")
    if missing:
        print("no abstract for: " + ", ".join(missing))
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--proxy", help="HTTP proxy, e.g. http://127.0.0.1:7897 (default: environment / system proxy)")
    parser.add_argument("--library", default=str(DEFAULT_LIBRARY), help="path to verified_papers.json")
    sub = parser.add_subparsers(dest="mode", required=True)
    p_ver = sub.add_parser("verify")
    p_ver.add_argument("candidates", nargs="+")
    p_ver.add_argument("--out", required=True)
    p_ver.add_argument("--emit", help="also write proposed library additions to this file")
    p_search = sub.add_parser("search")
    p_search.add_argument("query")
    p_search.add_argument("--rows", type=int, default=5)
    p_search.add_argument("--since", help="only items published on or after this date, e.g. 2024-01-01")
    p_aud = sub.add_parser("audit")
    p_aud.add_argument("--out", required=True)
    p_enr = sub.add_parser("enrich", help="add Europe PMC abstracts / citations to verification files")
    p_enr.add_argument("verification", nargs="+")
    p_enr.add_argument("--out", required=True, help="JSON with the Europe PMC record per DOI")
    p_enr.add_argument("--abstracts", required=True, help="text dump of all abstracts, for reading")
    args = parser.parse_args()
    args.library = args.library or str(DEFAULT_LIBRARY)
    return {"verify": cmd_verify, "search": cmd_search, "audit": cmd_audit, "enrich": cmd_enrich}[args.mode](args)


if __name__ == "__main__":
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except (AttributeError, ValueError):
        pass
    sys.exit(main())
