#!/usr/bin/env python3
"""T23 -- small live lookups against public metadata APIs (metadata only, never data files).

 usage (isolated mode, standard library only):
   python -I -X utf8 t23_lookup.py epmc   "<Europe PMC query>" [n]
   python -I -X utf8 t23_lookup.py arxiv  "<arXiv title query>" [n]
   python -I -X utf8 t23_lookup.py dblp   "<DBLP query>" [n]
   python -I -X utf8 t23_lookup.py github <owner/repo>
   python -I -X utf8 t23_lookup.py pypi   <package>
   python -I -X utf8 t23_lookup.py cran   <package>
   python -I -X utf8 t23_lookup.py bioc   <package>
   python -I -X utf8 t23_lookup.py conda  <channel/package>
   python -I -X utf8 t23_lookup.py head   <url>            (HEAD / ranged GET: does the link exist?)

Every response is cached under _work/lookup_cache.json so a re-run is free, and every
cache entry keeps the UTC time and the HTTP status it was fetched with.
"""
from __future__ import annotations

import datetime as dt
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

HERE = Path(__file__).resolve().parent
CACHE_FILE = HERE.parent / "_work" / "lookup_cache.json"
MAILTO = "zcode-glm@phytoanchor.local"
UA = f"PhytoAnchor-T23-verify/1.0 (mailto:{MAILTO})"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={q}&format=json&resultType=core&pageSize={n}"
ARXIV = "https://export.arxiv.org/api/query?search_query={q}&max_results={n}"
DBLP = "https://dblp.org/search/publ/api?q={q}&format=json&h={n}"
NS = {"a": "http://www.w3.org/2005/Atom", "arxiv": "http://arxiv.org/schemas/atom"}


def _cache() -> dict:
    if CACHE_FILE.exists():
        return json.loads(CACHE_FILE.read_text(encoding="utf-8"))
    return {}


def fetch(url: str, accept: str = "application/json", tries: int = 4) -> tuple[bytes | None, str]:
    cache = _cache()
    if url in cache and cache[url]["status"] == "200":
        return cache[url]["body"].encode("utf-8"), "200"
    last = "not tried"
    for attempt in range(tries):
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": accept})
        try:
            with urllib.request.urlopen(req, timeout=45) as resp:
                body = resp.read().decode("utf-8", "replace")
                cache[url] = {"fetched_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
                              "status": str(resp.status), "url": url, "body": body}
                CACHE_FILE.parent.mkdir(parents=True, exist_ok=True)
                CACHE_FILE.write_text(json.dumps(cache, ensure_ascii=False), encoding="utf-8")
                return body.encode("utf-8"), "200"
        except urllib.error.HTTPError as exc:
            last = str(exc.code)
            if exc.code in (403, 404):          # definitive answers are worth remembering too
                cache[url] = {"fetched_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
                              "status": last, "url": url, "body": ""}
                CACHE_FILE.write_text(json.dumps(cache, ensure_ascii=False), encoding="utf-8")
                break
        except Exception as exc:  # network hiccups: retry
            last = f"{type(exc).__name__}"
        time.sleep(3 * (attempt + 1))
    return None, last


def head(url: str) -> dict:
    """Does a download link exist? One ranged GET for the first bytes, nothing more."""
    out = {"url": url, "status": None, "length_bytes": None, "content_type": None, "checked_utc": None}
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Range": "bytes=0-0"})
    try:
        with urllib.request.urlopen(req, timeout=45) as resp:
            rng = resp.headers.get("Content-Range", "")
            m = re.search(r"/(\d+)$", rng)
            out.update(status=resp.status, length_bytes=int(m.group(1)) if m else resp.headers.get("Content-Length"),
                       content_type=resp.headers.get("Content-Type"))
            resp.read(1)
    except urllib.error.HTTPError as exc:
        out["status"] = exc.code
    except Exception as exc:
        out["status"] = f"{type(exc).__name__}"
    out["checked_utc"] = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    return out


def strip(text: str | None) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", text or "")).strip()


def cmd_epmc(q: str, n: int) -> None:
    body, status = fetch(EPMC.format(q=urllib.parse.quote(q), n=n))
    if body is None:
        print("epmc failed:", status)
        return
    for r in json.loads(body)["resultList"]["result"]:
        print(f"{r.get('doi', '-'):<40} {r.get('pubYear', ''):>4} {r.get('source', ''):<6} "
              f"{(r.get('journalTitle') or r.get('bookOrReportDetails', {}).get('publisher', '') or '')[:38]:<38} | "
              f"{(r.get('authorString') or '')[:70]}\n      {strip(r.get('title'))[:150]}\n      "
              f"pubType={(r.get('pubTypeList') or {}).get('pubType')}  pmid={r.get('pmid', '-')}  "
              f"isOpenAccess={(r.get('isOpenAccess') or '-')}")


def cmd_arxiv(q: str, n: int) -> None:
    body, status = fetch(ARXIV.format(q=urllib.parse.quote(q), n=n), accept="application/atom+xml")
    if body is None:
        print("arxiv failed:", status)
        return
    root = ET.fromstring(body)
    for e in root.findall("a:entry", NS):
        aid = e.findtext("a:id", default="", namespaces=NS).rsplit("/", 1)[-1]
        base = re.sub(r"v\d+$", "", aid)
        authors = [a.findtext("a:name", default="", namespaces=NS) for a in e.findall("a:author", NS)]
        doi_el = e.find("arxiv:doi", NS)
        jr = e.find("arxiv:journal_ref", NS)
        summ = strip(e.findtext("a:summary", default="", namespaces=NS))
        print(f"arXiv:{base:<22} doi=10.48550/arXiv.{base}  published={e.findtext('a:published', default='', namespaces=NS)[:10]}\n"
              f"      {strip(e.findtext('a:title', default='', namespaces=NS))[:150]}\n"
              f"      authors({len(authors)}): {', '.join(authors[:6])}{' ...' if len(authors) > 6 else ''}\n"
              f"      journal_ref={jr.text if jr is not None else None}  doi_elem={doi_el.text if doi_el is not None else None}\n"
              f"      abstract: {summ[:420]}")


def cmd_dblp(q: str, n: int) -> None:
    body, status = fetch(DBLP.format(q=urllib.parse.quote(q), n=n))
    if body is None:
        print("dblp failed:", status)
        return
    for h in json.loads(body)["result"]["hits"].get("hit", []):
        info = h["info"]
        authors = info.get("authors", {}).get("author", [])
        names = [a["text"] for a in authors] if isinstance(authors, list) else [authors.get("text", "")]
        print(f"{info.get('doi', '-'):<36} {info.get('year', ''):>4} {info.get('type', ''):<18} {info.get('venue', '')[:40]:<40}\n"
              f"      {info.get('title', '')[:150]}\n      {', '.join(names[:8])}{' ...' if len(names) > 8 else ''}")


def _gh(repo: str) -> dict | None:
    body, status = fetch(f"https://api.github.com/repos/{repo}")
    return json.loads(body) if body else None


def cmd_github(repo: str) -> None:
    r = _gh(repo)
    if not r:
        print(f"github {repo}: NOT FOUND / error")
        return
    rel_body, rel_status = fetch(f"https://api.github.com/repos/{repo}/releases/latest")
    rel = json.loads(rel_body) if rel_body else {}
    print(json.dumps({
        "repo": r.get("full_name"), "description": (r.get("description") or "")[:160],
        "html_url": r.get("html_url"), "homepage": r.get("homepage"),
        "license": (r.get("license") or {}).get("spdx_id"), "license_name": (r.get("license") or {}).get("name"),
        "created_at": (r.get("created_at") or "")[:10], "pushed_at": (r.get("pushed_at") or "")[:10],
        "archived": r.get("archived"), "stars": r.get("stargazers_count"), "open_issues": r.get("open_issues_count"),
        "default_branch": r.get("default_branch"), "language": r.get("language"),
        "latest_release": (rel.get("tag_name"), (rel.get("published_at") or "")[:10]) if rel.get("tag_name") else None,
    }, ensure_ascii=False))


def cmd_pypi(pkg: str) -> None:
    body, status = fetch(f"https://pypi.org/pypi/{pkg}/json")
    if not body:
        print(f"pypi {pkg}: {status}")
        return
    d = json.loads(body)["info"]
    print(json.dumps({"pypi": pkg, "version": d.get("version"), "requires_python": d.get("requires_python"),
                      "license": (d.get("license") or "")[:60], "license_expression": d.get("license_expression"),
                      "summary": (d.get("summary") or "")[:120], "home": d.get("home_page") or d.get("project_urls")}, ensure_ascii=False))


def cmd_cran(pkg: str) -> None:
    body, status = fetch(f"https://cran.r-project.org/web/packages/{pkg}/index.html", accept="text/html")
    if body is None:
        print(f"cran {pkg}: {status}")
        return
    html = body.decode("utf-8", "replace")
    ver = re.search(r"Version:</td>\s*<td>([^<]+)", html)
    lic = re.search(r"License:</td>\s*<td>([^<]+)", html)
    print(json.dumps({"cran": pkg, "status": status, "version": ver.group(1).strip() if ver else None,
                      "license": lic.group(1).strip() if lic else None}))


def cmd_bioc(pkg: str) -> None:
    body, status = fetch(f"https://bioconductor.org/packages/release/bioc/html/{pkg}.html", accept="text/html")
    if body is None:
        print(f"bioc {pkg}: {status}")
        return
    html = body.decode("utf-8", "replace")
    ver = re.search(r"Version</td>\s*<td>([^<]+)</td>|Bioconductor Version:?\s*([0-9.]+)", html)
    lic = re.search(r"License</td>\s*<td>([^<]+)</td>|License:?\s*\(?([A-Za-z0-9 .\-]+)\)?<", html)
    print(json.dumps({"bioconductor": pkg, "status": status,
                      "version": (ver.group(1) or ver.group(2)).strip() if ver else None,
                      "license": (lic.group(1) or lic.group(2)).strip() if lic else None}))


def cmd_conda(pkg: str) -> None:
    body, status = fetch(f"https://api.anaconda.org/package/{pkg}")
    if body is None:
        print(f"conda {pkg}: {status}")
        return
    d = json.loads(body)
    latest = (d.get("latest_version") or "")
    files = [f for f in d.get("files", []) if f.get("version") == latest and f.get("attrs", {}).get("subdir") in ("linux-64", "noarch")]
    print(json.dumps({"conda": pkg, "status": status, "latest_version": latest, "license": d.get("license"),
                      "linux_builds_for_latest": sorted({f["attrs"]["subdir"] for f in files}),
                      "home": d.get("home"), "summary": (d.get("summary") or "")[:100]}, ensure_ascii=False))


def main(argv: list[str]) -> int:
    if not argv:
        print(__doc__)
        return 2
    cmd, args = argv[0], argv[1:]
    n = int(args[1]) if len(args) > 1 and args[1].isdigit() else 5
    {"epmc": lambda: cmd_epmc(args[0], n), "arxiv": lambda: cmd_arxiv(args[0], n),
     "dblp": lambda: cmd_dblp(args[0], n), "github": lambda: cmd_github(args[0]),
     "pypi": lambda: cmd_pypi(args[0]), "cran": lambda: cmd_cran(args[0]), "bioc": lambda: cmd_bioc(args[0]),
     "conda": lambda: cmd_conda(args[0]), "head": lambda: print(json.dumps(head(args[0]), ensure_ascii=False)),
     }[cmd]()
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
