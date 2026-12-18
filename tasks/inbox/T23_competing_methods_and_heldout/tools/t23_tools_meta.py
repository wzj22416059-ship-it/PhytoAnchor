#!/usr/bin/env python3
"""T23 -- tool repositories, licences, releases and packaging (live metadata only).

For each tool: resolve the repository with the GitHub search API (a repository name is
never typed from memory into the matrix), then read licence / last push / latest release
and ask PyPI, CRAN, Bioconductor and the conda channels whether it is packaged.

 usage: python -I -X utf8 t23_tools_meta.py spec.json out.json
"""
from __future__ import annotations

import datetime as dt
import json
import sys
import time
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib.util

spec_ = importlib.util.spec_from_file_location("t23_lookup", Path(__file__).resolve().parent / "t23_lookup.py")
lk = importlib.util.module_from_spec(spec_)
sys.modules["t23_lookup"] = lk
spec_.loader.exec_module(lk)


def gh_json(url: str):
    body, status = lk.fetch(url)
    if body is None:
        return None, status
    try:
        return json.loads(body), "200"
    except json.JSONDecodeError:
        return None, "non-json"


def find_repo(query: str) -> dict:
    data, status = gh_json("https://api.github.com/search/repositories?q=" + urllib.parse.quote(query)
                           + "&sort=stars&order=desc&per_page=5")
    if not data:
        return {"query": query, "status": status, "hits": []}
    hits = [{"full_name": it["full_name"], "stars": it["stargazers_count"], "archived": it["archived"],
             "pushed_at": (it.get("pushed_at") or "")[:10],
             "license": (it.get("license") or {}).get("spdx_id"),
             "description": (it.get("description") or "")[:110]} for it in data.get("items", [])]
    return {"query": query, "status": status, "hits": hits}


def main(spec_path: str, out_path: str) -> None:
    spec = json.loads(Path(spec_path).read_text(encoding="utf-8"))
    out = {"checked_utc": None, "tools": {}}
    for tool in spec:
        rec = {}
        print(f"\n## {tool['name']}")
        if "search" in tool and "repo" not in tool:
            rec["repo_search"] = find_repo(tool["search"])
            for h in rec["repo_search"]["hits"]:
                print(f"   hit: {h['full_name']:<36} stars={h['stars']:<5} pushed={h['pushed_at']} "
                      f"lic={h['license']} archived={h['archived']} | {h['description'][:70]}")
            time.sleep(1.5)
        if tool.get("repo"):
            repo = tool["repo"]
            r, status = gh_json(f"https://api.github.com/repos/{repo}")
            if r and "full_name" in r:
                rel, _ = gh_json(f"https://api.github.com/repos/{repo}/releases/latest")
                tags, _ = gh_json(f"https://api.github.com/repos/{repo}/tags?per_page=1")
                rec["repo"] = {
                    "full_name": r["full_name"], "html_url": r["html_url"], "homepage": r.get("homepage"),
                    "description": (r.get("description") or "")[:200],
                    "license": (r.get("license") or {}).get("spdx_id"),
                    "created_at": (r.get("created_at") or "")[:10], "pushed_at": (r.get("pushed_at") or "")[:10],
                    "archived": r.get("archived"), "stars": r.get("stargazers_count"),
                    "open_issues": r.get("open_issues_count"), "language": r.get("language"),
                    "latest_release": ({"tag": rel.get("tag_name"), "published": (rel.get("published_at") or "")[:10]}
                                       if isinstance(rel, dict) and rel.get("tag_name") else None),
                    "latest_tag": tags[0]["name"] if isinstance(tags, list) and tags else None,
                    "http": status,
                }
                print("   ", json.dumps(rec["repo"], ensure_ascii=False))
                time.sleep(0.8)
            else:
                rec["repo"] = {"full_name": repo, "http": status, "not_found": True}
                print(f"    repo {repo}: HTTP {status}")
                time.sleep(0.8)
        for kind, target in tool.get("packages", []):
            getattr(lk, f"cmd_{kind}")(target)
            time.sleep(0.6)
        out["tools"][tool["name"]] = rec
    out["checked_utc"] = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    Path(out_path).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    # packaging answers are printed above; they also live in the lookup cache, copied below
    cache = lk._cache()
    pk = {u: {"status": c["status"], "fetched_utc": c["fetched_utc"]} for u, c in cache.items()
          if any(k in u for k in ("pypi.org", "cran.r-project.org", "bioconductor.org", "api.anaconda.org"))}
    Path(out_path).with_name(Path(out_path).stem + "_packages.json").write_text(
        json.dumps(pk, ensure_ascii=False, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
