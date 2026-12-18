#!/usr/bin/env python
"""T07b.2 -- fetch the 12 mini-pilot SRA runs from the ODP S3 bucket.

Why ODP S3 rather than the NCBI FTP tree:

* the legacy ``sra-instant/reads/ByRun`` path now returns
  ``550 No such file or directory`` for these accessions;
* HTTPS to ``ftp.ncbi.nlm.nih.gov`` intermittently stalls at zero bytes
  (measured in T07a), while ``sra-pub-run-odp.s3.amazonaws.com`` answers a HEAD
  in well under a second and supports ``Range``, which gives us resume.

The object layout has **no file extension**::

    https://sra-pub-run-odp.s3.amazonaws.com/sra/<ACC>/<ACC>

Everything lands outside Git in the directory given by ``--dest`` or
``PHYTOANCHOR_SRA_DEST`` (default: ``<repo>/tmp/minipilot/sra``).

CLI
---
    python scripts/sandbox/wsl_minipilot/fetch_sra_minipilot.py --dry-run
    python scripts/sandbox/wsl_minipilot/fetch_sra_minipilot.py
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

BUCKET = "https://sra-pub-run-odp.s3.amazonaws.com"
MANIFEST = REPO_ROOT / "tasks" / "inbox" / "T07b_minipilot" / "minipilot_12_samples.csv"
UA = {"User-Agent": "phytoanchor-t07b/1.0"}


def odp_url(acc: str) -> str:
    return f"{BUCKET}/sra/{acc}/{acc}"


def remote_size(acc: str, timeout: int = 45) -> int | None:
    req = urllib.request.Request(odp_url(acc), headers=UA, method="HEAD")
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return int(r.headers.get("Content-Length", 0)) or None
    except Exception:  # noqa: BLE001
        return None


def fetch_one(acc: str, dest_dir: Path, chunk: int = 1 << 20) -> dict:
    dest_dir.mkdir(parents=True, exist_ok=True)
    out = dest_dir / f"{acc}.sra"

    size = remote_size(acc)
    if size is None:
        return {"run": acc, "status": "not-found", "bytes": 0, "seconds": 0}
    if out.exists() and out.stat().st_size == size:
        return {"run": acc, "status": "cached", "bytes": size, "seconds": 0}

    offset = out.stat().st_size if out.exists() else 0
    if offset > size:
        out.unlink(missing_ok=True)
        offset = 0

    headers = dict(UA)
    if offset:
        headers["Range"] = f"bytes={offset}-"
    t0 = time.time()
    try:
        req = urllib.request.Request(odp_url(acc), headers=headers)
        with urllib.request.urlopen(req, timeout=120) as r, open(out, "ab" if offset else "wb") as fh:
            while True:
                buf = r.read(chunk)
                if not buf:
                    break
                fh.write(buf)
    except Exception as exc:  # noqa: BLE001
        got = out.stat().st_size if out.exists() else 0
        return {"run": acc, "status": f"failed({type(exc).__name__})",
                "bytes": got, "seconds": round(time.time() - t0, 1)}

    got = out.stat().st_size
    dt = time.time() - t0
    return {"run": acc, "status": "ok" if got == size else f"size-mismatch({got}/{size})",
            "bytes": got, "seconds": round(dt, 1),
            "kbps": round(got / dt / 1e3, 1) if dt > 0 else None}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", default=str(MANIFEST))
    ap.add_argument("--dest", default=None,
                    help="download directory (default: PHYTOANCHOR_SRA_DEST or <repo>/tmp/minipilot/sra)")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--max-attempts", type=int, default=4)
    args = ap.parse_args()
    if not args.dest:
        args.dest = os.environ.get(
            "PHYTOANCHOR_SRA_DEST", str(REPO_ROOT / "tmp" / "minipilot" / "sra"))

    man = pd.read_csv(args.manifest)
    runs = [r for r in man["run_accession"].astype(str) if r and r != "nan"]
    print(f"{len(runs)} runs -> {args.dest}", flush=True)

    if args.dry_run:
        total = 0
        for acc in runs:
            s = remote_size(acc)
            total += s or 0
            print(f"  {acc}: {s/1e6:.1f} MB" if s else f"  {acc}: NOT FOUND", flush=True)
        print(f"total remote: {total/1e9:.2f} GB")
        return 0

    dest = Path(args.dest)
    rows = []
    for i, acc in enumerate(runs, 1):
        print(f"[{i}/{len(runs)}] {acc}", flush=True)
        rec = {"run": acc, "status": "not-attempted", "bytes": 0, "seconds": 0}
        for attempt in range(1, args.max_attempts + 1):
            rec = fetch_one(acc, dest)
            print(f"    attempt {attempt}: {rec['status']} "
                  f"{rec['bytes']/1e6:.1f} MB in {rec['seconds']}s", flush=True)
            if rec["status"] in ("ok", "cached"):
                break
            time.sleep(5 * attempt)
        rows.append(rec)
        # persist progress after every run so a crash loses nothing
        pd.DataFrame(rows).to_csv(dest / "fetch_log.csv", index=False)

    df = pd.DataFrame(rows)
    df.to_csv(dest / "fetch_log.csv", index=False)
    ok = int(df.status.isin(["ok", "cached"]).sum())
    print(f"\n{ok}/{len(df)} runs complete, {df[df.status.isin(['ok','cached'])].bytes.sum()/1e9:.2f} GB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
