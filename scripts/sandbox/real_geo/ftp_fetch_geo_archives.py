#!/usr/bin/env python
"""T07a.1b -- pull GEO series archives over FTP instead of HTTPS.

Why this exists: from this host the NCBI HTTPS endpoint degraded to the point
where a 2 KB file took ~19 s and TLS handshakes timed out, while ``ftp.ncbi.nlm.nih.gov``
on port 21 still answered in a few seconds. Large ``_RAW.tar`` transfers over
HTTPS stalled at zero bytes indefinitely.

This script mirrors the archive path over FTP, extracts only the expression-like
member files, and drops the tar. Already-extracted series are skipped, so it is
safe to re-run.
"""

from __future__ import annotations

import argparse
import ftplib
import sys
import tarfile
import time
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.real_geo.fetch_geo_tomato_matrices import (  # noqa: E402
    looks_like_expression,
)

FTP_HOST = "ftp.ncbi.nlm.nih.gov"


def ftp_path(gse: str, name: str) -> str:
    num = gse[3:]
    return f"/geo/series/GSE{num[:3]}nnn/{gse}/suppl/{name}"


def connect(timeout: int = 60) -> ftplib.FTP:
    ftp = ftplib.FTP(FTP_HOST, timeout=timeout)
    ftp.login()
    ftp.set_pasv(True)
    return ftp


def fetch_archive(ftp: ftplib.FTP, gse: str, name: str, dest: Path,
                  timeout_s: float = 900) -> Path:
    path = dest / name
    if path.exists() and path.stat().st_size > 0:
        return path
    tmp = path.with_suffix(path.suffix + ".part")
    t0 = time.time()
    with open(tmp, "wb") as fh:
        ftp.retrbinary(f"RETR {ftp_path(gse, name)}", fh.write, blocksize=262144)
    tmp.replace(path)
    print(f"      downloaded {path.stat().st_size/1e6:.1f} MB in {time.time()-t0:.0f}s")
    return path


def extract_members(tar_path: Path, out_dir: Path, max_member_mb: float = 60.0) -> list[str]:
    names = []
    with tarfile.open(tar_path) as tf:
        for mem in tf.getmembers():
            base = Path(mem.name).name
            if not mem.isfile() or not looks_like_expression(base):
                continue
            if mem.size > max_member_mb * 1e6:
                continue
            target = out_dir / base
            if target.exists() and target.stat().st_size > 0:
                names.append(base)
                continue
            src = tf.extractfile(mem)
            if src is None:
                continue
            target.write_bytes(src.read())
            names.append(base)
    return names


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dest", default=str(REPO_ROOT / "tmp" / "geo_suppl"))
    ap.add_argument("--series", nargs="*", default=None,
                    help="restrict to these GSE ids (default: all with tables)")
    ap.add_argument("--skip-mb", type=float, default=200.0,
                    help="skip an archive larger than this")
    args = ap.parse_args()

    audit_csv = REPO_ROOT / "tasks" / "inbox" / "T07a_real_geo_expr" / "geo_suppl_audit.csv"
    audit = pd.read_csv(audit_csv)
    work = audit[audit["n_expr_members"].fillna(0) > 0].copy()
    if args.series:
        work = work[work["gse"].isin(args.series)]

    dest = Path(args.dest)
    dest.mkdir(parents=True, exist_ok=True)
    print(f"{len(work)} series to fetch over FTP")

    ftp = connect()
    print(f"FTP connected to {FTP_HOST}")
    rows = []
    try:
        for _, r in work.iterrows():
            gse = r["gse"]
            out_dir = dest / gse
            out_dir.mkdir(parents=True, exist_ok=True)
            have = [p for p in out_dir.glob("*") if p.stat().st_size > 0
                    and looks_like_expression(p.name)]
            if len(have) >= 2:
                rows.append({"gse": gse, "status": "cached", "n_files": len(have),
                             "mb": round(sum(p.stat().st_size for p in have) / 1e6, 2)})
                print(f"  {gse}: cached ({len(have)} files)")
                continue
            if r["archive_mb"] and r["archive_mb"] > args.skip_mb:
                rows.append({"gse": gse, "status": "skipped-too-big", "n_files": 0,
                             "mb": r["archive_mb"]})
                print(f"  {gse}: skipped ({r['archive_mb']} MB > {args.skip_mb})")
                continue

            tar_name = f"{gse}_RAW.tar"
            print(f"  {gse}: fetching {tar_name} ({r['archive_mb']} MB)")
            try:
                tar = fetch_archive(ftp, gse, tar_name, out_dir)
                names = extract_members(tar, out_dir)
                tar.unlink(missing_ok=True)
                rows.append({"gse": gse, "status": "ok", "n_files": len(names),
                             "mb": round(sum((out_dir / n).stat().st_size for n in names) / 1e6, 2)})
                print(f"      extracted {len(names)} expression files")
            except Exception as exc:  # noqa: BLE001
                rows.append({"gse": gse, "status": "failed", "n_files": 0, "mb": None,
                             "note": f"{type(exc).__name__}: {exc}"})
                print(f"      FAILED {type(exc).__name__}: {exc}")
                try:
                    ftp = connect()          # reconnect after a dropped session
                except Exception:            # noqa: BLE001
                    pass
    finally:
        try:
            ftp.quit()
        except Exception:  # noqa: BLE001
            pass

    out = audit_csv.parent / "geo_ftp_fetch.csv"
    pd.DataFrame(rows).to_csv(out, index=False)
    ok = sum(1 for r in rows if r["status"] in ("ok", "cached"))
    print(f"\n{ok}/{len(rows)} series extracted")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
