#!/usr/bin/env python
"""T07a step 1 (v2) -- fetch real tomato GEO supplementary expression matrices.

v2: parallel HTTP-range downloads (NCBI throttles ~15 KB/s per connection),
per-GSE Git checkpointing of *derived* matched matrices (raw downloads stay
in /tmp, never in Git), and resume-from-audit so sandbox restarts lose nothing.

Usage: GH_TOKEN=... python scripts/sandbox/real_geo/fetch_geo_tomato_matrices.py
"""
from __future__ import annotations
import argparse, concurrent.futures as cf, gzip, json, os, re, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gh_checkpoint import push_files

FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series"
SOLYC = re.compile(r"(Solyc\d{2}g\d{6})(?:\.\d+)?", re.IGNORECASE)
SOLYC_NC = re.compile(r"Solyc\d{2}g\d{6}", re.IGNORECASE)
GSM = re.compile(r"GSM\d+")
MAX_BYTES = 20 * 1024 * 1024   # practical cap for throttled link; spec allows 50 MB
NAME_HINT = re.compile(r"count|tpm|fpkm|rpkm|expr|matrix|gene|normalized|norm", re.I)
TABLE_EXT = re.compile(r"\.(csv|tsv|txt|xlsx)(\.gz)?$", re.I)
SKIP_EXT = re.compile(r"\.(fastq|fq|sra|bam|bai|bed|bigwig|bw|wig|gff|gtf|fasta|fa|png|pdf|html|zip|tar)(\.gz)?$", re.I)
S = requests.Session(); S.headers.update({"User-Agent": "PhytoAnchor-T07a/1.0"})

def polite_get(url, timeout=60, stream=False):
    time.sleep(0.34); return S.get(url, timeout=timeout, stream=stream)

def gse_ftp_dir(gse):
    n = gse[3:]; stem = n[:-3] + "nnn" if len(n) > 3 else "nnn"
    return f"{FTP}/GSE{stem}/{gse}"

def list_suppl(gse):
    try:
        r = polite_get(gse_ftp_dir(gse) + "/suppl/")
        if r.status_code != 200: return []
        return [h for h in re.findall(r'href="([^"?/][^"]*)"', r.text) if not h.startswith("/")]
    except Exception: return []

def head_size(url):
    try:
        time.sleep(0.2); r = S.head(url, timeout=30, allow_redirects=True)
        if r.status_code == 200: return int(r.headers.get("Content-Length", 0)) or None
    except Exception: pass
    return None

def _range(url, a, b):
    for attempt in range(3):
        try:
            r = S.get(url, timeout=120, headers={"Range": f"bytes={a}-{b}"})
            if r.status_code in (200, 206): return a, r.content
        except Exception:
            time.sleep(1 + attempt)
    raise IOError(f"range {a}-{b} failed: {url}")

def download(url, dest, workers=10):
    if dest.exists() and dest.stat().st_size > 0: return dest.stat().st_size
    sz = head_size(url)
    if sz and sz <= 256 * 1024:
        r = polite_get(url, timeout=120); r.raise_for_status()
        dest.write_bytes(r.content); return len(r.content)
    if sz is None:
        r = polite_get(url, timeout=300, stream=True); r.raise_for_status()
        n = 0
        with open(dest, "wb") as fh:
            for ch in r.iter_content(1 << 16):
                n += len(ch)
                if n > MAX_BYTES: raise ValueError("exceeds cap")
                fh.write(ch)
        return n
    chunk = 128 * 1024
    ranges = [(a, min(a + chunk - 1, sz - 1)) for a in range(0, sz, chunk)]
    buf = bytearray(sz)
    with cf.ThreadPoolExecutor(workers) as ex:
        for a, data in ex.map(lambda rb: _range(*([url] + list(rb))), ranges):
            buf[a:a + len(data)] = data
    dest.write_bytes(bytes(buf)); return sz


import zlib

def peek_header(url, fname, nbytes=65536):
    """Fetch first 64 KB and return the header line (works for .gz via zlib prefix)."""
    try:
        r = S.get(url, timeout=60, headers={"Range": f"bytes=0-{nbytes-1}"})
        if r.status_code not in (200, 206): return None
        data = r.content
        if fname.endswith(".gz"):
            d = zlib.decompressobj(31)
            try: text = d.decompress(data).decode("utf-8", errors="replace")
            except Exception: return None
        else:
            text = data.decode("utf-8", errors="replace")
        for line in text.splitlines():
            if line.strip() and not line.lstrip().startswith(("#", "!")):
                return line
    except Exception:
        return None
    return None

def header_mappable(header, gsm_title, manifest_gsms):
    if not header: return None
    best_sep, bn = "\t", 0
    for sep in ("\t", ",", ";"):
        n = len(header.split(sep))
        if n > bn: best_sep, bn = sep, n
    cols = [c.strip().strip('"') for c in header.split(best_sep)[1:]]
    t2g = build_title_keys(gsm_title)
    hit = 0
    for c in cols:
        m = GSM.search(c)
        if m and m.group(0) in manifest_gsms: hit += 1
        elif norm_key(c) in t2g and t2g[norm_key(c)] in manifest_gsms: hit += 1
    return hit

def series_gsm_titles(gse, raw_dir):
    dest = raw_dir / gse / f"{gse}_series_matrix.txt.gz"
    dest.parent.mkdir(parents=True, exist_ok=True)
    url = gse_ftp_dir(gse) + f"/matrix/{gse}_series_matrix.txt.gz"
    try:
        if not dest.exists():
            if head_size(url) is None:
                r = polite_get(gse_ftp_dir(gse) + "/matrix/")
                if r.status_code != 200: return {}
                c = re.findall(r'href="([^"]*series_matrix\.txt\.gz)"', r.text)
                if not c: return {}
                url = gse_ftp_dir(gse) + "/matrix/" + c[0]
            download(url, dest)
        accs = titles = None
        with gzip.open(dest, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("!Sample_geo_accession"):
                    accs = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                elif line.startswith("!Sample_title"):
                    titles = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                if accs and titles: break
        if accs and titles and len(accs) == len(titles): return dict(zip(accs, titles))
    except Exception: pass
    return {}

def norm_key(s): return re.sub(r"[^a-z0-9]", "", str(s).lower())

def build_title_keys(gsm_title):
    from collections import Counter
    keys = {norm_key(t): g for g, t in gsm_title.items()}
    br = []
    for g, t in gsm_title.items():
        for m in re.findall(r"[\[\(]([^\]\)]+)[\]\)]", str(t)):
            br.append((norm_key(m), g))
    cnt = Counter(k for k, _ in br)
    for k, g in br:
        if cnt[k] == 1 and k not in keys:
            keys[k] = g
    return keys


def sniff_read(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
            head = [fh.readline() for _ in range(30)]
    except Exception: return None
    bi, bs, bn = 0, "\t", 0
    for i, line in enumerate(head):
        if not line.strip() or line.lstrip().startswith(("#", "!")): continue
        for sep in ("\t", ",", ";"):
            n = len(line.split(sep))
            if n > bn: bi, bs, bn = i, sep, n
    if bn < 3: return None
    try:
        df = pd.read_csv(path, sep=bs, skiprows=bi, low_memory=False, on_bad_lines="skip")
        return df if df.shape[1] >= 3 else None
    except Exception: return None

def read_table(path):
    if str(path).lower().endswith((".xlsx", ".xlsx.gz")):
        try: return [(k, v) for k, v in pd.read_excel(path, sheet_name=None).items() if v.shape[1] >= 3]
        except Exception: return []
    df = sniff_read(path)
    return [("", df)] if df is not None else []

def find_gene_col(df):
    best, bf = None, 0.0
    for c in df.columns:
        if df[c].dtype != object: continue
        frac = df[c].astype(str).str.contains(SOLYC_NC, regex=True).mean()
        if frac > bf: best, bf = c, frac
        if frac > 0.9: break
    return (best, bf) if best is not None and bf >= 0.3 else None

def guess_unit(fname, X):
    f = fname.lower()
    if "tpm" in f: return "TPM"
    if "fpkm" in f or "rpkm" in f: return "FPKM"
    if "count" in f: return "counts"
    fin = X[np.isfinite(X)]
    if fin.size and np.all(np.abs(fin - np.round(fin)) < 1e-6) and fin.max() > 500: return "counts"
    return "FPKM_like"

def process_table(gse, fname, sheet, df, gsm_title, manifest_gsms, t2, t4, per_study_dir):
    gc = find_gene_col(df)
    if gc is None: return None
    gcol, _ = gc
    genes = df[gcol].astype(str).str.extract(SOLYC, expand=False)
    ok = genes.notna()
    ver = df.loc[ok, gcol].astype(str).str.extract(r"Solyc\d{2}g\d{6}\.(\d+)", expand=False).dropna()
    df, genes = df[ok].reset_index(drop=True), genes[ok].str.replace(r"\.\d+$", "", regex=True)
    num_cols = []
    for c in df.columns:
        if c == gcol: continue
        v = pd.to_numeric(df[c], errors="coerce")
        if v.notna().mean() >= 0.9:
            df[c] = v; num_cols.append(c)
    if len(num_cols) < 3: return None
    title2gsm = build_title_keys(gsm_title)
    col2gsm, unmapped = {}, []
    for c in num_cols:
        m = GSM.search(str(c))
        if m and m.group(0) in gsm_title: col2gsm[c] = m.group(0)
        elif norm_key(c) in title2gsm: col2gsm[c] = title2gsm[norm_key(c)]
        else: unmapped.append(str(c))
    matched = {c: g for c, g in col2gsm.items() if g in manifest_gsms}
    if len(matched) < 3:
        return {"status": "too_few_manifest_samples", "n_gsm_matched": len(matched),
                "n_samples_in_file": len(num_cols), "unmapped_example": str(unmapped[:5])}
    sub = df[list(matched.keys())].copy()
    sub.columns = [matched[c] for c in matched]
    sub.index = genes.values
    sub = sub.fillna(0.0).clip(lower=0)
    unit = guess_unit(fname, sub.to_numpy(dtype=float))
    sub = sub.groupby(level=0).sum() if unit == "counts" else sub.groupby(level=0).mean()
    if unit != "counts": sub = sub.round(4)
    itag = "unversioned"
    if len(ver):
        itag = "ITAG" + {"1": "2.4/3.2(.1)", "2": "2.4/3.2(.2)", "3": "4.0(.3)", "4": "4.0(.4)"}.get(
            ver.mode().iloc[0], "v" + ver.mode().iloc[0])
    rel = f"tasks/inbox/T07a_real_geo_expr/per_study/{gse}.matched.tsv.gz"
    sub.to_csv(per_study_dir / f"{gse}.matched.tsv.gz", sep="\t", compression="gzip")
    gsms = set(sub.columns)
    return {"status": "ok", "unit": unit, "itag_guess": itag, "n_genes_total": int(sub.shape[0]),
            "n_samples_in_file": len(num_cols), "n_gsm_matched": len(gsms),
            "matched_task2": len(gsms & t2), "matched_task4": len(gsms & t4),
            "matched_path": rel, "unmapped_example": str(unmapped[:5])}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-dir", type=Path, default=Path("/tmp/geo_raw"))
    ap.add_argument("--out", type=Path, default=Path("tasks/inbox/T07a_real_geo_expr"))
    ap.add_argument("--no-push", action="store_true")
    args = ap.parse_args()
    t2df = pd.read_csv("data/manifests/tomato_task2_tissue_v1.csv")
    t4df = pd.read_csv("data/manifests/tomato_task4_cultivar_leaf_v1.csv")
    t2, t4 = set(t2df["gsm"]), set(t4df["gsm"]); all_gsm = t2 | t4
    g4 = list(dict.fromkeys(t4df["gse"]))
    g2 = [g for g in dict.fromkeys(t2df["gse"]) if g not in set(g4)]
    gses = g4 + g2   # task4 cultivar studies first
    per_study = args.out / "per_study"; per_study.mkdir(parents=True, exist_ok=True)
    args.raw_dir.mkdir(parents=True, exist_ok=True)
    audit_path = args.out / "geo_suppl_audit.csv"
    rows = pd.read_csv(audit_path).to_dict("records") if audit_path.exists() else []
    done = {r["gse"] for r in rows if r.get("status") != "no_usable_table"}
    rows = [r for r in rows if r.get("status") != "no_usable_table"]
    nman = pd.concat([t2df, t4df]).drop_duplicates("gsm").groupby("gse").size().to_dict()
    print(f"{len(gses)} GSEs total, {len(done)} already audited", flush=True)
    pushed_since = 0
    for i, gse in enumerate(gses):
        if gse in done: continue
        print(f"[{i+1}/{len(gses)}] {gse}", flush=True)
        base = {"gse": gse, "n_manifest_gsm": int(nman.get(gse, 0))}
        files = list_suppl(gse)
        cands = [f for f in files if TABLE_EXT.search(f) and not SKIP_EXT.search(f)]
        hinted = [f for f in cands if NAME_HINT.search(f)] or cands
        if not cands:
            rows.append({**base, "status": "no_suppl_table", "suppl_files": ";".join(files)[:300]})
        else:
            gsm_title = series_gsm_titles(gse, args.raw_dir)
            best, skipped_large = None, []
            for fname in hinted[:6]:
                url = gse_ftp_dir(gse) + "/suppl/" + fname
                sz = head_size(url)
                if sz is not None and sz > MAX_BYTES:
                    skipped_large.append(f"{fname}:{sz}"); continue
                if not fname.lower().endswith((".xlsx", ".xlsx.gz")):
                    hdr = peek_header(url, fname)
                    hm = header_mappable(hdr, gsm_title, all_gsm)
                    if hm is not None and hm < 3:
                        skipped_large.append(f"{fname}:peek_unmappable({hm})")
                        print(f"  peek skip {fname}: only {hm} mappable manifest cols", flush=True)
                        continue
                dest = args.raw_dir / gse / fname; dest.parent.mkdir(parents=True, exist_ok=True)
                try: sz = download(url, dest)
                except Exception as e:
                    print(f"  dl fail {fname}: {e}", flush=True); continue
                for sheet, df in read_table(dest):
                    try: res = process_table(gse, fname, sheet, df, gsm_title, all_gsm, t2, t4, per_study)
                    except Exception as e:
                        print(f"  parse fail {fname}/{sheet}: {e}", flush=True); res = None
                    if res and res.get("status") == "ok":
                        if best is None or res["n_gsm_matched"] > best["n_gsm_matched"]:
                            best = {**res, "file": fname, "sheet": sheet, "bytes": sz}
                if best and best["n_gsm_matched"] >= base["n_manifest_gsm"]: break
            if best:
                rows.append({**base, **best})
                print(f"  OK {best['file']} {best['unit']} genes={best['n_genes_total']} matched={best['n_gsm_matched']}", flush=True)
            else:
                rows.append({**base, "status": "no_mappable_table",
                             "suppl_files": ";".join(cands)[:200], "skipped_large": ";".join(skipped_large)[:200]})
        pd.DataFrame(rows).to_csv(audit_path, index=False)
        pushed_since += 1
        if not args.no_push:
            payload = {"tasks/inbox/T07a_real_geo_expr/geo_suppl_audit.csv": audit_path.read_bytes()}
            if rows[-1].get("status") == "ok":
                p = rows[-1]["matched_path"]; payload[p] = Path(p).read_bytes()
            try:
                sha = push_files(payload, f"result(T07a): checkpoint {gse} ({rows[-1].get('status')})")
                print(f"  pushed {sha[:8]}", flush=True); pushed_since = 0
            except Exception as e:
                print(f"  PUSH FAIL: {e}", flush=True)
    print("FETCH DONE", flush=True)

if __name__ == "__main__":
    main()
