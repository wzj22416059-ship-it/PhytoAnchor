"""T09 download loop -- keep retrying with Range resume until the cohort is local.

The link to ODP S3 flaps: a HEAD succeeds while the bulk GET dies mid-stream.
``fetch_one`` already resumes from the existing byte count, so repeated attempts
make progress instead of restarting. This loop keeps cycling until every run is
byte-complete or the deadline expires.

Run in the background; it deliberately does not touch Git.
"""

from __future__ import annotations

import os
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))

import pandas as pd  # noqa: E402

from scripts.sandbox.wsl_minipilot.fetch_sra_minipilot import (  # noqa: E402
    fetch_one,
    remote_size,
)

MANIFEST = REPO / "data" / "manifests" / "tomato_snp_proof_16.csv"
DEST = Path(os.environ.get(
    "PHYTOANCHOR_T09_SRA_DIR", REPO / "tmp" / "t09_work" / "sra"))
WSL_OUT = Path(os.environ.get(
    "PHYTOANCHOR_T09_WSL_OUT", REPO / "tmp" / "t09_work" / "wsl_out"))
HOURS = 4.0


def main() -> int:
    d = pd.read_csv(MANIFEST)
    DEST.mkdir(parents=True, exist_ok=True)
    done = {p.name for p in WSL_OUT.glob("GSM*")} if WSL_OUT.exists() else set()
    runs = [(r.gsm, r.srr_list, float(r.tot_sra_gb))
            for _, r in d.iterrows() if r.gsm not in done]
    total = sum(x[2] for x in runs)
    print(f"targets: {len(runs)} runs, {total:.2f} GB", flush=True)

    deadline = time.time() + HOURS * 3600
    cycle = 0
    while time.time() < deadline:
        cycle += 1
        pending = []
        for gsm, acc, gb in runs:
            p = DEST / f"{acc}.sra"
            want = remote_size(acc)
            if p.exists() and want and p.stat().st_size == want:
                continue
            pending.append((gsm, acc, gb))
        if not pending:
            print("ALL COMPLETE", flush=True)
            return 0
        print(f"[cycle {cycle}] pending {len(pending)}", flush=True)
        for _gsm, acc, _gb in pending[:3]:
            rec = fetch_one(acc, DEST)
            print(f"   {acc}: {rec['status']} {rec['bytes']/1e6:.1f} MB "
                  f"in {rec['seconds']}s", flush=True)
        time.sleep(45)
    print("deadline reached", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
