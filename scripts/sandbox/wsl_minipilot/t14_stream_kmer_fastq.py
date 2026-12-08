"""T14.2 driver -- fetch -> extract 1M reads -> delete, one sample at a time.

Disk hygiene is the hard constraint. The extraction itself is done by
``D:\\tmp\\t14_extract.sh`` (the same fasterq-dump + seqtk pattern that worked for
T12); this driver only orchestrates fetch/delete so that at most one raw .sra and
one full FASTQ exist at any moment.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

REPO = Path(r"C:\Users\Administrator\Documents\deepseek-harness\default-workspace\PhytoAnchor")
sys.path.insert(0, str(REPO))

from scripts.sandbox.wsl_minipilot.fetch_sra_minipilot import fetch_one  # noqa: E402

SRA_DIR = Path(r"D:\tmp\t14_work\sra")
EXTRACT_SH = "/mnt/d/tmp/t14_extract.sh"
READS = 1_000_000

# 2 cultivars x 2 studies x 2 samples
SAMPLES = [
    ("GSM1564145", "SRR1706546", "Ailsa Craig", "GSE64087", "leaf"),
    ("GSM1564146", "SRR1706547", "Ailsa Craig", "GSE64087", "leaf"),
    ("GSM7493339", "SRR24938659", "Ailsa Craig", "GSE235023", "leaf"),
    ("GSM7493331", "SRR24938667", "Ailsa Craig", "GSE235023", "fruit"),
    ("GSM5903716", "SRR18052905", "M82", "GSE196887", "root"),
    ("GSM5903717", "SRR18052882", "M82", "GSE196887", "root"),
    ("GSM8209506", "SRR28704531", "M82", "GSE264066", "leaf"),
    ("GSM8209505", "SRR28704532", "M82", "GSE264066", "leaf"),
]


def wsl(cmd: str) -> subprocess.CompletedProcess:
    return subprocess.run(["wsl", "-d", "Ubuntu", "-u", "root", "--", "bash", "-c", cmd],
                          capture_output=True, text=True)


def free_gb() -> float:
    r = wsl("df -BG / | tail -1 | awk '{print $4}'")
    try:
        return float(r.stdout.strip().replace("G", ""))
    except ValueError:
        return float("nan")


def main() -> int:
    SRA_DIR.mkdir(parents=True, exist_ok=True)
    for gsm, srr, cultivar, study, tissue in SAMPLES:
        print(f"=== {gsm} {cultivar} {study} {tissue} ({srr}) guest_free={free_gb():.0f}G",
              flush=True)
        sra = SRA_DIR / f"{srr}.sra"
        if not sra.exists():
            rec = fetch_one(srr, SRA_DIR)
            print(f"    fetch {rec['status']} {rec['bytes']/1e6:.1f} MB", flush=True)
        if not sra.exists():
            print("    FETCH FAILED, skipping", flush=True)
            continue
        src = "/mnt/d/tmp/t14_work/sra/" + sra.name
        r = wsl(f"bash {EXTRACT_SH} {gsm} {src} {READS}")
        print("    " + (r.stdout.strip() or r.stderr.strip()[:200]), flush=True)
        sra.unlink(missing_ok=True)
        print(f"    deleted {sra.name}; guest_free={free_gb():.0f}G", flush=True)
    print("DONE")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
