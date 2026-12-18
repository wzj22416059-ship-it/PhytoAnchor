"""T14.2 driver -- fetch -> extract 1M reads -> delete, one sample at a time.

The extraction itself is done by the guest script named by
``PHYTOANCHOR_T14_EXTRACT_SH`` (the same fasterq-dump + seqtk pattern that worked for
T12); this driver only orchestrates fetch/delete so that at most one raw .sra and
one full FASTQ exist at any moment.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))

from scripts.sandbox.wsl_minipilot.fetch_sra_minipilot import fetch_one  # noqa: E402

SRA_DIR = Path(os.environ.get(
    "PHYTOANCHOR_T14_SRA_DIR", REPO / "tmp" / "t14_work" / "sra"))
EXTRACT_SH = os.environ.get("PHYTOANCHOR_T14_EXTRACT_SH", "/tmp/t14_extract.sh")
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


def _wsl_path(path: Path) -> str:
    """Map a host path to its WSL /mnt/<drive>/... spelling without hardcoding D:."""
    resolved = Path(path).resolve()
    if os.name == "nt" and resolved.drive:
        drive = resolved.drive.rstrip(":").lower()
        rest = "/".join(part for part in resolved.parts[1:]
                        if part not in ("\\", "/"))
        return f"/mnt/{drive}/{rest}"
    return resolved.as_posix()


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
        src = _wsl_path(sra)
        r = wsl(f"bash {EXTRACT_SH} {gsm} {src} {READS}")
        print("    " + (r.stdout.strip() or r.stderr.strip()[:200]), flush=True)
        sra.unlink(missing_ok=True)
        print(f"    deleted {sra.name}; guest_free={free_gb():.0f}G", flush=True)
    print("DONE")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
