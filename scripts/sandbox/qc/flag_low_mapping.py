"""Flag low-mapping samples before they enter any downstream cohort.

The audit of `8227cb0` found that nothing in the repo gates on
``salmon_percent_mapped``: the value is written into each sample's QC JSON and
then only *displayed*. The two Micro-Tom BGISEQ runs that map at 0.0028% passed
every check, reached the panel, contributed nothing, and were eventually removed
by hand "because the figure caption says so".

``01_run_sample_worker.sh`` is laptop-owned and read-only for this agent, so the
gate lives here instead: scan a directory of ``*_qc_summary.json`` and emit a
flag file listing samples below the threshold. Callers then exclude the flagged
set explicitly and reproducibly, instead of eyeballing a figure.

CLI
---
    python scripts/sandbox/qc/flag_low_mapping.py --root <dir> --min-mapped 5
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

DEFAULT_MIN_MAPPED = 5.0


def collect_qc(root: Path) -> dict[str, dict]:
    """Map sample id -> its QC JSON payload."""
    out: dict[str, dict] = {}
    for f in sorted(Path(root).glob("**/*_qc_summary.json")):
        try:
            payload = json.loads(f.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        gsm = payload.get("gsm") or f.parent.name
        out[str(gsm)] = payload
    return out


def flag_low_mapping(
    qc_by_sample: dict[str, dict],
    min_mapped: float = DEFAULT_MIN_MAPPED,
) -> dict:
    """Split samples into pass / flagged by ``salmon_percent_mapped``.

    Samples with no recorded mapping rate are returned in ``missing`` rather than
    silently passing -- absence of evidence is not a pass.
    """
    passed, flagged, missing = [], [], []
    for gsm, payload in qc_by_sample.items():
        raw = payload.get("salmon_percent_mapped")
        if raw is None:
            missing.append(gsm)
            continue
        try:
            rate = float(raw)
        except (TypeError, ValueError):
            missing.append(gsm)
            continue
        if rate < min_mapped:
            flagged.append({"gsm": gsm, "salmon_percent_mapped": round(rate, 4),
                            "reason": "low_mapping"})
        else:
            passed.append(gsm)
    return {
        "min_mapped": float(min_mapped),
        "n_total": len(qc_by_sample),
        "n_passed": len(passed),
        "n_flagged": len(flagged),
        "n_missing": len(missing),
        "passed": sorted(passed),
        "flagged": sorted(flagged, key=lambda r: r["salmon_percent_mapped"]),
        "missing": sorted(missing),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True, help="directory to search for *_qc_summary.json")
    ap.add_argument("--min-mapped", type=float, default=DEFAULT_MIN_MAPPED)
    ap.add_argument("--out", default=None, help="write the flag file here (JSON)")
    args = ap.parse_args()

    qc = collect_qc(Path(args.root))
    if not qc:
        print(f"no *_qc_summary.json under {args.root}", file=sys.stderr)
        return 1
    res = flag_low_mapping(qc, args.min_mapped)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    if args.out:
        Path(args.out).write_text(
            json.dumps(res, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
