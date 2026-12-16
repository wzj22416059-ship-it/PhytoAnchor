#!/usr/bin/env python
"""Query one bait gene and print its top structured co-expression evidence cards.

Example:
    python scripts/sandbox/coexpr/query_coexpr_card.py --bait Solyc12g008980 --top 50
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.coexpr.coexpr_engine import gene_of  # noqa: E402
from scripts.sandbox.coexpr.evidence_cards import load_evidence_engine  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bait", required=True, help="ITAG4.0 gene id (version suffix allowed)")
    ap.add_argument("--top", type=int, default=50)
    ap.add_argument("--out", default=None, help="optional CSV output path")
    ap.add_argument("--min-study-n", type=int, default=4)
    ap.add_argument("--rank-by", choices=["shrunk", "raw", "lcb90"],
                    default="shrunk",
                    help="ranking score (default: support-shrunk within-study score)")
    ap.add_argument("--shrink-k", type=float, default=5.0,
                    help="k in sqrt(N_eff/(N_eff+k)); default 5.0")
    args = ap.parse_args(argv)

    bait = gene_of(str(args.bait))
    try:
        engine = load_evidence_engine(extra_genes=[bait],
                                      min_study_n=args.min_study_n)
        cards = engine.top_cards(bait, top=args.top, rank_by=args.rank_by,
                                 shrink_k=args.shrink_k)
    except (KeyError, ValueError) as exc:
        print(f"[query_coexpr_card] {exc}", file=sys.stderr)
        return 2
    cards.insert(0, "bait_id", bait)
    if args.out:
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        cards.to_csv(out, index=False, encoding="utf-8-sig")
        print(f"wrote {out}", file=sys.stderr)
    else:
        cards.to_csv(sys.stdout, index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
