#!/usr/bin/env python
"""T13 -- lint the manuscript kit.

Three gates; any hit makes the process exit with code 1.

1. Retracted claims.  Numbers and assertions that were formally withdrawn
   must not appear anywhere in the kit (tables, manuscript, report).
2. Citation provenance.  Every DOI in the manuscript and the tables must be
   in ``docs/verified_papers.json``.
3. Numeric consistency.  Every number in the manuscript must match a value
   written to Table1-3 (the long-format registry), allowing only rounding at
   the last printed digit.  A short, explicit list of methodological
   constants (the significance level) is exempt.

CLI
---
    python scripts/sandbox/manuscript_tables/lint_retracted_claims.py [--kit DIR]
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_KIT = REPO_ROOT / "tasks" / "inbox" / "T13_manuscript_kit"
PAPERS = REPO_ROOT / "docs" / "verified_papers.json"

# gate 1: (name, pattern).  Written as patterns so that the literal strings
# are not repeated in this file's output or in any scanned document.
RETRACTED = [
    ("withdrawn GEO availability percentage",
     r"(?<![\d.])84\.5\s*(?:%|％)"),
    ("withdrawn LOSO value of the tissue cohort",
     r"(?<![\d.])0\.434(?!\d)"),
    ("withdrawn fold ratio between methods (latin)",
     r"(?<![\d.])13\s*(?:x|X|×)(?![\d\w])|(?<![\d.])13-fold"),
    ("withdrawn fold ratio between methods (chinese)",
     r"(?<![\d.])13\s*倍"),
    ("withdrawn p95 fold change (latin)",
     r"(?<![\d.])5\.5\s*(?:x|X|×)(?![\d\w])|(?<![\d.])5\.5-fold"),
    ("withdrawn p95 fold change (chinese)",
     r"(?<![\d.])5\.5\s*倍"),
    ("withdrawn intra-individual noise claim",
     r"(?<![\d.])80\s*(?:%|％)\s*(?:intra-individual|within-individual|个体内)"),
    ("withdrawn real-heterozygosity claim",
     r"(?<![\d.])54\s*(?:%|％)\s*(?:real|genuine|true|真实)\s*(?:het|杂合)"),
]

DOI = re.compile(r"10\.\d{4,9}/[^\s\"'<>|)\]}，。；,]+", re.I)
NUMBER = re.compile(r"(?<![\w.])(\d+(?:,\d{3})*(?:\.\d+)?(?:[eE][-+]?\d+)?)(?![\w])")
PLACEHOLDER = "[PLACEHOLDER: AWS_272_PILOT]"

# gate 3 exemptions: methodological constants that are not results
METHOD_CONSTANTS = {"0.05": "significance level of the promotion gate"}


def _rel(path: Path) -> str:
    """Repository-relative path when possible, absolute otherwise."""
    try:
        return str(path.relative_to(REPO_ROOT))
    except ValueError:
        return str(path)


def _scan(root: Path) -> list[Path]:
    return sorted(p for p in root.rglob("*")
                  if p.is_file() and p.suffix.lower() in {".md", ".tsv", ".tex", ".json"}
                  and p.name != "number_registry.json")


def gate_retracted(files: list[Path]) -> list[str]:
    hits = []
    for path in files:
        for no, line in enumerate(path.read_text(encoding="utf-8", errors="replace")
                                  .splitlines(), 1):
            for name, pattern in RETRACTED:
                if re.search(pattern, line, flags=re.I):
                    hits.append(f"{_rel(path)}:{no}: {name}")
    return hits


def gate_dois(files: list[Path]) -> tuple[list[str], int]:
    known = {str(p.get("doi", "")).strip().lower().rstrip(".")
             for p in json.loads(PAPERS.read_text(encoding="utf-8"))}
    problems, seen = [], 0
    for path in files:
        text = path.read_text(encoding="utf-8", errors="replace")
        for doi in DOI.findall(text):
            seen += 1
            if doi.strip().lower().rstrip(".") not in known:
                problems.append(f"{_rel(path)}: DOI not in "
                                f"docs/verified_papers.json: {doi}")
    return problems, seen


def _registry_numbers(kit: Path) -> tuple[set[str], list[float]]:
    reg = json.loads((kit / "tables" / "number_registry.json").read_text(encoding="utf-8"))
    tokens = set(reg["tokens"])
    values = list(reg.get("figure_values", [])) + [float(v) for v in reg.get("derived", {}).values()]
    for tok in tokens:
        try:
            values.append(float(tok.replace(",", "")))
        except ValueError:
            pass
    return tokens, values


def gate_numbers(kit: Path) -> list[str]:
    manuscript = kit / "MANUSCRIPT_METHODS_RESULTS_DRAFT.md"
    text = manuscript.read_text(encoding="utf-8")
    body = text.split("\n## References")[0]           # reference years are not results
    body = DOI.sub(" ", body)                          # DOIs are checked by gate 2
    tokens, values = _registry_numbers(kit)
    problems, checked = [], 0
    for tok in NUMBER.findall(body):
        raw = tok.replace(",", "")
        checked += 1
        if raw in tokens or raw in METHOD_CONSTANTS:
            continue
        try:
            val = float(raw)
        except ValueError:
            continue
        mantissa = raw.split("e")[0].split("E")[0]
        decimals = len(mantissa.split(".")[1]) if "." in mantissa else 0
        if "e" in raw.lower():
            ok = False                                # exponents must match exactly
        else:
            tol = 0.5 * 10 ** (-decimals) + 1e-12
            ok = any(abs(val - v) <= tol for v in values)
        if not ok:
            problems.append(f"{_rel(manuscript)}: number not found in "
                            f"Table1-3: {tok}")
    if PLACEHOLDER not in text:
        problems.append(f"{_rel(manuscript)}: missing {PLACEHOLDER}")
    print(f"gate 3: {checked} numeric tokens in the manuscript checked against "
          f"{len(tokens)} registry tokens")
    return problems


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--kit", default=str(DEFAULT_KIT))
    args = ap.parse_args()
    kit = Path(args.kit)
    files = _scan(kit)
    if not files:
        print(f"LINTER FAIL: nothing to scan under {kit}")
        return 1

    print(f"scanning {len(files)} text files under {_rel(kit)}")
    hits = gate_retracted(files)
    print(f"gate 1: {len(RETRACTED)} withdrawn-claim patterns -> {len(hits)} hit(s)")
    doi_problems, n_doi = gate_dois(files)
    print(f"gate 2: {n_doi} DOI occurrence(s) checked against verified_papers.json "
          f"-> {len(doi_problems)} problem(s)")
    problems = hits + doi_problems + gate_numbers(kit)

    if problems:
        print("\nLINTER FAIL:")
        for p in problems:
            print(f"  - {p}")
        return 1
    print("\nLINTER OK: 0 warnings")
    return 0


if __name__ == "__main__":
    sys.exit(main())
