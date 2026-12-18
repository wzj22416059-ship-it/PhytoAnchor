"""Pre-flight self-audit: catch the mistake-classes I actually made.

Every check here exists because I shipped a wrong number in this project at least
once. The point is to run this *before* writing a report, not after a reviewer
catches it.

Three checks, each mapped to a real failure:

``check_fold_power``      -- T07a: I reported a 6-fold LOSO mean where 5 folds had
                             a single class in the test set, so macro-F1 was a
                             0/1 artefact. Any reported mean must rest on >= 2
                             scorable folds, and the fold count must be stated.

``check_panel_provenance`` -- T12.1: I reported GSE65242 WT-vs-mutant IBS = 0.41
                             and called it non-isogenic. The panel had been built
                             from those same six samples' variants, which inflates
                             the distance 20x; on a neutral panel it is 0.020.
                             A panel that is a large fraction of the test samples'
                             own variant union is self-derived and must be flagged.

``check_claim_reproducible`` -- An audit reported my "91 passed / 11 skipped" as
                             unreproducible (74/12) because it never checked out
                             the commit. A claimed test count must be reproduced
                             at the exact commit it refers to.

CLI
---
    python scripts/sandbox/qc/preflight_selfaudit.py --report <path> [--results <csv>]
    python scripts/sandbox/qc/preflight_selfaudit.py --repro-commit 8227cb0 \
        --claimed "91 passed / 11 skipped"
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

MIN_FOLDS = 2
# If a panel's usable site count is at least this fraction of the union of the
# test samples' own variants, it is probably derived from them.
SELF_DERIVED_RATIO = 0.75


# ---------------------------------------------------------------------------
# 1. fold power
# ---------------------------------------------------------------------------
def check_fold_power(rows: list[dict], fold_key: str = "n_folds") -> dict:
    """Flag any reported mean that rests on fewer than MIN_FOLDS scorable folds."""
    problems = []
    checked = 0
    for i, row in enumerate(rows):
        if fold_key not in row:
            continue
        checked += 1
        raw = row[fold_key]
        try:
            n = int(raw)
        except (TypeError, ValueError):
            problems.append({"row": i, "reason": f"{fold_key}={raw!r} is not an int"})
            continue
        if n < MIN_FOLDS:
            label = row.get("method") or row.get("model") or row.get("tier") or f"row{i}"
            problems.append({
                "row": i, "label": label, "n_folds": n,
                "reason": (f"mean reported on {n} scorable fold(s); "
                           f"needs >= {MIN_FOLDS}"),
            })
    return {"check": "fold_power", "rows_checked": checked,
            "ok": not problems, "problems": problems}


# ---------------------------------------------------------------------------
# 2. panel provenance
# ---------------------------------------------------------------------------
def check_panel_provenance(panel_sites: int, union_sites: int) -> dict:
    """A panel built from the samples under test inflates their distance.

    ``panel_sites`` -- usable sites in the genotype matrix you measured on.
    ``union_sites`` -- number of distinct variant positions across the test
    samples' own VCFs.
    """
    if union_sites <= 0:
        return {"check": "panel_provenance", "ok": False,
                "reason": "union_sites must be > 0"}
    ratio = panel_sites / union_sites
    self_derived = ratio >= SELF_DERIVED_RATIO
    return {
        "check": "panel_provenance",
        "panel_sites": int(panel_sites),
        "union_sites": int(union_sites),
        "ratio": round(ratio, 3),
        "ok": not self_derived,
        "self_derived": self_derived,
        "reason": (None if not self_derived else
                   f"panel is {ratio:.0%} of the test samples' own variant union; "
                   "distances measured on it are inflated (GSE65242 saw 20x). "
                   "Use a panel from a larger cohort."),
    }


# ---------------------------------------------------------------------------
# 3. claim reproducibility
# ---------------------------------------------------------------------------
CLAIM_RE = re.compile(r"(\d+)\s*passed\s*[/,]?\s*(\d+)\s*skipped", re.I)


def parse_claim(text: str) -> tuple[int, int] | None:
    m = CLAIM_RE.search(text)
    return (int(m.group(1)), int(m.group(2))) if m else None


def _parse_pytest_counts(text: str) -> dict:
    """Parse the pytest summary line (passed/failed/errors/skipped)."""
    flat = text.replace("\n", " ")

    def count(pattern: str) -> int:
        hit = re.search(pattern, flat, flags=re.I)
        return int(hit.group(1)) if hit else 0

    return {
        "passed": count(r"(\d+)\s+passed\b"),
        "failed": count(r"(\d+)\s+failed\b"),
        "errors": count(r"(\d+)\s+errors?\b"),
        "skipped": count(r"(\d+)\s+skipped\b"),
    }


def run_pytest_at(commit: str, timeout: int = 600) -> dict | None:
    """Check the commit out into a throwaway worktree and run the suite there.

    The return value carries pytest's return code plus all four result
    counts.  A numeric count claim is not reproducible merely because the
    passed/skipped pair matches if the run also had failures/errors.
    """
    with tempfile.TemporaryDirectory() as tmp:
        wt = Path(tmp) / "wt"
        add = subprocess.run(["git", "worktree", "add", str(wt), commit],
                             cwd=REPO_ROOT, capture_output=True, text=True)
        if add.returncode != 0:
            return None
        try:
            run = subprocess.run(
                [sys.executable, "-m", "pytest", "tests", "-q"],
                cwd=wt, capture_output=True, text=True, timeout=timeout)
        finally:
            subprocess.run(["git", "worktree", "remove", str(wt), "--force"],
                           cwd=REPO_ROOT, capture_output=True, text=True)
        parsed = _parse_pytest_counts(run.stdout)
        parsed["returncode"] = int(run.returncode)
        return parsed


def check_claim_reproducible(commit: str, claimed: str) -> dict:
    parsed_claim = parse_claim(claimed)
    if parsed_claim is None:
        return {"check": "claim_reproducible", "ok": False,
                "reason": f"cannot parse a 'N passed / M skipped' claim from {claimed!r}"}
    actual = run_pytest_at(commit)
    if actual is None:
        return {"check": "claim_reproducible", "ok": False,
                "reason": f"could not run pytest at {commit}"}
    counts_match = (actual["passed"], actual["skipped"]) == parsed_claim
    clean_run = (actual["returncode"] == 0 and actual["failed"] == 0
                 and actual["errors"] == 0)
    ok = bool(counts_match and clean_run)
    if not clean_run:
        reason = (f"pytest at {commit} was not clean: returncode="
                  f"{actual['returncode']}, failed={actual['failed']}, "
                  f"errors={actual['errors']}")
    elif not counts_match:
        reason = "claimed counts do not reproduce at this commit"
    else:
        reason = None
    return {
        "check": "claim_reproducible",
        "commit": commit,
        "claimed": {"passed": parsed_claim[0], "skipped": parsed_claim[1]},
        "actual": {"passed": actual["passed"], "skipped": actual["skipped"],
                   "failed": actual["failed"], "errors": actual["errors"],
                   "returncode": actual["returncode"]},
        "ok": ok,
        "reason": reason,
    }


# ---------------------------------------------------------------------------
# report-level scan
# ---------------------------------------------------------------------------
MEAN_RE = re.compile(r"(LOSO|AUROC|macro[- ]F1)[^\n]{0,60}?(\d\.\d+)", re.I)
FOLD_HINT_RE = re.compile(
    r"(folds?|scorable|n\s*[=＝]\s*\d+|折|样本|例|研究|对)", re.I)
RETRACTED_GENE = "solyc12g006820"
RETRACTED_TARGET_RE = re.compile(r"\b(?:Sl)?ASAT1\b", re.I)
# Negation cues that make a statement an explicit retraction, not a claim.
RETRACTION_NEGATION_RE = re.compile(
    r"(?:\bnot\b|\bnever\b|\bneither\b|\bnor\b|\bnon-?\b|\bisn't\b|\bwasn't\b|\bwas not\b|"
    r"\bis not\b|\bnot a\b|\bnot equal\b|\bdoes not equal\b|\bno longer\b|\bno evidence\b|\babsent\b|"
    r"\bretract(?:ed|ion|s)?\b|\bwithdraw(?:n|n)?\b|\bexclud(?:e|ed|es|ing)\b|"
    r"\bruled out\b|\bdoes not\b|\bdo not\b|\bcannot\b|\bnegative\b|"
    r"\bwrong(?:ly)?\b|\bfalse(?:ly)?\b|\bmislabel(?:ed|led)?\b|"
    r"!=|≠|"
    r"不是|并非|不属于|撤销|撤回|撤稿|排除|否定|误标|误认|错误|不再是|"
    r"非\s*(?:Sl)?ASAT1|没有|不存在|不能|不可)",
    re.I,
)


def check_retraction_guard(text: str) -> dict:
    """Flag reports that assert Solyc12g006820 is a SlASAT1 candidate/ortholog.

    A line containing both the retracted gene id and ``SlASAT1``/``ASAT1`` is a
    violation unless the same line also carries an explicit negation/retraction
    cue (e.g. ``is NOT SlASAT1``, ``撤销 ... SlASAT1 候选``).  This guard exists
    because T19 sequence-verified that Solyc12g006820 is not SlASAT1; the old
    T17 candidate label must never re-enter future report text.
    """
    problems = []
    for i, line in enumerate(text.splitlines(), 1):
        # Markdown formatting (inline code/emphasis) must not hide either the
        # retracted id or a negation such as `非 `SlASAT1``.
        probe = line.replace("`", "").replace("*", "")
        low = probe.lower()
        if RETRACTED_GENE not in low or not RETRACTED_TARGET_RE.search(probe):
            continue
        if RETRACTION_NEGATION_RE.search(probe):
            continue
        problems.append({
            "line": i,
            "text": line.strip()[:160],
            "reason": ("retracted gene Solyc12g006820 is called SlASAT1/ASAT1 "
                       "without a negation or retraction cue"),
        })
    return {"check": "retraction_guard", "problems": problems,
            "ok": not problems}


def check_report_text(text: str) -> dict:
    """Flag metric claims in prose that carry no fold count or sample size."""
    problems = []
    for i, line in enumerate(text.splitlines(), 1):
        if not MEAN_RE.search(line):
            continue
        if FOLD_HINT_RE.search(line):
            continue
        problems.append({"line": i, "text": line.strip()[:120],
                         "reason": "metric stated without a fold count or n"})
    retraction = check_retraction_guard(text)
    problems.extend(retraction["problems"])
    return {"check": "report_text", "problems": problems, "ok": not problems,
            "retraction_guard_ok": retraction["ok"]}


# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=None, help="CSV/JSON of per-method results")
    ap.add_argument("--report", default=None, help="markdown report to scan")
    ap.add_argument("--fold-key", default="n_folds")
    ap.add_argument("--panel-sites", type=int, default=None)
    ap.add_argument("--union-sites", type=int, default=None)
    ap.add_argument("--repro-commit", default=None)
    ap.add_argument("--claimed", default=None)
    args = ap.parse_args()

    results = []
    if args.results:
        p = Path(args.results)
        if p.suffix == ".json":
            loaded = json.loads(p.read_text(encoding="utf-8"))
            results = loaded if isinstance(loaded, list) else [loaded]
        else:
            import pandas as pd
            results = pd.read_csv(p).to_dict("records")
        print(json.dumps(check_fold_power(results, args.fold_key), indent=2,
                         ensure_ascii=False))

    if args.panel_sites is not None and args.union_sites is not None:
        print(json.dumps(check_panel_provenance(args.panel_sites, args.union_sites),
                         indent=2, ensure_ascii=False))

    if args.repro_commit and args.claimed:
        print(json.dumps(check_claim_reproducible(args.repro_commit, args.claimed),
                         indent=2, ensure_ascii=False))

    if args.report:
        print(json.dumps(check_report_text(Path(args.report).read_text(encoding="utf-8")),
                         indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
