#!/usr/bin/env python
"""T16 audit of the 260-sample AWS pilot: completion, library protocol, reference bias, cost.

Reads the committed pilot tables, computes every number the T16 report and figure quote,
and writes them to one JSON file.  Standard library only: the rank tests are implemented
here, checked against brute-force enumeration at run time (``self_check`` in the output)
and against SciPy in tests/test_il_pan.py where SciPy is installed.

    python scripts/sandbox/viz/t16_aws260_audit.py [--out FILE]

What the columns mean (scripts/cloud/01_run_sample_worker.sh): ``salmon_percent_mapped``
is the share of processed fragments that map to the ITAG4.0 (Heinz 1706) CDS index;
``chloroplast_read_frac`` and ``rrna_read_frac`` are shares of all mapped fragments;
``inferred_protocol_task1`` is "rRNA_depleted_likely" when either share reaches 5% and
"polyA_likely" otherwise, so the label is a rule applied to the two other columns;
``wall_seconds`` is one worker's time for one sample, download included.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
import random
import re
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
INPUTS = {
    "fingerprints": REPO_ROOT / "data" / "pilot_260" / "tomato_full_qc_fingerprints.csv",
    "missing": REPO_ROOT / "data" / "pilot_260" / "tomato_full_missing_samples.txt",
    "canonical": REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv",
    "manifest": REPO_ROOT / "data" / "manifests" / "tomato_pilot_284_srr_resolved.csv",
    "batch_script": REPO_ROOT / "scripts" / "cloud" / "02_run_pilot_batch.sh",
    "worker_script": REPO_ROOT / "scripts" / "cloud" / "01_run_sample_worker.sh",
    "budget_quote": REPO_ROOT / "reports" / "T04_aws_us_east_1_budget_quote.md",
}
EVIDENCE = REPO_ROOT / "tasks" / "inbox" / "T09_real_snp_16" / "real_16_qc_fingerprints.csv"
DEFAULT_OUT = REPO_ROOT / "tasks" / "inbox" / "T16_il_pan_and_260_audit" / "aws260_audit_summary.json"

NAMED_CULTIVARS = ("Heinz 1706", "M82", "Moneymaker", "Ailsa Craig", "Micro-Tom")
OTHER_GROUP = "other/wild"
POLYA, RRNA = "polyA_likely", "rRNA_depleted_likely"
SAMPLE_TARGETS = (260, 1000, 3206)
SALMON_KMER = 31


# ---------------------------------------------------------------------------
# rank tests
# ---------------------------------------------------------------------------
def midranks(values: list) -> list:
    """Ranks 1..n, tied values sharing their average rank."""
    order = sorted(range(len(values)), key=values.__getitem__)
    rank = [0.0] * len(values)
    start = 0
    while start < len(values):
        stop = start
        while stop + 1 < len(values) and values[order[stop + 1]] == values[order[start]]:
            stop += 1
        for position in range(start, stop + 1):
            rank[order[position]] = (start + stop) / 2.0 + 1.0
        start = stop + 1
    return rank


def tie_sum(values: list) -> int:
    return sum(count ** 3 - count for count in Counter(values).values())


def gamma_q(a: float, x: float) -> float:
    """Regularised upper incomplete gamma Q(a, x); Press et al., Numerical Recipes."""
    if x <= 0.0:
        return 1.0
    if x < a + 1.0:                                   # series for P(a, x)
        term = total = 1.0 / a
        for number in range(1, 100000):
            term *= x / (a + number)
            total += term
            if abs(term) < abs(total) * 1e-15:
                break
        return 1.0 - total * math.exp(-x + a * math.log(x) - math.lgamma(a))
    tiny = 1e-300                                     # continued fraction for Q(a, x)
    b, c, d = x + 1.0 - a, 1.0 / tiny, 1.0 / (x + 1.0 - a)
    fraction = d
    for number in range(1, 100000):
        an = -number * (number - a)
        b += 2.0
        d = an * d + b
        d = tiny if abs(d) < tiny else d
        c = b + an / c
        c = tiny if abs(c) < tiny else c
        d = 1.0 / d
        delta = d * c
        fraction *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * fraction


def chi2_sf(x: float, df: float) -> float:
    """Probability that a chi-square variable with df degrees of freedom exceeds x."""
    return gamma_q(df / 2.0, x / 2.0)


def _labeling_counts(x: list, y: list) -> dict:
    """How many of the C(n1+n2, n1) labelings give each value of U (x above y, ties excluded)."""
    n1, n2 = len(x), len(y)
    counts, placed = {(0, 0): 1}, 0
    for value in sorted(set(x + y)):
        total = x.count(value) + y.count(value)
        following = defaultdict(int)
        for (drawn, partial), count in counts.items():
            # enough of this value has to go to x for y not to exceed n2, and not so much that x exceeds n1
            least = max(0, total - (n2 - (placed - drawn)))
            for take in range(least, min(total, n1 - drawn) + 1):
                # each value taken for x sits above every smaller value already given to y
                following[(drawn + take, partial + take * (placed - drawn))] += count * math.comb(total, take)
        counts, placed = dict(following), placed + total
    return counts


def mann_whitney(x: list, y: list) -> dict:
    """Two-sided Mann-Whitney U test of x against y.

    The p-value is twice the smaller tail, capped at 1, as in SciPy.  The exact
    distribution is enumerated, ties included, when the smaller group has at most 12
    values (SciPy's own "exact" method ignores ties); otherwise a normal approximation
    with tie and continuity correction is used, which equals SciPy's "asymptotic".
    """
    n1, n2 = len(x), len(y)
    pooled = x + y
    size = n1 + n2
    u1 = sum(midranks(pooled)[:n1]) - n1 * (n1 + 1) / 2.0        # (x > y) plus half of the ties
    strict = u1 - 0.5 * sum(1 for a in x for b in y if a == b)
    if min(n1, n2) <= 12:
        counts = _labeling_counts(x, y)
        labelings = math.comb(size, n1)
        below = sum(count for (_drawn, u), count in counts.items() if u <= strict + 1e-9) / labelings
        above = sum(count for (_drawn, u), count in counts.items() if u >= strict - 1e-9) / labelings
        p, method = min(1.0, 2.0 * min(below, above)), "exact"
    else:
        mean = n1 * n2 / 2.0
        spread = math.sqrt(n1 * n2 / 12.0 * ((size + 1) - tie_sum(pooled) / (size * (size - 1.0))))
        step = 0.5 * (1.0 if u1 > mean else -1.0 if u1 < mean else 0.0)
        p, method = math.erfc(abs(u1 - mean - step) / spread / math.sqrt(2.0)), \
            "normal approximation with tie and continuity correction"
    return {
        "n1": n1, "n2": n2, "U": u1, "p": p, "method": method,
        "rank_biserial": 2.0 * u1 / (n1 * n2) - 1.0,
        "hodges_lehmann_difference": statistics.median([a - b for a in x for b in y]),
        "median_difference": statistics.median(x) - statistics.median(y),
    }


def kruskal_wallis(groups: dict) -> dict:
    """Kruskal-Wallis test over the named groups; p from the chi-square distribution."""
    names = [name for name, values in groups.items() if values]
    pooled = [value for name in names for value in groups[name]]
    size = len(pooled)
    if len(names) < 2 or size < 3:
        return None
    rank = midranks(pooled)
    sums, offset = {}, 0
    for name in names:
        sums[name] = sum(rank[offset:offset + len(groups[name])])
        offset += len(groups[name])
    h = 12.0 / (size * (size + 1.0)) * sum(sums[name] ** 2 / len(groups[name]) for name in names) \
        - 3.0 * (size + 1.0)
    h /= 1.0 - tie_sum(pooled) / (size ** 3 - size)
    return {"H": h, "df": len(names) - 1, "p": chi2_sf(h, len(names) - 1), "n": size,
            "groups": {name: len(groups[name]) for name in names}}


def holm(pvalues: list) -> list:
    """Holm step-down adjusted p-values."""
    order = sorted(range(len(pvalues)), key=pvalues.__getitem__)
    adjusted, running = [0.0] * len(pvalues), 0.0
    for position, index in enumerate(order):
        running = max(running, min(1.0, (len(pvalues) - position) * pvalues[index]))
        adjusted[index] = running
    return adjusted


def _kruskal_by_hand(groups: dict) -> float:
    """The tie-corrected H, written out separately from kruskal_wallis()."""
    values = [value for group in groups.values() for value in group]
    size = len(values)
    rank = midranks(values)
    total, offset = 0.0, 0
    for group in groups.values():
        total += sum(rank[offset:offset + len(group)]) ** 2 / len(group)
        offset += len(group)
    ties = sum(count ** 3 - count for count in Counter(values).values())
    return (12.0 / (size * (size + 1)) * total - 3.0 * (size + 1)) / (1.0 - ties / (size ** 3 - size))


def self_check() -> dict:
    """Compare the tests with enumeration and with closed forms."""
    rng = random.Random(20261216)
    worst_u = worst_h = 0.0
    permutation_gap = 0.0
    for _ in range(20):
        x = [rng.randint(0, 5) for _ in range(4)]
        y = [rng.randint(0, 5) for _ in range(5)]
        pooled = x + y
        labelings = list(itertools.combinations(range(9), 4))

        def u_of(chosen: tuple) -> int:
            return sum(1 for i in range(9) for j in range(9)
                       if i in chosen and j not in chosen and pooled[i] > pooled[j])

        observed = sum(1 for a in x for b in y if a > b)
        tail = Counter(u_of(chosen) for chosen in labelings)
        below = sum(count for u, count in tail.items() if u <= observed) / len(labelings)
        above = sum(count for u, count in tail.items() if u >= observed) / len(labelings)
        worst_u = max(worst_u, abs(mann_whitney(x, y)["p"] - min(1.0, 2.0 * min(below, above))))

        groups = {name: [rng.randint(0, 6) for _ in range(rng.randint(2, 4))] for name in "abc"}
        expected = kruskal_wallis(groups)
        values = [value for group in groups.values() for value in group]
        sizes = [len(group) for group in groups.values()]
        extreme = total = 0
        for first in itertools.combinations(range(len(values)), sizes[0]):
            rest = [index for index in range(len(values)) if index not in first]
            for second in itertools.combinations(rest, sizes[1]):
                relabelled = {"a": [values[i] for i in first], "b": [values[j] for j in second],
                              "c": [values[k] for k in rest if k not in second]}
                statistic = kruskal_wallis(relabelled)["H"]
                worst_h = max(worst_h, abs(statistic - _kruskal_by_hand(relabelled)))
                extreme += statistic >= expected["H"] - 1e-9
                total += 1
        permutation_gap = max(permutation_gap, abs(extreme / total - expected["p"]))

    known = kruskal_wallis({"a": [1, 2, 3], "b": [4, 5, 6], "c": [7, 8, 9]})       # H = 7.2 without ties
    worst_h = max(worst_h, abs(known["H"] - 7.2), abs(known["p"] - math.exp(-3.6)))
    xs = (0.3, 2.0, 9.5, 30.0)
    worst_chi2 = max([abs(chi2_sf(x, 1) - math.erfc(math.sqrt(x / 2.0))) for x in xs]
                     + [abs(chi2_sf(x, 2) - math.exp(-x / 2.0)) for x in xs]
                     + [abs(chi2_sf(x, 4) - math.exp(-x / 2.0) * (1.0 + x / 2.0)) for x in xs])
    return {
        "passed": worst_u < 1e-12 and worst_h < 1e-9 and worst_chi2 < 1e-10,
        "mann_whitney_exact_vs_enumeration_max_abs_p_difference": worst_u,
        "kruskal_h_vs_separate_formula_max_abs_difference": worst_h,
        "chi_square_sf_vs_closed_forms_df_1_2_4_max_abs_difference": worst_chi2,
        "kruskal_permutation_p_vs_chi_square_p_max_abs_difference_on_small_tied_samples": round(permutation_gap, 4),
    }


# ---------------------------------------------------------------------------
# reading the pilot tables
# ---------------------------------------------------------------------------
def read_csv(path: Path) -> list:
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def describe(values: list) -> dict:
    ordered = sorted(values)
    if not ordered:
        return {"n": 0}
    return {"n": len(ordered), "min": ordered[0], "p05": quantile(ordered, 0.05),
            "p25": quantile(ordered, 0.25), "median": statistics.median(ordered), "mean": statistics.fmean(ordered),
            "p75": quantile(ordered, 0.75), "p95": quantile(ordered, 0.95), "max": ordered[-1]}


def quantile(ordered: list, fraction: float) -> float:
    position = fraction * (len(ordered) - 1)
    low = int(math.floor(position))
    return ordered[low] + (ordered[min(low + 1, len(ordered) - 1)] - ordered[low]) * (position - low)


def cultivar_group(cultivar: str) -> str:
    return cultivar if cultivar in NAMED_CULTIVARS else OTHER_GROUP


def load_samples() -> dict:
    """The 260 samples joined with the curated table and the manifest."""
    fingerprints = read_csv(INPUTS["fingerprints"])
    canonical = {}
    for row in read_csv(INPUTS["canonical"]):
        canonical.setdefault(row["gsm"], row)
    runs = defaultdict(list)
    for row in read_csv(INPUTS["manifest"]):
        runs[row["gsm"]].append(row)
    samples = []
    for row in fingerprints:
        curated, own = canonical[row["gsm"]], runs[row["gsm"]]
        samples.append({
            "gsm": row["gsm"], "gse": curated["gse"], "cultivar": curated["canonical_cultivar"],
            "group": cultivar_group(curated["canonical_cultivar"]), "organism": curated["organism"],
            "platform": own[0]["platform"], "instrument": own[0]["instrument_model"],
            "protocol": row["inferred_protocol_task1"], "layout": row["actual_layout"],
            "lib_type": row["salmon_lib_type"].strip("'[]"),
            "mapped": float(row["salmon_percent_mapped"]), "chloroplast": float(row["chloroplast_read_frac"]),
            "rrna": float(row["rrna_read_frac"]), "wall": float(row["wall_seconds"]),
            "reads": int(row["fastp_after_reads"]),
            "read_length": sum(int(run["base_count"] or 0) for run in own)
            / max(1, sum(int(run["read_count"] or 0) for run in own)),
            "geo_libprep": curated["libprep"],
        })
    return {"samples": samples, "manifest": runs, "fingerprints": fingerprints}


# ---------------------------------------------------------------------------
# 1. completion
# ---------------------------------------------------------------------------
def audit_completion(data: dict) -> dict:
    manifest = data["manifest"]
    missing = [line.strip() for line in INPUTS["missing"].read_text(encoding="utf-8").splitlines() if line.strip()]
    present = {sample["gsm"] for sample in data["samples"]}
    queued = {gsm for gsm, runs in manifest.items() if all(run["run_accession"] for run in runs)}
    unresolved = {gsm: runs[0]["gse"] for gsm, runs in manifest.items() if gsm not in queued}
    earlier = {row["gsm"]: row for row in read_csv(EVIDENCE)} if EVIDENCE.is_file() else {}
    curated = {row["gsm"]: row for row in read_csv(INPUTS["canonical"])}
    table = []
    for gsm in missing:
        runs = manifest.get(gsm, [])
        read_count = sum(int(run["read_count"] or 0) for run in runs)
        base_count = sum(int(run["base_count"] or 0) for run in runs)
        length = base_count / read_count if read_count else None
        sample = curated.get(gsm, {})
        measured_studies = {earlier[other]["study"] for other in earlier if float(earlier[other]["salmon_percent_mapped"])
                            < 10.0} if "salmon_percent_mapped" in next(iter(earlier.values()), {}) else set()
        if gsm in earlier:
            note = (f"quantified at {float(earlier[gsm]['salmon_percent_mapped']):.4f}% mapping in the T09 real run "
                    f"({EVIDENCE.name}), below the 10% gate")
            evidence = "measured"
        elif length is not None and length < SALMON_KMER:
            note = f"reads of {length:.0f} bp are shorter than salmon's {SALMON_KMER}-bp k-mer, so they cannot map"
            evidence = "inferred from the manifest read length"
        elif runs and runs[0]["gse"] in measured_studies:
            note = (f"same study and platform as samples that mapped at about 0.003% in the T09 real run "
                    f"({EVIDENCE.name})")
            evidence = "same study as a measured failure"
        else:
            note = "no reason recorded in the repository"
            evidence = "unknown"
        table.append({
            "gsm": gsm, "gse": runs[0]["gse"] if runs else "", "title": sample.get("title", ""),
            "cultivar": sample.get("canonical_cultivar", ""), "platform": runs[0]["platform"] if runs else "",
            "instrument": runs[0]["instrument_model"] if runs else "",
            "layout": runs[0]["library_layout"] if runs else "", "runs": [run["run_accession"] for run in runs],
            "read_count": read_count, "fastq_gb": round(sum(float(run["fastq_gb"] or 0) for run in runs), 3),
            "read_length_bp": round(length, 1) if length else None, "evidence": evidence, "note": note,
        })
    studies = defaultdict(lambda: [0, 0])
    for gsm in queued:
        studies[manifest[gsm][0]["gse"]][0] += 1
        studies[manifest[gsm][0]["gse"]][1] += gsm in present
    return {
        "manifest_gsms": len(manifest), "queued_gsms": len(queued), "pass_gsms": len(present),
        "missing_gsms": len(missing), "completion_rate": round(len(present) / len(queued), 4),
        "all_pass_rows_are_in_the_queued_set": present <= queued,
        "queued_equals_pass_plus_missing": queued == present | set(missing),
        "qc_status_counts": dict(Counter(row["qc_status"] for row in data["fingerprints"])),
        "how_a_sample_becomes_missing": "a queued GSM without a .DONE marker: the worker stopped before writing "
                                        "results, or the QC gate failed (salmon_percent_mapped below 10%, exit 3 "
                                        "before the marker is written); per-sample logs stay on the instance",
        "unresolved_gsms_without_run_accession": dict(sorted(Counter(unresolved.values()).items())),
        "missing_by_study": {gse: {"queued": queued_n, "pass": pass_n, "missing": queued_n - pass_n}
                             for gse, (queued_n, pass_n) in sorted(studies.items()) if pass_n < queued_n},
        "missing_by_platform": dict(Counter(row["platform"] for row in table)),
        "missing_by_cultivar": dict(Counter(row["cultivar"] or "(not assigned)" for row in table)),
        "missing_by_evidence": dict(Counter(row["evidence"] for row in table)),
        "missing_samples": table,
    }


# ---------------------------------------------------------------------------
# 2. library protocol
# ---------------------------------------------------------------------------
def largest_ratio_gap(values: list) -> dict:
    """The widest gap between neighbouring values on a logarithmic scale."""
    ordered = sorted(value for value in values if value > 0)
    index = max(range(len(ordered) - 1), key=lambda i: ordered[i + 1] / ordered[i])
    return {"below": ordered[index], "above": ordered[index + 1],
            "ratio": round(ordered[index + 1] / ordered[index], 2)}


def ashman_d(first: list, second: list) -> float:
    """Separation of two groups; above 2 they hardly overlap."""
    means = [statistics.fmean(group) for group in (first, second)]
    variances = [statistics.pvariance(group) for group in (first, second)]
    return math.sqrt(2.0) * abs(means[0] - means[1]) / math.sqrt(sum(variances))


def bimodality_coefficient(values: list) -> float:
    """Sarle's coefficient; a uniform distribution gives 0.555, two modes give more."""
    n, mean = len(values), statistics.fmean(values)
    m2 = sum((value - mean) ** 2 for value in values) / n
    skew = sum((value - mean) ** 3 for value in values) / n / m2 ** 1.5
    kurtosis = sum((value - mean) ** 4 for value in values) / n / m2 ** 2 - 3.0
    return (skew ** 2 + 1.0) / (kurtosis + 3.0 * (n - 1.0) ** 2 / ((n - 2.0) * (n - 3.0)))


def histogram(values: list, bins: int = 24) -> list:
    low, high = math.log10(min(values)), math.log10(max(values))
    width = (high - low) / bins
    counts = [0] * bins
    for value in values:
        counts[min(bins - 1, int((math.log10(value) - low) / width))] += 1
    return {"log10_min": low, "log10_bin_width": width, "counts": counts}


def audit_protocol(samples: list) -> dict:
    poly = [s for s in samples if s["protocol"] == POLYA]
    rrna = [s for s in samples if s["protocol"] == RRNA]
    threshold = 0.05
    rule = all((s["protocol"] == RRNA) == (s["chloroplast"] >= threshold or s["rrna"] >= threshold)
               for s in samples)
    fractions = {}
    for name, key in (("chloroplast_read_frac", "chloroplast"), ("rrna_read_frac", "rrna")):
        a = [math.log10(s[key]) for s in poly]
        b = [math.log10(s[key]) for s in rrna]
        near = sum(1 for s in samples if threshold / 1.6 <= s[key] <= threshold * 1.6)
        fractions[name] = {
            "all": describe([s[key] for s in samples]), POLYA: describe([s[key] for s in poly]),
            RRNA: describe([s[key] for s in rrna]),
            "largest_gap_between_sorted_values": largest_ratio_gap([s[key] for s in samples]),
            "samples_within_a_factor_of_1.6_of_the_5_percent_threshold": near,
            "ashman_d_between_the_two_labels_log10": round(ashman_d(a, b), 2),
            "bimodality_coefficient_log10": round(bimodality_coefficient([math.log10(s[key]) for s in samples]), 3),
            "bimodality_coefficient_log10_polyA_only": round(bimodality_coefficient(a), 3),
            "log10_histogram": histogram([s[key] for s in samples]),
        }
    stated = Counter()
    for sample in samples:
        try:
            flags = json.loads(sample["geo_libprep"] or "{}")
        except ValueError:
            flags = {}
        if flags.get("polya") and not flags.get("rrna_depleted"):
            stated[(("GEO: poly(A)", sample["protocol"]))] += 1
        elif flags.get("rrna_depleted") and not flags.get("polya"):
            stated[(("GEO: rRNA-depleted", sample["protocol"]))] += 1
        else:
            stated[(("GEO: not stated", sample["protocol"]))] += 1
    return {
        "counts": {POLYA: len(poly), RRNA: len(rrna)},
        "rule": "rRNA_depleted_likely when chloroplast_read_frac >= 0.05 or rrna_read_frac >= 0.05, else polyA_likely",
        "labels_follow_the_rule": rule,
        "driving_component_of_rrna_depleted_labels": dict(Counter(
            "both" if s["chloroplast"] >= threshold and s["rrna"] >= threshold
            else "chloroplast" if s["chloroplast"] >= threshold else "rRNA" for s in rrna)),
        "fractions": fractions,
        "library_types_reported_by_salmon": {
            POLYA: dict(Counter(s["lib_type"] for s in poly)), RRNA: dict(Counter(s["lib_type"] for s in rrna))},
        "layout": {POLYA: dict(Counter(s["layout"] for s in poly)), RRNA: dict(Counter(s["layout"] for s in rrna))},
        "geo_libprep_against_inferred_label": {f"{a} / {b}": count for (a, b), count in sorted(stated.items())},
        "median_percent_mapped": {POLYA: statistics.median(s["mapped"] for s in poly),
                                  RRNA: statistics.median(s["mapped"] for s in rrna)},
        "note": "the label is computed from the two fractions, so agreement with the rule is by construction; "
                "bimodality is what says whether the 5% cut falls between two groups",
    }


# ---------------------------------------------------------------------------
# 3. reference bias
# ---------------------------------------------------------------------------
def group_summary(samples: list) -> dict:
    out = {}
    for name in NAMED_CULTIVARS + (OTHER_GROUP,):
        members = [s for s in samples if s["group"] == name]
        if not members:
            out[name] = {"n": 0}
            continue
        out[name] = {
            "n": len(members), "n_studies": len({s["gse"] for s in members}),
            "studies": dict(sorted(Counter(s["gse"] for s in members).items())),
            "organisms": dict(Counter(s["organism"] for s in members)),
            "cultivars": dict(Counter(s["cultivar"] or "(not assigned)" for s in members).most_common()),
            "percent_mapped": describe([s["mapped"] for s in members]),
        }
    return out


def pairwise(groups: dict, reference: str) -> list:
    rows = []
    for name, values in groups.items():
        if name != reference and values and groups.get(reference):
            rows.append({"comparison": f"{name} vs {reference}", "reference": reference,
                         "median_reference": statistics.median(groups[reference]),
                         **mann_whitney(values, groups[reference])})
    return rows


def audit_reference_bias(samples: list) -> dict:
    groups = {name: [s["mapped"] for s in samples if s["group"] == name]
              for name in NAMED_CULTIVARS + (OTHER_GROUP,)}
    tests = pairwise(groups, "Heinz 1706") + pairwise(groups, "M82")
    for row, adjusted in zip(tests, holm([row["p"] for row in tests])):
        row["p_holm"] = adjusted

    within = {}
    for protocol in (POLYA, RRNA):
        subset = [s for s in samples if s["protocol"] == protocol]
        stratum = {name: [s["mapped"] for s in subset if s["group"] == name]
                   for name in NAMED_CULTIVARS + (OTHER_GROUP,)}
        tests_ = pairwise(stratum, "Heinz 1706") + pairwise(stratum, "M82")
        for row, adjusted in zip(tests_, holm([row["p"] for row in tests_])):
            row["p_holm"] = adjusted
        within[protocol] = {
            "n": len(subset), "medians": {name: statistics.median(values) for name, values in stratum.items() if values},
            "n_by_group": {name: len(values) for name, values in stratum.items() if values},
            "kruskal_wallis": kruskal_wallis(stratum), "pairwise": tests_,
        }

    # rank every sample inside its protocol x layout stratum, so that the largest batch
    # effects drop out before cultivars are compared
    strata = defaultdict(list)
    for sample in samples:
        strata[(sample["protocol"], sample["layout"])].append(sample)
    percentile = {}
    for members in strata.values():
        rank = midranks([member["mapped"] for member in members])
        for member, value in zip(members, rank):
            percentile[member["gsm"]] = (value - 0.5) / len(members)
    shared = {stratum: members for stratum, members in strata.items()
              if len({member["group"] for member in members}) > 1}
    within_rank = {name: [percentile[member["gsm"]] for members in shared.values() for member in members
                          if member["group"] == name] for name in groups}
    within_rank = {name: values for name, values in within_rank.items() if values}

    by_study = defaultdict(lambda: defaultdict(list))
    for sample in samples:
        if sample["cultivar"] in NAMED_CULTIVARS:
            by_study[sample["gse"]][sample["cultivar"]].append(sample)
    contrasts = []
    for gse, cultivars in sorted(by_study.items()):
        if len(cultivars) < 2:
            continue
        names = sorted(cultivars)
        for first, second in itertools.combinations(names, 2):
            a, b = cultivars[first], cultivars[second]
            if len(a) < 3 or len(b) < 3:
                continue
            contrasts.append({
                "gse": gse, "comparison": f"{first} vs {second}", "n1": len(a), "n2": len(b),
                "protocols": sorted({member["protocol"] for member in a + b}),
                "layouts": sorted({member["layout"] for member in a + b}),
                "platforms": sorted({member["platform"] for member in a + b}),
                "median_first": statistics.median(member["mapped"] for member in a),
                "median_second": statistics.median(member["mapped"] for member in b),
                **mann_whitney([member["mapped"] for member in a], [member["mapped"] for member in b]),
            })
    medians = {name: statistics.median(values) for name, values in groups.items() if values}
    cells = {}
    for name in groups:
        of_group = [member for member in samples if member["group"] == name]
        for protocol in sorted({member["protocol"] for member in of_group}):
            for layout in sorted({member["layout"] for member in of_group if member["protocol"] == protocol}):
                values = [member["mapped"] for member in of_group
                          if member["protocol"] == protocol and member["layout"] == layout]
                cells.setdefault(name, {})[f"{protocol} {layout}"] = {
                    "n": len(values), "median": statistics.median(values)}
    heinz = groups["Heinz 1706"]
    return {
        "response": "salmon_percent_mapped against the ITAG4.0 (Heinz 1706) CDS index, 260 PASS samples",
        "groups": group_summary(samples),
        "kruskal_wallis": kruskal_wallis(groups),
        "pairwise": tests,
        "medians": medians,
        "rank_of_heinz_1706_median": sorted(medians, key=medians.get, reverse=True).index("Heinz 1706") + 1,
        "samples_above_every_heinz_1706_sample": sum(1 for s in samples if s["group"] != "Heinz 1706"
                                                     and s["mapped"] > max(heinz)),
        "within_protocol": within,
        "rank_inside_protocol_x_layout_strata": {
            "strata": {" x ".join(stratum): len(members) for stratum, members in sorted(shared.items())},
            "mean_percentile_by_group": {name: round(statistics.fmean(values), 3)
                                         for name, values in sorted(within_rank.items(), key=lambda item: -statistics.fmean(item[1]))},
            "kruskal_wallis": kruskal_wallis(within_rank),
        },
        "within_study_contrasts": contrasts,
        "medians_by_group_protocol_layout": cells,
        "confounding": {
            "n_studies": len({s["gse"] for s in samples}),
            "studies_with_more_than_one_named_cultivar": sorted(
                gse for gse, cultivars in by_study.items() if len(cultivars) > 1),
            "wild_species_samples": sum(1 for s in samples if s["organism"] != "Solanum lycopersicum"),
        },
        "reading": [
            "Heinz 1706 has 4 samples from a single study, so its comparison carries little power either way.",
            "Cultivar and study almost coincide: a mapping-rate difference between cultivars is a "
            "difference between studies unless a study compares cultivars itself.",
            "Mapping rate also depends on protocol, platform and read length; see within_protocol and "
            "rank_inside_protocol_x_layout_strata.",
        ],
    }


# ---------------------------------------------------------------------------
# 4. scaling
# ---------------------------------------------------------------------------
def audit_scaling(samples: list) -> dict:
    batch = INPUTS["batch_script"].read_text(encoding="utf-8")
    quote = INPUTS["budget_quote"].read_text(encoding="utf-8")
    jobs = int(re.search(r"^JOBS=(\d+)$", batch, re.M).group(1))
    big_jobs = int(re.search(r"^JOBS_BIG=(\d+)$", batch, re.M).group(1))
    threads = int(re.search(r"WORKER_THREADS=(\d+)", batch).group(1))
    big_gb = float(re.search(r"^BIG_GB=([\d.]+)$", batch, re.M).group(1))
    prices = re.search(r"Spot `c6i\.8xlarge`\D+?([\d.]+)/hr\D+On-Demand\D+?([\d.]+)/hr", quote)
    spot, on_demand = float(prices.group(1)), float(prices.group(2))
    instance = re.search(r"(c6i\.\d+xlarge)", batch).group(1)
    wall = [s["wall"] for s in samples]
    scenarios = {"mean": statistics.fmean(wall), "median": statistics.median(wall), "p95": quantile(sorted(wall), 0.95)}
    projections = []
    for target in SAMPLE_TARGETS:
        for name, seconds in scenarios.items():
            worker_hours = target * seconds / 3600.0
            instance_hours = worker_hours / jobs
            projections.append({
                "samples": target, "per_sample_seconds": name, "per_sample_seconds_value": round(seconds, 1),
                "worker_hours": round(worker_hours, 1),
                "instance_hours": round(instance_hours, 1),
                "vcpu_hours": round(worker_hours * threads, 1),
                "spot_usd": round(instance_hours * spot, 2), "on_demand_usd": round(instance_hours * on_demand, 2),
            })
    eligible = [row for row in read_csv(INPUTS["canonical"]) if row["qc_status"] != "EXCLUDE"]
    return {
        "wall_seconds": {
            "all": describe(wall), "sum_hours": round(sum(wall) / 3600.0, 2),
            "by_layout": {layout: describe([s["wall"] for s in samples if s["layout"] == layout])
                          for layout in sorted({s["layout"] for s in samples})},
            "by_platform": {platform: describe([s["wall"] for s in samples if s["platform"] == platform])
                            for platform in sorted({s["platform"] for s in samples})},
        },
        "configuration": {
            "instance": instance, "parallel_workers": jobs, "parallel_workers_for_big_samples": big_jobs,
            "big_sample_threshold_gb": big_gb, "threads_per_worker": threads,
            "spot_usd_per_instance_hour": spot, "on_demand_usd_per_instance_hour": on_demand,
            "source": "scripts/cloud/02_run_pilot_batch.sh and reports/T04_aws_us_east_1_budget_quote.md",
        },
        "projections": projections,
        "target_3206": {
            "definition": "rows of data/canonical/tomato_samples_clean.csv whose qc_status is not EXCLUDE "
                          "(PASS or WARN)",
            "rows": len(eligible), "unique_gsms": len({row["gsm"] for row in eligible}),
            "by_qc_status": dict(Counter(row["qc_status"] for row in eligible)),
        },
        "assumptions": [
            "wall_seconds scales linearly with the number of samples and the pilot's platform mix is representative",
            f"instance_hours = worker_hours / {jobs}: the regular-sample concurrency of the pilot on one "
            f"{instance}; samples above {big_gb} GB ran with {big_jobs} workers",
            "storage, data transfer and the reference setup are not included",
        ],
    }


def audit() -> dict:
    data = load_samples()
    return {
        "inputs": {name: {"path": path.relative_to(REPO_ROOT).as_posix(), "sha256": sha256(path)}
                   for name, path in INPUTS.items()},
        "completion": audit_completion(data),
        "protocol": audit_protocol(data["samples"]),
        "reference_bias": audit_reference_bias(data["samples"]),
        "scaling": audit_scaling(data["samples"]),
        "self_check": self_check(),
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Audit the 260-sample AWS pilot (T16).")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args(argv)
    result = audit()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    print(f"self-check {'passed' if result['self_check']['passed'] else 'FAILED'}; "
          f"{args.out.relative_to(REPO_ROOT).as_posix() if args.out.is_relative_to(REPO_ROOT) else args.out}")
    return 0 if result["self_check"]["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
