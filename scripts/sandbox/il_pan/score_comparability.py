#!/usr/bin/env python3
"""Three-axis comparability scorer and dual-output module for T26a.

The module is a pure, deterministic feature -> score transform for
``BENCHMARK_PROTOCOL.md`` v1.3-final §3 and §6.  It consumes per-gene/per-sample
feature rows and emits:

* ``comparability_full_scores.tsv`` — every input row with
  ``homology_class``, ``measurement_quality``, ``comparison_action``,
  ``reason_tags``, ``q_direct``, ``q_group`` and ``prediction_scope``;
* ``comparable_direct_genes.tsv`` — only ``comparison_action == DIRECT`` rows;
* ``flagged_for_targeted_study.tsv`` — all ``GROUP_ONLY`` / ``PRESENCE_ONLY`` /
  ``ABSTAIN`` rows, preserving reason tags and biological/structural flags.

The full-score table also carries ``sample_id, gene_id, q_direct`` exactly as
required by ``evaluate_comparability_benchmark.py --q-direct``.  It never reads
truth abundances, error labels, or held-out data: all inputs are allowed
protocol features (orthology/paralogy multiplicity, CDS lengths/identity,
paralog identity/k-mer overlap, NumReads/TPM, InfRV, genotype state/posterior).

Input schema
------------
``--observations`` (required) is a TSV/CSV with one row per
``(sample_id, gene_id)``.  Required canonical columns are ``sample_id``,
``gene_id`` and ``NumReads``; the typical observation file from
``extract_salmon_infrv.py`` supplies ``TPM``, ``InfRV_mean``, ``InfRV_var`` and
``InfRV`` (either ``InfRV`` or mean/var is accepted).

Structural features can be in the same file or in an optional ``--features``
table joined on ``gene_id`` (and additionally on ``sample_id`` when that column
is present in the feature table).  Feature columns and accepted aliases include:

* homology: ``homology_class`` (or ``kind`` = shared/pav_a/pav_b/linked_b),
  ``a_multiplicity`` / ``b_multiplicity``, ``paralog_multiplicity``, ``is_pav``,
  ``homology_tier`` / ``tier``;
* lengths: ``cds_length_a_bp`` / ``cds_length_b_bp`` (aliases
  ``cds_len_a``, ``cds_len_b``) or direct
  ``cds_len_ratio_b_over_a`` / ``log2_cds_length_ratio``;
* sequence: ``parent_sequence_identity`` (alias ``sequence_identity``),
  ``cross_chromosome`` (or ``same_chromosome``);
* paralog competition: ``paralog_max_identity``, ``paralog_max_kmer_overlap``,
  ``high_identity_competitors``;
* coverage: ``coverage_depth`` (defaults to ``NumReads``);
* genotype: ``genotype_state`` (AA/BB/AB/A-/-B/--) and
  ``genotype_posterior`` / ``genotype_confidence``;
* explicit flags: ``annotation_asymmetry``, ``reference_bias``,
  ``transcript_structure_difference`` / ``transcript_structure_risk``.

All numeric weights, scales, and decision thresholds are read from the JSON
config (by default ``configs/default_comparability_weights.json``).  No weight
or threshold is embedded in the scoring code.  The config is validated on every
load; changing only a JSON value changes the score deterministically.

Continuous scores
-----------------
For each score family (``q_direct`` and ``q_group``), six components in [0,1]
are computed (higher = more reliable): ``inference`` from InfRV,
``coverage`` from read depth, ``annotation`` from |log2(len_b/len_a)|,
``paralog`` from identity/k-mer/competitor multiplicity, ``divergence`` from
parent sequence identity and cross-chromosome status, and ``genotype`` from
the sample-specific genotype posterior.  The configured formula is::

    q = clip(sum(weight_i * component_i) - sum(penalty_i * (1 - component_i)), 0, 1)

``q_direct`` applies the individual-gene weights/penalties (strongly penalizing
annotation asymmetry and paralog competition), while ``q_group`` applies the
separate orthogroup-sum weights/penalties for ``GROUP_ONLY`` multi-copy
families.  Scores are continuous in [0,1] for every row; interpretation is
gated by the orthogonal ``comparison_action`` / ``prediction_scope`` columns.
``q_group`` is applicable only when ``comparison_action == GROUP_ONLY``; it is
never conflated with ``q_direct``.  Downstream evaluation should use
``prediction_scope == DIRECT`` rows (or the exported direct table) for
individual-gene q_direct metrics and must use the separate group path for
``GROUP_ONLY``.

The classifier is intentionally deterministic and side-effect free except for
the three requested output files and an optional reproducibility metadata JSON
inside ``--out-dir``.  It does not import simulator code, access held-out
FASTQ/data, or inspect truth/error labels.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_CONFIG_PATH = SCRIPT_DIR / "configs" / "default_comparability_weights.json"

HOMOLOGY_CLASSES = ("ONE_TO_ONE", "ONE_TO_MANY", "MANY_TO_MANY", "PAV", "UNRESOLVED")
QUALITY_CLASSES = ("HIGH", "MODERATE", "LOW", "UNRESOLVED")
ACTIONS = ("DIRECT", "GROUP_ONLY", "PRESENCE_ONLY", "ABSTAIN")
COMPONENTS = ("inference", "coverage", "annotation", "paralog", "divergence", "genotype")
REASON_ORDER = (
    "ANNOTATION_ASYMMETRY",
    "PARALOG_AMBIGUITY",
    "REFERENCE_BIAS",
    "INSUFFICIENT_COVERAGE",
    "GENOTYPE_UNCERTAIN",
    "TRANSCRIPT_STRUCTURE_DIFFERENCE",
    "HIGH_INFERENTIAL_UNCERTAINTY",
)
VALID_GENOTYPE_STATES = {"AA", "AB", "BB", "A-", "-B", "--"}
FORBIDDEN_TRUTH_COLUMNS = frozenset({
    "e_count", "loss", "loss_cat_2x", "error", "abs_log2fc",
    "is_true_deg", "mismatch_stratum", "stratum",
    "loss_cat_4x", "loss_cat_1_5x", "loss_abs", "loss_sq", "is_true_zero",
})
PROBABILITY_TOLERANCE = 1.0005

FULL_COLUMNS = (
    "sample_id", "gene_id", "orthogroup_id", "homology_class",
    "measurement_quality", "comparison_action", "q_direct", "q_group",
    "prediction_scope", "reason_tags", "availability_status", "genotype_state",
    "genotype_posterior", "dist_to_breakpoint_bp", "expr_counts",
    "expr_full_cpm", "expr_tpm", "in_independent_study_table",
)
DIAGNOSTIC_COLUMNS = (
    "homology_source", "infrv_value", "coverage_depth_value",
    "annotation_asymmetry_log2", "paralog_competition_risk",
    "genotype_confidence_value", "component_inference", "component_coverage",
    "component_annotation", "component_paralog", "component_divergence",
    "component_genotype", "coverage_status",
)


class ScorerError(ValueError):
    """Raised for malformed feature rows or an invalid external config."""


# ---------------------------------------------------------------------------
# external config
# ---------------------------------------------------------------------------
def validate_config(config: dict) -> dict:
    """Validate and return a normalized copy of an external weights config."""
    if not isinstance(config, dict):
        raise ScorerError("config must be a JSON object")
    required = ("weights", "penalties", "scales", "thresholds")
    missing = [key for key in required if key not in config]
    if missing:
        raise ScorerError(f"config is missing required sections: {missing}")
    cfg = copy.deepcopy(config)
    for score in ("q_direct", "q_group"):
        for section in ("weights", "penalties"):
            part = cfg[section].get(score)
            if not isinstance(part, dict):
                raise ScorerError(f"config section {section}.{score} is missing")
            for comp in COMPONENTS:
                if comp not in part:
                    raise ScorerError(f"config missing {section}.{score}.{comp}")
                try:
                    value = float(part[comp])
                except (TypeError, ValueError):
                    raise ScorerError(f"{section}.{score}.{comp} must be numeric") from None
                if not math.isfinite(value) or value < 0:
                    raise ScorerError(f"{section}.{score}.{comp} must be finite and >= 0")
                part[comp] = value
    if not cfg["thresholds"]:
        raise ScorerError("config thresholds must not be empty")
    for key, value in cfg["scales"].items():
        try:
            number = float(value)
        except (TypeError, ValueError):
            raise ScorerError(f"scale {key} must be numeric") from None
        if not math.isfinite(number):
            raise ScorerError(f"scale {key} must be finite")
        cfg["scales"][key] = number
    for key, value in cfg["thresholds"].items():
        try:
            number = float(value)
        except (TypeError, ValueError):
            raise ScorerError(f"threshold {key} must be numeric") from None
        if not math.isfinite(number):
            raise ScorerError(f"threshold {key} must be finite")
        cfg["thresholds"][key] = number
    required_scales = ("infrv_scale", "depth_reference_reads", "length_asymmetry_scale",
                       "parent_divergence_scale", "cross_chromosome_penalty",
                       "paralog_identity_weight", "paralog_kmer_weight",
                       "paralog_count_weight", "paralog_count_scale",
                       "default_parent_identity", "default_genotype_confidence",
                       "unknown_genotype_confidence", "missing_component", "min_positive")
    missing_scales = [key for key in required_scales if key not in cfg["scales"]]
    if missing_scales:
        raise ScorerError(f"config scales missing: {missing_scales}")
    for key in ("infrv_scale", "depth_reference_reads", "length_asymmetry_scale",
                "parent_divergence_scale", "paralog_count_scale", "min_positive"):
        if cfg["scales"][key] <= 0:
            raise ScorerError(f"scale {key} must be > 0")
    cp = cfg["scales"]["cross_chromosome_penalty"]
    if not 0.0 <= cp <= 1.0:
        raise ScorerError("scale cross_chromosome_penalty must be in [0,1]")
    required_thresholds = ("annotation_asymmetry_log2", "paralog_ambiguity_risk",
                           "group_trigger_paralog_risk", "reference_bias_divergence",
                           "insufficient_coverage_reads", "genotype_min_confidence",
                           "quality_high_min", "quality_moderate_min",
                           "direct_min_quality", "group_only_min_quality",
                           "presence_only_min_quality", "transcript_structure_risk",
                           "transcript_structure_asymmetry_multiplier")
    missing_thresholds = [key for key in required_thresholds if key not in cfg["thresholds"]]
    if missing_thresholds:
        raise ScorerError(f"config thresholds missing: {missing_thresholds}")
    if cfg["thresholds"].get("extreme_infrv_threshold", None) is None:
        raise ScorerError("config thresholds missing: extreme_infrv_threshold")
    if float(cfg["thresholds"]["extreme_infrv_threshold"]) <= 0:
        raise ScorerError("threshold extreme_infrv_threshold must be > 0")
    return cfg


def load_config(path: str | Path | None = None) -> dict:
    """Load and validate an external weights/threshold JSON config."""
    config_path = Path(path) if path is not None else DEFAULT_CONFIG_PATH
    with open(config_path, encoding="utf-8") as handle:
        config = json.load(handle)
    return validate_config(config)


def _as_config(config: str | Path | dict | None) -> dict:
    if config is None:
        return load_config()
    if isinstance(config, (str, Path)):
        return load_config(config)
    return validate_config(config)


# ---------------------------------------------------------------------------
# tolerant column aliases / numeric helpers
# ---------------------------------------------------------------------------
def _lookup(df: pd.DataFrame, names: tuple[str, ...]):
    """Find the first existing column by exact or case-insensitive name."""
    lower = {str(column).lower(): column for column in df.columns}
    for name in names:
        if name in df.columns:
            return df[name]
        if name.lower() in lower:
            return df[lower[name.lower()]]
    return None


def _numeric(values) -> pd.Series:
    return pd.to_numeric(values, errors="coerce")


def _column_series(df: pd.DataFrame, names: tuple[str, ...]) -> pd.Series:
    """Existing alias as a Series, or an all-NaN Series aligned to ``df``."""
    col = _lookup(df, names)
    if col is None:
        return pd.Series([np.nan] * len(df), index=df.index, dtype=float)
    return col


def _truthy(values) -> pd.Series:
    if isinstance(values, pd.Series):
        def one(x):
            if isinstance(x, (bool, np.bool_)):
                return bool(x)
            if x is None:
                return False
            try:
                if pd.isna(x):
                    return False
            except (TypeError, ValueError):
                pass
            text = str(x).strip().lower()
            if text in {"1", "true", "yes", "y", "t"}:
                return True
            if text in {"0", "false", "no", "n", "f", "", "nan", "none", "<na>"}:
                return False
            try:
                number = float(text)
                if math.isfinite(number):
                    return number != 0.0
            except (TypeError, ValueError):
                pass
            return False
        return values.map(one).astype(bool)
    return pd.Series([False] * len(values), index=getattr(values, "index", None))


def _clean_text(values) -> pd.Series:
    """Missing-value-safe scalar/Series to stripped text (pandas 3.x safe)."""
    if isinstance(values, pd.Series):
        def one(x):
            if x is None:
                return ""
            try:
                if pd.isna(x):
                    return ""
            except (TypeError, ValueError):
                pass
            text = str(x).strip()
            return "" if text.lower() in {"nan", "none", "<na>"} else text
        return values.map(one)
    return pd.Series([values]).map(lambda x: "" if x is None or str(x).strip().lower() in {"nan", "none", "<na>"} else str(x).strip())


def _reject_truth_columns(df: pd.DataFrame, table_name: str) -> None:
    hits = sorted({str(c) for c in df.columns
                   if str(c).strip().lower() in FORBIDDEN_TRUTH_COLUMNS})
    if hits:
        raise ScorerError(
            f"{table_name} contains forbidden ground-truth/error columns {hits}; "
            "score_comparability.py accepts only allowed protocol features")


def _probability(values, *, percent_scale: bool = False,
                 column_name: str = "probability") -> pd.Series:
    """Strict per-value [0, 1] validation; never batch-rescale across rows.

    Values slightly above 1 (<= 1.0005 float tolerance) are clamped to 1.0
    individually.  Percentage-scale inputs (e.g. 95) fail fast unless the
    caller explicitly opts in with ``percent_scale=True`` (``--percent-scale``),
    in which case values > 1 are divided by 100 individually before validation.
    """
    series = _numeric(values)
    if percent_scale:
        series = series.where(series <= 1.0, series / 100.0)
    finite = series.dropna()
    if len(finite):
        bad = finite[(finite < 0.0) | (finite > PROBABILITY_TOLERANCE)]
        if len(bad):
            example = float(bad.iloc[0])
            hint = ("" if percent_scale else
                    "; percentage-scale values are rejected unless --percent-scale is passed explicitly")
            raise ScorerError(
                f"{column_name}: values must be in [0,1] (tolerance {PROBABILITY_TOLERANCE}); "
                f"got {example}{hint}")
        series = series.where(~((series > 1.0) & (series <= PROBABILITY_TOLERANCE)), 1.0)
    return series.clip(0.0, 1.0)


def _read_table(path: str | Path) -> pd.DataFrame:
    p = Path(path)
    if not p.is_file():
        raise ScorerError(f"input table not found: {p}")
    name = p.name.lower()
    sep = "\t" if (name.endswith(".tsv") or name.endswith(".tsv.gz")
                   or name.endswith(".txt") or name.endswith(".txt.gz")) else ","
    table = pd.read_csv(p, sep=sep)
    _reject_truth_columns(table, p.name)
    return table


# ---------------------------------------------------------------------------
# feature preparation and scoring
# ---------------------------------------------------------------------------
def _get(df: pd.DataFrame, aliases: tuple[str, ...], default=None) -> pd.Series:
    col = _lookup(df, aliases)
    if col is None:
        if default is None:
            return pd.Series([np.nan] * len(df), index=df.index)
        return pd.Series([default] * len(df), index=df.index)
    return col


def _homology_from_value(value: str) -> str:
    text = str(value or "").strip().upper().replace("-", "_").replace(" ", "_")
    mapping = {
        "SHARED": "ONE_TO_ONE", "ONE_TO_ONE": "ONE_TO_ONE", "ORTHO_1TO1": "ONE_TO_ONE",
        "ONE_TO_MANY": "ONE_TO_MANY", "HOMOLOG_LINKED": "ONE_TO_MANY",
        "LINKED_B": "ONE_TO_MANY", "MANY_TO_MANY": "MANY_TO_MANY",
        "PAV": "PAV", "PAV_A": "PAV", "PAV_B": "PAV", "TRUE_PAV": "PAV",
        "UNRESOLVED": "UNRESOLVED",
    }
    return mapping.get(text, "UNRESOLVED")


def score_features(features: pd.DataFrame, config: str | Path | dict | None = None,
                   percent_scale: bool = False) -> pd.DataFrame:
    """Score a feature table into the three axes, reason_tags and q_direct/q_group.

    The function is pure and deterministic: same input rows + same external
    config always give the same output order/values.  It raises ``ScorerError``
    for missing identifiers, duplicated (sample,gene) rows, or missing required
    columns.  It never reads truth/error labels.
    """
    cfg = _as_config(config)
    if not isinstance(features, pd.DataFrame):
        features = pd.DataFrame(features)
    df = features.copy()
    _reject_truth_columns(df, "features")
    sample_col = _lookup(df, ("sample_id", "sample"))
    gene_col = _lookup(df, ("gene_id", "gene"))
    if sample_col is None or gene_col is None:
        raise ScorerError("observations need sample_id and gene_id columns")
    work = pd.DataFrame(index=df.index)
    work["sample_id"] = _clean_text(sample_col)
    work["gene_id"] = _clean_text(gene_col)
    if work["sample_id"].eq("").any() or work["gene_id"].eq("").any():
        raise ScorerError("sample_id and gene_id must be non-empty")
    if work.duplicated(["sample_id", "gene_id"]).any():
        dup = work.loc[work.duplicated(["sample_id", "gene_id"], keep=False),
                       ["sample_id", "gene_id"]].head(3).to_dict("records")
        raise ScorerError(f"duplicated (sample_id, gene_id) rows, e.g. {dup}")

    # Identifiers / passthrough columns.
    og = _lookup(df, ("orthogroup_id", "orthogroup", "og_id"))
    work["orthogroup_id"] = _clean_text(og) if og is not None else work["gene_id"].copy()
    work["orthogroup_id"] = work["orthogroup_id"].where(work["orthogroup_id"].ne(""), work["gene_id"])

    # Feature extraction with explicit aliases.
    a_mult = _numeric(_column_series(df, ("a_multiplicity", "parent_a_multiplicity",
                                          "multiplicity_a", "a_copies", "paralog_multiplicity")))
    b_mult = _numeric(_column_series(df, ("b_multiplicity", "parent_b_multiplicity",
                                          "multiplicity_b", "b_copies", "paralog_multiplicity")))
    a_mult = a_mult.fillna(1.0).clip(lower=0.0)
    b_mult = b_mult.fillna(1.0).clip(lower=0.0)
    explicit_homology = _lookup(df, ("homology_class", "homology", "homology_type"))
    kind = _lookup(df, ("kind", "locus_kind"))
    is_pav = _lookup(df, ("is_pav", "pav", "true_pav"))
    tiers = _lookup(df, ("homology_tier", "tier"))
    # Missing-value-safe text forms (pandas 3.x StringDtype/NaN/None/pd.NA).
    explicit_homology_text = _clean_text(explicit_homology) if explicit_homology is not None else pd.Series([""] * len(df), index=df.index)
    kind_text = _clean_text(kind).str.lower() if kind is not None else pd.Series([""] * len(df), index=df.index)
    og_upper_all = work["orthogroup_id"].astype(str).str.upper()
    is_pav_flag = _truthy(is_pav) if is_pav is not None else pd.Series([False] * len(df), index=df.index)
    explicit_homology_present = explicit_homology_text.ne("") & explicit_homology_text.str.lower().ne("nan") & explicit_homology_text.str.lower().ne("none")
    explicit_hom_pav = explicit_homology_text.map(lambda x: _homology_from_value(x) == "PAV" if x else False).astype(bool)
    pav_mask = (
        is_pav_flag
        | (explicit_homology_present & explicit_hom_pav)
        | kind_text.isin({"pav_a", "pav_b"})
        | og_upper_all.str.startswith("PAV_A:")
        | og_upper_all.str.startswith("PAV_B:")
    )
    homolog_link_col = _lookup(df, ("homolog_linked", "is_homolog_linked", "has_homolog_link"))
    if homolog_link_col is not None:
        homolog_linked = _truthy(homolog_link_col)
    else:
        homolog_linked = pd.Series([False] * len(df), index=df.index)
    if tiers is not None:
        homolog_linked = homolog_linked | _clean_text(tiers).str.upper().str.contains("HOMOLOG_LINKED", na=False)
    homolog_linked = homolog_linked | work["orthogroup_id"].str.upper().str.startswith("HOMOLOG_LINKED")

    # CDS lengths and asymmetry.
    length_a = _numeric(_column_series(df, ("cds_length_a_bp", "cds_len_a_bp", "cds_len_a",
                                            "cds_length_a", "len_a_bp", "len_a",
                                            "parent_a_cds_length_bp", "cds_a_bp", "a_cds_len",
                                            "a_cds_length", "a_len", "cds_a")))
    length_b = _numeric(_column_series(df, ("cds_length_b_bp", "cds_len_b_bp", "cds_len_b",
                                            "cds_length_b", "len_b_bp", "len_b",
                                            "parent_b_cds_length_bp", "cds_b_bp", "b_cds_len",
                                            "b_cds_length", "b_len", "cds_b")))
    direct_log2_ratio = _numeric(_column_series(df, ("log2_cds_length_ratio", "log2_length_ratio",
                                                      "log2_len_ratio", "log2_cds_len_ratio")))
    ratio = _numeric(_column_series(df, ("cds_len_ratio_b_over_a", "cds_length_ratio",
                                          "cds_len_ratio", "len_ratio_b_over_a", "len_ratio")))
    asym = direct_log2_ratio.abs()
    with np.errstate(divide="ignore", invalid="ignore"):
        from_lengths = np.abs(np.log2(np.where((length_a > 0) & (length_b > 0),
                                               length_b / length_a, np.nan)))
        asym = asym.where(asym.notna(), pd.Series(from_lengths, index=df.index))
        from_ratio = np.abs(np.log2(np.where(ratio > 0, ratio, np.nan)))
        asym = asym.where(asym.notna(), pd.Series(from_ratio, index=df.index))
    annotation_available = asym.notna()

    # Parent identity / divergence and cross-chromosome status.
    # Explicit parent identity aliases only: the broad ``identity`` alias is
    # intentionally removed so simulator truth tables cannot be ingested.
    identity_col = _lookup(df, ("parent_sequence_identity", "parent_identity",
                                "parent_cds_identity"))
    if identity_col is None:
        identity = pd.Series([cfg["scales"]["default_parent_identity"]] * len(df), index=df.index, dtype=float)
    else:
        identity = _probability(identity_col, percent_scale=percent_scale,
                                column_name="parent_identity").fillna(cfg["scales"]["default_parent_identity"])
    cross_col = _lookup(df, ("cross_chromosome", "is_cross_chromosome"))
    same_col = _lookup(df, ("same_chromosome", "is_same_chromosome"))
    if cross_col is not None:
        cross_raw = _truthy(cross_col)
    elif same_col is not None:
        # Only an explicit false/0 same_chromosome means cross-chromosome.
        # Blank/NaN/absent linkage metadata is unknown, never "cross".
        same_text = _clean_text(same_col).str.lower()
        cross_raw = same_text.ne("") & same_text.isin({"0", "false", "no", "n", "f"})
    else:
        cross_raw = pd.Series([False] * len(df), index=df.index)
    # A PAV has no paired parental chromosome locus: never infer cross-
    # chromosome status / REFERENCE_BIAS penalty for it from lineage metadata.
    cross = cross_raw & ~pav_mask

    # Paralog competition.
    paralog_identity = _probability(_column_series(df, ("paralog_max_identity", "paralog_identity_max",
                                                         "max_paralog_identity", "paralog_identity",
                                                         "high_identity_paralog_identity",
                                                         "high_identity_paralogs")),
                                    percent_scale=percent_scale, column_name="paralog_identity")
    paralog_kmer = _probability(_column_series(df, ("paralog_max_kmer_overlap", "paralog_kmer_overlap",
                                                     "max_paralog_kmer_overlap",
                                                     "kmer_overlap_with_paralogs", "paralog_kmer",
                                                     "kmer_overlap")),
                                percent_scale=percent_scale, column_name="paralog_kmer_overlap")
    paralog_identity = paralog_identity.fillna(0.0)
    paralog_kmer = paralog_kmer.fillna(0.0)
    competitors = _numeric(_column_series(df, ("high_identity_competitors", "high_identity_competitor_count",
                                                "paralog_competitors", "competitor_count", "paralog_count")))
    derived_competitors = (np.maximum(a_mult, b_mult) - 1.0).clip(lower=0.0)
    competitors = competitors.fillna(derived_competitors).clip(lower=0.0)
    scales = cfg["scales"]
    paralog_risk = (scales["paralog_identity_weight"] * paralog_identity
                    + scales["paralog_kmer_weight"] * paralog_kmer
                    + scales["paralog_count_weight"]
                    * (1.0 - np.exp(-competitors / scales["paralog_count_scale"])))
    paralog_risk = paralog_risk.clip(0.0, 1.0)

    # Sample-level RNA-seq depth and inferential uncertainty.
    num_col = _lookup(df, ("NumReads", "num_reads", "estimated_counts", "counts"))
    if num_col is None:
        raise ScorerError("observations need NumReads (or num_reads) counts")
    num_reads = _numeric(num_col)
    depth_col = _lookup(df, ("coverage_depth", "depth", "read_depth"))
    depth = _numeric(depth_col) if depth_col is not None else num_reads.copy()
    # Explicit coverage status: true low coverage is distinguished from
    # zero reads and from missing coverage metadata (NaN), and P1 guards use
    # all three to forbid DIRECT.
    reads_missing = num_reads.isna()
    reads_nonpos = num_reads.notna() & num_reads.le(0.0)
    depth_missing = depth.isna()
    depth_nonpos = depth.notna() & depth.le(0.0)
    coverage_min_reads = float(cfg["thresholds"]["insufficient_coverage_reads"])
    zero_reads = reads_nonpos | depth_nonpos
    low_coverage = (~zero_reads) & ((num_reads.notna() & num_reads.lt(coverage_min_reads) & ~reads_nonpos)
                                     | (depth.notna() & depth.lt(coverage_min_reads) & ~depth_nonpos))
    missing_coverage = reads_missing | depth_missing
    coverage_status = pd.Series(
        np.where(missing_coverage, "MISSING_COVERAGE_METADATA",
                 np.where(zero_reads, "ZERO_READS",
                          np.where(low_coverage, "LOW_COVERAGE", "OK"))),
        index=df.index, dtype=object)
    coverage_flag = coverage_status.ne("OK")
    tpm_col = _lookup(df, ("TPM", "tpm"))
    tpm = _numeric(tpm_col) if tpm_col is not None else pd.Series([np.nan] * len(df), index=df.index)
    infrv_col = _lookup(df, ("InfRV", "infrv"))
    infrv = _numeric(infrv_col) if infrv_col is not None else pd.Series([np.nan] * len(df), index=df.index)
    if infrv.isna().all():
        mean_col = _lookup(df, ("InfRV_mean", "infrv_mean", "boot_mean"))
        var_col = _lookup(df, ("InfRV_var", "infrv_var", "boot_var"))
        if mean_col is not None and var_col is not None:
            infrv = np.maximum(0.0, (_numeric(var_col) - _numeric(mean_col))
                               / (_numeric(mean_col) + 5.0)) + 0.01
    infrv = infrv.where(np.isfinite(infrv) & (infrv >= 0.0))
    infrv_available = infrv.notna()
    extreme_infrv_threshold = float(cfg["thresholds"]["extreme_infrv_threshold"])
    infrv_missing = ~infrv_available
    infrv_extreme = infrv_available & infrv.ge(extreme_infrv_threshold)
    high_infrv_flag = infrv_missing | infrv_extreme

    # Genotype state/posterior.
    # Require the explicit genotype_state column; broad ``state``/``genotype``
    # aliases are intentionally removed.
    state_col = _lookup(df, ("genotype_state",))
    genotype_state = (_clean_text(state_col).str.upper()
                      if state_col is not None else pd.Series([""] * len(df), index=df.index, dtype=object))
    genotype_state = genotype_state.replace({"NAN": "", "NONE": "", "UNKNOWN": ""})
    valid_state = genotype_state.isin(VALID_GENOTYPE_STATES)
    posterior_col = _lookup(df, ("genotype_posterior", "genotype_confidence",
                                 "posterior_confidence", "genotype_probability",
                                 "genotype_posterior_confidence"))
    posterior_given = (_probability(posterior_col, percent_scale=percent_scale,
                                    column_name="genotype_posterior")
                       if posterior_col is not None
                       else pd.Series([np.nan] * len(df), index=df.index, dtype=float))
    genotype_conf = posterior_given.copy()
    default_conf = pd.Series(
        np.where(valid_state.to_numpy(), scales["default_genotype_confidence"],
                 scales["unknown_genotype_confidence"]), index=df.index)
    genotype_conf = genotype_conf.fillna(default_conf)
    genotype_conf = genotype_conf.clip(0.0, 1.0)
    genotype_conf = genotype_conf.where(valid_state | posterior_given.notna(),
                                         scales["unknown_genotype_confidence"])
    genotype_conf = genotype_conf.fillna(scales["unknown_genotype_confidence"])

    # Six independent components (higher = more reliable).
    missing_comp = scales["missing_component"]
    inference_comp = np.exp(-infrv / scales["infrv_scale"])
    inference_comp = inference_comp.fillna(missing_comp).clip(0.0, 1.0)
    depth_value = depth.fillna(0.0).clip(lower=0.0)
    coverage_comp = (np.log1p(depth_value) / np.log1p(scales["depth_reference_reads"])).clip(0.0, 1.0)
    coverage_comp = coverage_comp.where(depth.notna(), 0.0)
    annotation_comp = np.exp(-asym / scales["length_asymmetry_scale"]).fillna(missing_comp).clip(0.0, 1.0)
    paralog_comp = (1.0 - paralog_risk).clip(0.0, 1.0)
    divergence = (1.0 - identity).clip(0.0, 1.0)
    divergence_comp = np.exp(-divergence / scales["parent_divergence_scale"])
    divergence_comp = divergence_comp * np.where(cross, 1.0 - scales["cross_chromosome_penalty"], 1.0)
    divergence_comp = divergence_comp.fillna(missing_comp).clip(0.0, 1.0)
    genotype_comp = genotype_conf.clip(0.0, 1.0)
    comp = pd.DataFrame({
        "inference": inference_comp.to_numpy(dtype=float),
        "coverage": coverage_comp.to_numpy(dtype=float),
        "annotation": annotation_comp.to_numpy(dtype=float),
        "paralog": paralog_comp.to_numpy(dtype=float),
        "divergence": divergence_comp.to_numpy(dtype=float),
        "genotype": genotype_comp.to_numpy(dtype=float),
    }, index=df.index)

    def score(score_key: str) -> pd.Series:
        weights = cfg["weights"][score_key]
        penalties = cfg["penalties"][score_key]
        base = sum(float(weights[c]) * comp[c] for c in COMPONENTS)
        penalty = sum(float(penalties[c]) * (1.0 - comp[c]) for c in COMPONENTS)
        return (base - penalty).clip(0.0, 1.0)

    q_direct = score("q_direct")
    q_group = score("q_group")
    # q_group is an orthogroup-level score q_group(og, s), not an independent
    # per-gene score: assign every gene row of the same (sample, orthogroup)
    # family the same group-level reliability (mean of member-row group score).
    # This is the only aggregation performed here; q_direct is never pooled by
    # orthogroup.
    q_group = q_group.groupby(
        [work["sample_id"], work["orthogroup_id"]], sort=False).transform("mean").clip(0.0, 1.0)

    # Homology class: explicit canonical -> kind -> field -> multiplicity ->
    # high-competition fallback -> one-to-one.  Never derive block membership
    # from a Parent-B gene-id string; only the explicit orthology features here.
    hom = pd.Series(["", ] * len(df), index=df.index, dtype=object)
    sources = pd.Series([""] * len(df), index=df.index, dtype=object)
    if explicit_homology is not None:
        exp_norm = explicit_homology_text.map(
            lambda x: _homology_from_value(x) if x else "UNRESOLVED")
        # Missing/blank explicit values are absent, not UNRESOLVED.
        present = explicit_homology_present
        hom = hom.where(~present, exp_norm)
        sources = sources.where(~present, "explicit_homology_class")
    if kind is not None:
        kind_map = {"shared": "ONE_TO_ONE", "pav_a": "PAV", "pav_b": "PAV", "linked_b": "ONE_TO_MANY"}
        mapped = kind_text.map(kind_map)
        fill = hom.eq("") & mapped.notna()
        hom = hom.where(~fill, mapped)
        sources = sources.where(~fill, "kind")
    # Orthogroup naming convention fallback (metadata, not block lookup).
    og_upper = og_upper_all
    prefix_map = pd.Series("", index=df.index, dtype=object)
    prefix_map = prefix_map.mask(og_upper.str.startswith("PAV_A:"), "PAV")
    prefix_map = prefix_map.mask(og_upper.str.startswith("PAV_B:"), "PAV")
    prefix_map = prefix_map.mask(og_upper.str.startswith("ORTHO_1TO1:"), "ONE_TO_ONE")
    prefix_map = prefix_map.mask(og_upper.str.startswith("HOMOLOG_LINKED:"), "ONE_TO_MANY")
    fill = hom.eq("") & prefix_map.ne("")
    hom = hom.where(~fill, prefix_map)
    sources = sources.where(~fill, "orthogroup_prefix")
    if is_pav is not None:
        fill = hom.eq("") & is_pav_flag
        hom = hom.where(~fill, "PAV")
        sources = sources.where(~fill, "is_pav")
    # Multiplicity-derived class (only when still unset).
    both_multi = (a_mult > 1) & (b_mult > 1)
    one_multi = (a_mult > 1) | (b_mult > 1)
    derived = pd.Series("ONE_TO_ONE", index=df.index, dtype=object)
    derived = derived.mask(one_multi, "ONE_TO_MANY")
    derived = derived.mask(both_multi, "MANY_TO_MANY")
    fill = hom.eq("") & homolog_linked
    hom = hom.where(~fill, "ONE_TO_MANY")
    sources = sources.where(~fill, "homolog_linked")
    fill = hom.eq("") & one_multi
    hom = hom.where(~fill, derived)
    sources = sources.where(~fill, "multiplicity")
    fill = hom.eq("") & (paralog_risk >= cfg["thresholds"]["group_trigger_paralog_risk"])
    hom = hom.where(~fill, "MANY_TO_MANY")
    sources = sources.where(~fill, "competition_fallback")
    fill = hom.eq("")
    hom = hom.where(~fill, "ONE_TO_ONE")
    sources = sources.where(~fill, "default_one_to_one")
    # Normalize empty/invalid explicit values again.
    hom = hom.map(lambda x: x if x in HOMOLOGY_CLASSES else "UNRESOLVED")
    work["homology_class"] = hom
    work["homology_source"] = sources

    group_family = hom.isin(["ONE_TO_MANY", "MANY_TO_MANY"]) | homolog_linked | (
        paralog_risk >= cfg["thresholds"]["group_trigger_paralog_risk"])
    group_family = group_family & hom.ne("PAV") & hom.ne("UNRESOLVED")

    # Decide action, quality and score scope.
    th = cfg["thresholds"]
    status_col = _lookup(df, ("availability_status", "availability"))
    status_text = (_clean_text(status_col).str.upper() if status_col is not None
                   else pd.Series([""] * len(df), index=df.index, dtype=object))
    status_text = status_text.replace({"NAN": "", "NONE": ""})
    structural_absence = status_text.eq("STRUCTURAL_ABSENCE")
    unmeasurable = status_text.eq("UNMEASURABLE")
    availability_bad = structural_absence | unmeasurable
    # Zero-read, missing/low coverage, structural absence / unmeasurable rows
    # and extreme (or missing) InfRV are never allowed to be DIRECT.
    direct_guard_ok = coverage_status.eq("OK") & ~high_infrv_flag & ~availability_bad
    action = pd.Series("ABSTAIN", index=df.index, dtype=object)
    # PAVs: presence-only.  Good-quality PAVs keep biological presence flags.
    pav_rows = hom.eq("PAV")
    action = action.mask(pav_rows & (q_direct >= th["presence_only_min_quality"]), "PRESENCE_ONLY")
    # Multi-copy / high-competition families: group-sum target.
    group_rows = group_family
    action = action.mask(group_rows & (q_group >= th["group_only_min_quality"]), "GROUP_ONLY")
    # Clean single-copy orthologs: direct individual-gene target.
    direct_rows = ~pav_rows & ~group_rows & hom.ne("UNRESOLVED")
    action = action.mask(direct_rows & (q_direct >= th["direct_min_quality"]) & direct_guard_ok, "DIRECT")
    action = action.where(hom.ne("UNRESOLVED"), "ABSTAIN")
    action = action.mask((~direct_guard_ok) & action.eq("DIRECT"), "ABSTAIN")

    use_q = q_group.where(group_rows, q_direct)
    quality = pd.Series("LOW", index=df.index, dtype=object)
    quality = quality.mask(use_q >= th["quality_moderate_min"], "MODERATE")
    quality = quality.mask(use_q >= th["quality_high_min"], "HIGH")
    quality = quality.where(hom.ne("UNRESOLVED"), "UNRESOLVED")
    # q_group is the group-family counterpart; q_direct remains numeric for all
    # rows as a diagnostic continuous reliability score and is only the scope
    # score when prediction_scope is DIRECT.
    scope = pd.Series("DIRECT", index=df.index, dtype=object)
    scope = scope.mask(action.eq("GROUP_ONLY"), "GROUP_ONLY")

    # Explicit structural flags / multi-label reason tags.
    asym_threshold = th["annotation_asymmetry_log2"]
    annotation_flag = (asym.ge(asym_threshold) & annotation_available)
    explicit_annotation = _lookup(df, ("annotation_asymmetry", "annotation_asymmetry_flag"))
    if explicit_annotation is not None:
        annotation_flag = annotation_flag | _truthy(explicit_annotation)
    # PAV is an annotation/presence asymmetry by definition.
    annotation_flag = annotation_flag | pav_rows | structural_absence

    paralog_flag = hom.isin(["ONE_TO_MANY", "MANY_TO_MANY"]) | (
        paralog_risk >= th["paralog_ambiguity_risk"]) | unmeasurable
    # PAVs are not compared as paired parental chromosomes: no automatic
    # cross/divergence REFERENCE_BIAS penalty (explicit flags still honoured).
    ref_bias = (cross | divergence.ge(th["reference_bias_divergence"])) & ~pav_mask
    explicit_ref = _lookup(df, ("reference_bias", "reference_bias_flag"))
    if explicit_ref is not None:
        ref_bias = ref_bias | _truthy(explicit_ref)

    coverage_flag = coverage_flag | unmeasurable | structural_absence
    genotype_flag = (~valid_state) | genotype_conf.lt(th["genotype_min_confidence"])

    ts_col = _lookup(df, ("transcript_structure_difference", "transcript_structure_diff",
                          "transcript_structure_risk", "isoform_difference"))
    ts_flag = pd.Series([False] * len(df), index=df.index)
    if ts_col is not None:
        ts_num = _numeric(ts_col)
        ts_flag = ts_num.ge(th["transcript_structure_risk"]).fillna(False)
        ts_text = _clean_text(ts_col).str.lower()
        ts_flag = ts_flag | ts_text.isin({"true", "yes", "y", "t"})
    # A severe CDS asymmetry is also a transcript-structure risk flag when its
    # log2 asymmetry exceeds a configurable multiple of the annotation threshold.
    ts_flag = ts_flag | annotation_available & (
        asym >= th["annotation_asymmetry_log2"] * th["transcript_structure_asymmetry_multiplier"])

    reason_sets = []
    for i in df.index:
        tags = set()
        if bool(annotation_flag.loc[i]):
            tags.add("ANNOTATION_ASYMMETRY")
        if bool(paralog_flag.loc[i]):
            tags.add("PARALOG_AMBIGUITY")
        if bool(ref_bias.loc[i]):
            tags.add("REFERENCE_BIAS")
        if bool(coverage_flag.loc[i]):
            tags.add("INSUFFICIENT_COVERAGE")
        if bool(genotype_flag.loc[i]):
            tags.add("GENOTYPE_UNCERTAIN")
        if bool(ts_flag.loc[i]):
            tags.add("TRANSCRIPT_STRUCTURE_DIFFERENCE")
        if bool(high_infrv_flag.loc[i]):
            tags.add("HIGH_INFERENTIAL_UNCERTAINTY")
        if not tags and action.loc[i] == "ABSTAIN":
            # An abstained row is always actionable in the flagged table; the
            # only remaining continuous driver is insufficient/ambiguous
            # inference or coverage.
            tags.add("INSUFFICIENT_COVERAGE")
        reason_sets.append("|".join(tag for tag in REASON_ORDER if tag in tags))
    work["reason_tags"] = reason_sets

    # Output-level auxiliary fields.
    work["availability_status"] = status_text.mask(status_text.eq(""), "MEASURED")
    work["genotype_state"] = genotype_state.replace({"": "UNKNOWN"})
    work["genotype_posterior"] = genotype_conf
    dist_col = _lookup(df, ("dist_to_breakpoint_bp", "distance_to_breakpoint_bp"))
    work["dist_to_breakpoint_bp"] = _numeric(dist_col) if dist_col is not None else np.nan
    expr_counts = num_reads.fillna(0.0)
    sample_total = expr_counts.groupby(work["sample_id"]).transform("sum")
    work["expr_counts"] = _numeric(num_col)
    work["expr_full_cpm"] = np.where(sample_total > 0, 1e6 * expr_counts / sample_total, np.nan)
    work["expr_tpm"] = tpm
    in_study_col = _lookup(df, ("in_independent_study_table", "in_study_table"))
    work["in_independent_study_table"] = (_truthy(in_study_col) if in_study_col is not None
                                          else False)
    work["measurement_quality"] = quality
    work["comparison_action"] = action
    work["q_direct"] = q_direct
    work["q_group"] = q_group
    work["prediction_scope"] = scope

    # Diagnostic fields retained in the full-score table (not used as y/truth).
    work["homology_source"] = sources
    work["infrv_value"] = infrv
    work["coverage_depth_value"] = depth
    work["coverage_status"] = coverage_status
    work["annotation_asymmetry_log2"] = asym
    work["paralog_competition_risk"] = paralog_risk
    work["genotype_confidence_value"] = genotype_conf
    for c in COMPONENTS:
        work[f"component_{c}"] = comp[c]
    # Output order is deterministic and independent of input row order.
    work = work.sort_values(["sample_id", "gene_id"], kind="mergesort").reset_index(drop=True)
    return work


def merge_feature_tables(observations: pd.DataFrame, features: pd.DataFrame | None = None) -> pd.DataFrame:
    """Left-join static or sample-level structural features onto observations.

    Observation columns win when a feature column of the same name already
    exists; features fill missing observation values.  A features table with a
    ``sample_id`` column is joined on ``(sample_id, gene_id)``; otherwise on
    ``gene_id`` only.  This supports T26b's tidy quant table plus a gene-level
    orthology/geometry table.
    """
    _reject_truth_columns(observations, "observations")
    if features is None:
        return observations.copy()
    _reject_truth_columns(features, "features")
    obs = observations.copy()
    feat = features.copy()
    gene_col_f = _lookup(feat, ("gene_id", "gene"))
    gene_col_o = _lookup(obs, ("gene_id", "gene"))
    if gene_col_f is None or gene_col_o is None:
        raise ScorerError("observations and features need gene_id for the merge")
    gene_key = "gene_id"
    sample_col_f = _lookup(feat, ("sample_id", "sample"))
    sample_col_o = _lookup(obs, ("sample_id", "sample"))
    keys = [gene_key]
    if sample_col_f is not None and sample_col_o is not None:
        keys.insert(0, "sample_id")
    # Normalize only the join keys in copies; other columns keep their names.
    obs = obs.copy()
    feat = feat.copy()
    obs["__gene_key"] = _clean_text(gene_col_o)
    feat["__gene_key"] = _clean_text(gene_col_f)
    obs["__sample_key"] = (_clean_text(sample_col_o) if sample_col_o is not None
                           else pd.Series([""] * len(obs), index=obs.index))
    feat["__sample_key"] = (_clean_text(sample_col_f) if sample_col_f is not None
                            else pd.Series([""] * len(feat), index=feat.index))
    keys = ["__sample_key", "__gene_key"] if "sample_id" in keys else ["__gene_key"]
    if feat.duplicated(keys).any():
        raise ScorerError("features table has duplicated join-key rows")
    # The observation table keeps its own identifier columns; dropping the
    # feature-side join keys avoids pandas suffixing them into sample_id_x/_y.
    drop_from_feat = [str(gene_col_f.name) if hasattr(gene_col_f, "name") else "gene_id"]
    if sample_col_f is not None and hasattr(sample_col_f, "name"):
        drop_from_feat.append(str(sample_col_f.name))
    feat = feat.drop(columns=[c for c in drop_from_feat if c in feat.columns])
    # Fill observation NaNs/blanks from features on overlap; append new columns.
    merged = obs.merge(feat, on=keys, how="left", suffixes=("", "__feature"))
    for col in feat.columns:
        if col in keys or col.startswith("__"):
            continue
        if col not in obs.columns:
            continue
        right = f"{col}__feature"
        if right in merged.columns:
            left = merged[col]
            blank = left.isna()
            if left.dtype == object:
                blank = blank | _clean_text(left).eq("")
            merged[col] = left.where(~blank, merged[right])
            merged = merged.drop(columns=right)
    return merged.drop(columns=[c for c in ("__sample_key", "__gene_key") if c in merged.columns])


# ---------------------------------------------------------------------------
# writers / CLI
# ---------------------------------------------------------------------------
def write_outputs(scores: pd.DataFrame, out_dir: str | Path, *,
                  metadata: dict | None = None) -> dict:
    """Write the three required tables plus a small reproducibility JSON."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    full_cols = list(FULL_COLUMNS) + list(DIAGNOSTIC_COLUMNS)
    full = scores.loc[:, [c for c in full_cols if c in scores.columns]].copy()
    full.to_csv(out / "comparability_full_scores.tsv", sep="\t", index=False,
                lineterminator="\n")
    direct = full.loc[full["comparison_action"].eq("DIRECT")].copy()
    direct.to_csv(out / "comparable_direct_genes.tsv", sep="\t", index=False,
                  lineterminator="\n")
    flagged_actions = {"GROUP_ONLY", "PRESENCE_ONLY", "ABSTAIN"}
    reason_text = _clean_text(full["reason_tags"]) if "reason_tags" in full.columns else pd.Series([""] * len(full), index=full.index)
    direct_with_tags = full["comparison_action"].eq("DIRECT") & reason_text.ne("")
    flagged_mask = full["comparison_action"].isin(flagged_actions) | direct_with_tags
    flagged = full.loc[flagged_mask].copy()
    flagged.to_csv(out / "flagged_for_targeted_study.tsv", sep="\t", index=False,
                   lineterminator="\n")
    meta = {
        "module": "score_comparability.py",
        "config_version": metadata.get("config_version") if metadata else None,
        "config_sha256": metadata.get("config_sha256") if metadata else None,
        "n_rows": int(len(full)),
        "action_counts": {k: int(v) for k, v in full["comparison_action"].value_counts().items()},
        "quality_counts": {k: int(v) for k, v in full["measurement_quality"].value_counts().items()},
        "homology_counts": {k: int(v) for k, v in full["homology_class"].value_counts().items()},
        "n_direct": int(len(direct)), "n_flagged": int(len(flagged)),
        "n_direct_with_reason_tags": int(direct_with_tags.sum()),
        "outputs": ["comparability_full_scores.tsv", "comparable_direct_genes.tsv",
                    "flagged_for_targeted_study.tsv"],
        "scope_note": "q_direct is for single-gene DIRECT evaluation; q_group is for GROUP_ONLY. "
                      "Only comparison_action==DIRECT rows belong in comparable_direct_genes.tsv.",
    }
    (out / "scorer_metadata.json").write_text(
        json.dumps(meta, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return meta


def run_scoring(observations_path: str | Path, out_dir: str | Path,
                features_path: str | Path | None = None,
                config_path: str | Path | None = None,
                percent_scale: bool = False) -> dict:
    """Read inputs, score deterministically, write the three tables and metadata."""
    obs = _read_table(observations_path)
    feats = _read_table(features_path) if features_path is not None else None
    merged = merge_feature_tables(obs, feats)
    cfg = load_config(config_path)
    scores = score_features(merged, cfg, percent_scale=percent_scale)
    config_file = Path(config_path) if config_path is not None else DEFAULT_CONFIG_PATH
    config_hash = hashlib.sha256(config_file.read_bytes()).hexdigest()
    meta = write_outputs(scores, out_dir, metadata={
        "config_version": cfg.get("config_version"),
        "config_sha256": config_hash,
    })
    meta["config_path"] = str(config_file)
    meta["n_input_observations"] = int(len(obs))
    meta["n_input_features"] = int(len(feats)) if feats is not None else 0
    return meta


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--observations", "--input", "--quant", dest="observations",
                        required=True, type=Path,
                        help="long per-(sample,gene) feature/observation TSV/CSV")
    parser.add_argument("--features", "--feature-table", dest="features", type=Path, default=None,
                        help="optional static/sample-level features table to merge")
    parser.add_argument("--config", type=Path, default=None,
                        help="external weights/threshold JSON (default: packaged config)")
    parser.add_argument("--percent-scale", action="store_true",
                        help="explicitly treat probability/identity inputs >1 as 0-100 percentages")
    parser.add_argument("--out-dir", required=True, type=Path)
    args = parser.parse_args(argv)
    try:
        meta = run_scoring(args.observations, args.out_dir, features_path=args.features,
                           config_path=args.config, percent_scale=args.percent_scale)
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(json.dumps({key: meta[key] for key in
                      ("config_version", "config_sha256", "n_rows", "n_direct", "n_flagged",
                       "action_counts", "quality_counts", "homology_counts")},
                     ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
