"""Co-expression engine sandbox (T15)."""

from .coexpr_engine import (  # noqa: F401
    METHOD_NAMES,
    CoexprResult,
    auroc,
    auroc_from_ranks,
    compute_method,
    corr_global,
    corr_within_study,
    edge_attenuation,
    filter_expressed,
    fisher_aggregate,
    full_pair_matrix,
    gene_of,
    load_expression,
    load_metadata,
    mutual_rank,
    pair_corr,
    percentile_from_rank,
    rank_of,
    rank_rows,
    residualize_technical,
    standardize_rows,
    top_edge_pairs,
)
from .m4_engine import (  # noqa: F401
    TECH_NUMERIC,
    WithinOrganM3,
    combine_fisher,
    combine_rank_consensus,
    m4a_standardized,
    residualize_tech,
    tech_design,
)

__all__ = [
    "METHOD_NAMES", "CoexprResult", "auroc", "auroc_from_ranks", "compute_method",
    "corr_global", "corr_within_study", "edge_attenuation", "filter_expressed",
    "fisher_aggregate", "full_pair_matrix", "gene_of", "load_expression",
    "load_metadata", "mutual_rank", "pair_corr", "percentile_from_rank",
    "rank_of", "rank_rows", "residualize_technical", "standardize_rows",
    "top_edge_pairs", "TECH_NUMERIC", "WithinOrganM3", "combine_fisher",
    "combine_rank_consensus", "m4a_standardized", "residualize_tech",
    "tech_design",
]
