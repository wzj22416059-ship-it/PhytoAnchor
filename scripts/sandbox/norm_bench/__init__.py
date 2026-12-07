"""T03 Part B -- cross-study normalisation sandbox.

Public surface::

    from scripts.sandbox.norm_bench import (
        simulate_cohort, cramers_v, benchmark,
        GROUP_A, GROUP_B, CrossStudyNormalizer,
    )
"""

from .base import ATOL, CrossStudyNormalizer
from .evaluate import MethodResult, benchmark, evaluate_method, measure_single_sample_invariance
from .methods_a import GROUP_A, RawLog2TPM, TSPRank, UPCApprox, YuGene
from .methods_b import (
    GROUP_B,
    ComBatAddon,
    FSQN,
    MethodUnavailable,
    PXNNoPair,
    PXNPaired,
    QNTarget,
    RUVgSEG,
    TDM,
)
from .simulate import GENOTYPES, SimulatedCohort, cramers_v, simulate_cohort

ALL_METHODS = {**GROUP_A, **GROUP_B}

__all__ = [
    "ATOL", "CrossStudyNormalizer", "MethodResult", "benchmark", "evaluate_method",
    "measure_single_sample_invariance", "GROUP_A", "GROUP_B", "ALL_METHODS",
    "RawLog2TPM", "YuGene", "TSPRank", "UPCApprox",
    "QNTarget", "TDM", "FSQN", "ComBatAddon", "RUVgSEG", "PXNPaired", "PXNNoPair",
    "MethodUnavailable", "GENOTYPES", "SimulatedCohort", "cramers_v", "simulate_cohort",
]
