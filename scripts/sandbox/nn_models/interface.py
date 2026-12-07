"""PyTorch prototype contract for PhytoAnchor neural domain-generalization models.

This module defines the **frozen interface and safety guards** that Plan 1
(``RankDANN``) and Plan 2 (``PathwaySparseNet`` / ``PathwaySparseDANN``) MUST
implement so they plug directly into ``scripts/sandbox/norm_bench/evaluate.py``
and pass the anti-leakage gate.

Design constraints:
  - Pure Python + numpy at import time (PyTorch is imported lazily inside
    builders/runtime guards so this contract file can be syntax-checked and
    inspected on CPU-only/lightweight nodes without PyTorch installed).
  - Strictly NO BatchNorm anywhere in any encoder (enforced by
    ``assert_no_batchnorm``), guaranteeing ``n = 1`` single-sample invariance.
"""

from __future__ import annotations

import abc
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from scripts.sandbox.norm_bench.base import CrossStudyNormalizer


# ---------------------------------------------------------------------------
# 1. Configuration Dataclasses
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class RankDANNConfig:
    """Hyperparameters for Plan 1: Rank-Input Domain-Adversarial Encoder."""

    rank_frontend: str = "tsp_rank"       # "tsp_rank" (tie-safe rankdata) | "yugene"
    hidden_dim: int = 256
    latent_dim: int = 64
    gene_dropout: float = 0.20            # applied in train() only
    dropout: float = 0.30
    lambda_adv_max: float = 0.25          # GRL peak adversarial weight
    use_group_dro: bool = False           # optional worst-study GroupDRO loss
    group_dro_eta: float = 0.05
    lr: float = 1e-3
    weight_decay: float = 1e-2
    epochs: int = 60
    batch_size: int = 32
    seed: int = 2026
    dtype: str = "float64"                # "float64" for <1e-12 invariance tests; "float32" for GPU speed
    device: str = "cpu"


@dataclass(frozen=True)
class PathwaySparseConfig:
    """Hyperparameters for Plan 2: Pathway-Informed Sparse Bottleneck Net."""

    rank_frontend: str = "tsp_rank"
    gmt_path: str | None = None           # path to MapMan/GO/KEGG .gmt (or synthetic mask in tests)
    min_pathway_genes: int = 5
    max_pathway_genes: int = 500
    n_sink_nodes: int = 16                # sparse residual nodes for unannotated genes
    sink_l1_weight: float = 1e-3
    latent_dim: int = 64
    gene_dropout: float = 0.15
    dropout: float = 0.25
    lambda_adv_max: float = 0.20          # 0.0 = pure PathwaySparseNet; >0 = PathwaySparseDANN
    use_group_dro: bool = False
    lr: float = 1e-3
    weight_decay: float = 1e-2
    epochs: int = 60
    batch_size: int = 32
    seed: int = 2026
    dtype: str = "float64"
    device: str = "cpu"


@dataclass
class PathwayMaskSpec:
    """Binary pathway connectivity matrix M of shape (n_pathways + n_sink, n_genes)."""

    pathway_names: list[str]
    gene_names: list[str]
    mask: np.ndarray                      # float32/float64 binary array in {0.0, 1.0}
    n_annotated_genes: int = 0
    n_sink_nodes: int = 0
    extra: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.mask.ndim != 2:
            raise ValueError(f"mask must be 2-D, got shape {self.mask.shape}")
        if self.mask.shape[1] != len(self.gene_names):
            raise ValueError("mask column count must match len(gene_names)")
        if self.mask.shape[0] != len(self.pathway_names) + self.n_sink_nodes:
            raise ValueError("mask row count must match len(pathway_names) + n_sink_nodes")


# ---------------------------------------------------------------------------
# 2. Pathway GMT Loader & Synthetic Mask Helper (pure Python + numpy)
# ---------------------------------------------------------------------------
def load_pathway_gmt(
    gmt_path: str | Path,
    gene_names: list[str],
    min_genes: int = 5,
    max_genes: int = 500,
    n_sink_nodes: int = 16,
) -> PathwayMaskSpec:
    """Parse a standard tab-delimited .gmt file into a binary mask aligned to ``gene_names``.

    GMT format per line: ``pathway_id<TAB>description<TAB>gene1<TAB>gene2...``
    Unannotated genes (not covered by any retained pathway) connect only to the
    ``n_sink_nodes`` residual sink nodes.
    """
    gene_to_idx: dict[str, list[int]] = {}
    import re
    solyc_re = re.compile(r"^(Solyc\d+g\d+)")
    for i, g in enumerate(gene_names):
        gene_to_idx.setdefault(g, []).append(i)
        m = solyc_re.match(g)
        if m:
            base = m.group(1)
            if base != g:
                gene_to_idx.setdefault(base, []).append(i)
    p = len(gene_names)

    kept_names: list[str] = []
    rows: list[np.ndarray] = []
    covered = np.zeros(p, dtype=bool)

    with open(gmt_path, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            pid = parts[0].strip()
            idxs = []
            for g in parts[2:]:
                if g in gene_to_idx:
                    idxs.extend(gene_to_idx[g])
            idxs = sorted(set(idxs))
            if min_genes <= len(idxs) <= max_genes:
                row = np.zeros(p, dtype=np.float64)
                row[idxs] = 1.0
                covered[idxs] = True
                kept_names.append(pid)
                rows.append(row)

    if not rows:
        raise ValueError(f"No pathways in {gmt_path} matched [{min_genes}, {max_genes}] genes.")

    # Sink nodes connect to unannotated genes (or all genes if 100% annotated)
    unannotated = np.where(~covered)[0]
    sink_rows: list[np.ndarray] = []
    for _ in range(n_sink_nodes):
        srow = np.zeros(p, dtype=np.float64)
        if len(unannotated) > 0:
            srow[unannotated] = 1.0
        else:
            srow[:] = 1.0
        sink_rows.append(srow)

    mask = np.vstack(rows + sink_rows) if sink_rows else np.vstack(rows)
    return PathwayMaskSpec(
        pathway_names=kept_names,
        gene_names=list(gene_names),
        mask=mask,
        n_annotated_genes=int(covered.sum()),
        n_sink_nodes=n_sink_nodes,
    )


def build_synthetic_pathway_mask(
    n_genes: int,
    n_pathways: int = 50,
    n_sink_nodes: int = 8,
    annotated_frac: float = 0.80,
    seed: int = 2026,
) -> PathwayMaskSpec:
    """Create a deterministic synthetic block-overlapping pathway mask for unit tests."""
    rng = np.random.default_rng(seed)
    n_ann = int(round(n_genes * annotated_frac))
    gene_names = [f"G{i:05d}" for i in range(n_genes)]
    pathway_names = [f"SYN_PATH_{k:03d}" for k in range(n_pathways)]

    mask = np.zeros((n_pathways + n_sink_nodes, n_genes), dtype=np.float64)
    # Partition annotated genes into pathways with ~20% overlap
    block = max(1, n_ann // n_pathways)
    for k in range(n_pathways):
        start = (k * block) % n_ann
        end = min(n_ann, start + int(round(block * 1.25)))
        mask[k, start:end] = 1.0
        # Add 3 deterministic cross-pathway genes
        extra = rng.choice(n_ann, size=min(3, n_ann), replace=False)
        mask[k, extra] = 1.0

    if n_sink_nodes > 0:
        unann = np.arange(n_ann, n_genes)
        if len(unann) > 0:
            mask[n_pathways:, unann] = 1.0
        else:
            mask[n_pathways:, :] = 1.0

    return PathwayMaskSpec(
        pathway_names=pathway_names,
        gene_names=gene_names,
        mask=mask,
        n_annotated_genes=n_ann,
        n_sink_nodes=n_sink_nodes,
    )


# ---------------------------------------------------------------------------
# 3. Runtime Safety Guard (No BatchNorm Allowed!)
# ---------------------------------------------------------------------------
def assert_no_batchnorm(torch_module: Any) -> None:
    """Raise ValueError if any submodule is a PyTorch BatchNorm layer.

    BatchNorm couples samples across a mini-batch and violates PhytoAnchor's
    strict n = 1 single-sample invariance requirement.
    """
    import torch.nn as nn

    bad = [
        name
        for name, mod in torch_module.named_modules()
        if isinstance(mod, (nn.BatchNorm1d, nn.BatchNorm2d, nn.BatchNorm3d, nn.SyncBatchNorm))
    ]
    if bad:
        raise ValueError(
            f"Forbidden BatchNorm layer(s) detected (breaks n=1 invariance): {bad}. "
            "Use nn.LayerNorm instead."
        )


# ---------------------------------------------------------------------------
# 4. Unified Abstract Base Class (plugs directly into norm_bench)
# ---------------------------------------------------------------------------
class NeuralDomainNormalizer(CrossStudyNormalizer, abc.ABC):
    """Abstract base for PyTorch domain-invariant single-sample encoders.

    Contract:
      - ``requires_test_batch = False`` and ``requires_pairing = False``
      - ``fit(X_train, meta_train)`` trains strictly on ``X_train``,
        ``meta_train['study']``, and ``meta_train['label']`` (never touches test).
      - ``transform(X_test, meta_test=None)`` runs ``model.eval()`` +
        ``torch.no_grad()`` and returns the domain-invariant latent matrix
        ``Z`` of shape ``(n_samples, latent_dim)`` for downstream linear probes.
      - ``predict_proba(X_test)`` returns end-to-end bio-head probabilities
        aligned to ``self.classes_``.
    """

    requires_test_batch: bool = False
    requires_pairing: bool = False

    classes_: np.ndarray | None = None
    model_: Any = None
    train_history_: list[dict[str, float]] | None = None

    @abc.abstractmethod
    def predict_proba(self, X_test: np.ndarray) -> np.ndarray:
        """Return class probability matrix of shape (n_samples, n_classes)."""

    def predict(self, X_test: np.ndarray) -> np.ndarray:
        """Return argmax class predictions aligned to ``self.classes_``."""
        if self.classes_ is None:
            raise RuntimeError("Model has not been fitted yet.")
        probs = self.predict_proba(X_test)
        return self.classes_[np.argmax(probs, axis=1)]

    def get_pathway_importances(self) -> dict[str, float] | None:
        """Optional hook for Plan 2 (PathwaySparseNet) to expose pathway attributions."""
        return None
