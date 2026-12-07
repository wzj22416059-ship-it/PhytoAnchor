"""Unified cross-study normalisation interface for the T03 sandbox.

Every method wraps the same contract so the leakage tests and the benchmark can
treat them uniformly::

    class SomeNormalizer(CrossStudyNormalizer):
        name = "some_method"
        requires_test_batch = True / False
        requires_pairing   = True / False

        def fit(self, X_train, meta_train): ...
        def transform(self, X_test, meta_test=None): ...

Design rules enforced by ``tests/test_no_leakage.py``:

* ``fit`` receives **only** training data. It must never see ``X_test`` or
  ``y_test``; the harness verifies this behaviourally (fitting twice against
  different test sets must yield byte-identical parameters).
* A-group methods (``requires_test_batch = False``) must be *strictly
  single-sample invariant*: transforming a batch and transforming one row must
  agree to < 1e-12. B-group methods are allowed -- and expected -- to break
  this, because they align whole test batches.
"""

from __future__ import annotations

import abc
from typing import Any

import numpy as np

#: tolerance for "numerically identical" comparisons across the sandbox
ATOL = 1e-12


class CrossStudyNormalizer(abc.ABC):
    """Base class for every normaliser in the benchmark."""

    name: str = "abstract"

    #: True when the method cannot score a single sample on its own, i.e. it
    #: needs the whole test batch to estimate a distribution.
    requires_test_batch: bool = False

    #: True when the method needs samples measured in >1 study/platform.
    requires_pairing: bool = False

    #: Filled by fit(); kept for reproducibility / inspection.
    params_: dict[str, Any] | None = None

    def __init__(self, **kwargs: Any) -> None:
        self.hyperparams: dict[str, Any] = dict(kwargs)

    # ------------------------------------------------------------------ API
    @abc.abstractmethod
    def fit(self, X_train: np.ndarray, meta_train: Any) -> "CrossStudyNormalizer":
        """Learn parameters from training data only."""

    @abc.abstractmethod
    def transform(self, X_test: np.ndarray, meta_test: Any | None = None) -> np.ndarray:
        """Map a test matrix into the normalised space."""

    def fit_transform(self, X_train: np.ndarray, meta_train: Any) -> np.ndarray:
        return self.fit(X_train, meta_train).transform(X_train, meta_train)

    # -------------------------------------------------------------- helpers
    def __repr__(self) -> str:
        hp = ", ".join(f"{k}={v!r}" for k, v in self.hyperparams.items())
        return f"{type(self).__name__}({hp})"

    @staticmethod
    def _as_float(X: np.ndarray) -> np.ndarray:
        X = np.asarray(X, dtype=np.float64)
        if X.ndim != 2:
            raise ValueError(f"expected a 2-D (samples x genes) matrix, got {X.shape}")
        if not np.all(np.isfinite(X)):
            raise ValueError("input contains NaN or infinite values")
        return X

    @staticmethod
    def _check_genes(X_test: np.ndarray, n_genes: int) -> None:
        if X_test.shape[1] != n_genes:
            raise ValueError(
                f"gene count mismatch: fitted on {n_genes}, got {X_test.shape[1]}"
            )

    @staticmethod
    def _log2p1(X: np.ndarray) -> np.ndarray:
        """``log2(X + 1)`` with the same validation as :meth:`_as_float`.

        Group B methods run on this scale so that mean/variance estimation and
        SVD are not dominated by a handful of extremely high-expression genes.
        Letting group A work in log space while the correction baselines work in
        linear TPM would make the comparison unfair.
        """
        X = CrossStudyNormalizer._as_float(X)
        if np.any(X < 0):
            raise ValueError("expression values must be non-negative")
        return np.log2(X + 1.0)


class IdentityMixin:
    """Mixin for methods whose fit() has nothing to learn."""

    def fit(self, X_train, meta_train):  # noqa: D102
        self.n_genes_ = np.asarray(X_train).shape[1]
        self.params_ = {}
        return self
