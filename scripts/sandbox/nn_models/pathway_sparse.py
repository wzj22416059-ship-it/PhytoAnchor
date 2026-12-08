"""Plan 2 -- PathwaySparseNet / PathwaySparseDANN: biological sparse bottleneck.

The first layer is a **masked** linear map from genes to pathway nodes: the mask
``M`` is a fixed binary (K_path + K_sink) x p matrix, and the effective weight is
``W * M``. Masked entries are physically driven to exactly 0.0 after every
optimiser step (``zero_masked_``), so the layer cannot learn any weight outside
the pathway structure -- this is what cuts the ~5.1M-parameter dense first layer
down to the annotated connectivity.

The same class implements both modes from the frozen ``PathwaySparseConfig``:
  - ``lambda_adv_max == 0.0`` -> PathwaySparseNet (pure classification)
  - ``lambda_adv_max > 0``    -> PathwaySparseDANN (adds the study adversary)

``BatchNorm`` is forbidden (see ``assert_no_batchnorm``): the model must give
bit-identical output for one sample fed alone or inside a batch.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from scripts.sandbox.norm_bench.methods_a import TSPRank, YuGene

from .interface import (
    NeuralDomainNormalizer,
    PathwayMaskSpec,
    PathwaySparseConfig,
    assert_no_batchnorm,
    build_synthetic_pathway_mask,
    load_pathway_gmt,
)

from .rank_dann import _GRL, _torch, _frontend  # reuse, no BatchNorm there


class MaskedPathwayLinear:
    """Factory for the masked first layer (built lazily so importing needs no torch)."""

    @staticmethod
    def make(torch_mod, n_in: int, n_out: int, mask: np.ndarray, dtype):
        nn = torch_mod.nn
        F = torch_mod.nn.functional
        mask_t = torch_mod.tensor(mask, dtype=dtype)

        class _Masked(nn.Module):
            def __init__(self) -> None:
                super().__init__()
                w = torch_mod.randn(n_out, n_in, dtype=dtype) * 0.02
                self.weight = nn.Parameter(w * mask_t)
                self.bias = nn.Parameter(torch_mod.zeros(n_out, dtype=dtype))
                self.register_buffer("mask", mask_t)

            def forward(self, x):                # noqa: ANN001
                return F.linear(x, self.weight * self.mask, self.bias)

            @torch_mod.no_grad()
            def zero_masked_(self) -> None:
                self.weight.mul_(self.mask)

        return _Masked()


class PathwaySparseNet(NeuralDomainNormalizer):
    """Sparse pathway bottleneck; ``lambda_adv_max > 0`` turns on the DANN head."""

    name = "pathway_sparse"
    requires_test_batch = False
    requires_pairing = False

    def __init__(self, config: PathwaySparseConfig | None = None,
                 gene_names: list[str] | None = None, **overrides: Any) -> None:
        cfg = config or PathwaySparseConfig()
        if overrides:
            cfg = PathwaySparseConfig(**{**cfg.__dict__, **overrides})
        super().__init__(**cfg.__dict__)
        # ``gene_names`` must live in hyperparams: evaluate.py rebuilds the model
        # with ``type(method)(**method.hyperparams)`` between folds, which would
        # silently drop an attribute set after construction.
        self.hyperparams["gene_names"] = gene_names
        self.gene_names_ = gene_names
        self.cfg = cfg
        self.frontend_ = _frontend(cfg.rank_frontend)
        self.mask_spec_: PathwayMaskSpec | None = None
        self.n_features_in_: int | None = None
        self.classes_: np.ndarray | None = None
        self.study_names_: np.ndarray | None = None
        self.model_: Any = None
        self.train_history_: list[dict[str, float]] = []

    # ------------------------------------------------------------------ mask
    def _resolve_mask(self, gene_names: list[str]) -> PathwayMaskSpec:
        cfg = self.cfg
        if cfg.gmt_path:
            return load_pathway_gmt(cfg.gmt_path, gene_names,
                                    min_genes=cfg.min_pathway_genes,
                                    max_genes=cfg.max_pathway_genes,
                                    n_sink_nodes=cfg.n_sink_nodes)
        return build_synthetic_pathway_mask(
            n_genes=len(gene_names),
            n_pathways=50,
            n_sink_nodes=cfg.n_sink_nodes,
            seed=cfg.seed,
        )

    # ----------------------------------------------------------------- build
    def _build(self, spec: PathwayMaskSpec, n_classes: int, n_studies: int) -> Any:
        torch = _torch()
        nn = torch.nn
        dt = getattr(torch, self.cfg.dtype)
        cfg = self.cfg
        rev = _GRL.make(torch)
        n_total = spec.mask.shape[0]
        n_path = len(spec.pathway_names)
        masked = MaskedPathwayLinear.make(torch, len(spec.gene_names), n_total,
                                          spec.mask, dt)

        class _Net(nn.Module):
            def __init__(self) -> None:
                super().__init__()
                self.masked = masked
                self.norm = nn.LayerNorm(n_total, dtype=dt)
                self.act = nn.GELU()
                self.drop = nn.Dropout(cfg.dropout)
                self.to_latent = nn.Linear(n_total, cfg.latent_dim, dtype=dt)
                self.latent_norm = nn.LayerNorm(cfg.latent_dim, dtype=dt)
                self.bio_head = nn.Linear(cfg.latent_dim, n_classes, dtype=dt)
                self.adv_head = nn.Sequential(
                    nn.Linear(cfg.latent_dim, cfg.latent_dim, dtype=dt),
                    nn.GELU(),
                    nn.Linear(cfg.latent_dim, n_studies, dtype=dt),
                )
                self._rev = rev

            def pathway_activity(self, r):       # noqa: ANN001
                h = self.masked(r)
                h = self.norm(h)
                h = self.act(h)
                return self.drop(h)

            def embed(self, r):                  # noqa: ANN001
                return self.latent_norm(self.to_latent(self.pathway_activity(r)))

            def forward(self, r, lam: float = 0.0):   # noqa: ANN001
                a = self.pathway_activity(r)
                z = self.latent_norm(self.to_latent(a))
                bio = self.bio_head(z)
                adv = self.adv_head(self._rev.apply(z, lam))
                return z, bio, adv, a[:, :n_path]

        return _Net()

    # ------------------------------------------------------------------- fit
    def fit(self, X_train: np.ndarray, meta_train=None) -> "PathwaySparseNet":
        import pandas as pd

        torch = _torch()
        torch.manual_seed(self.cfg.seed)

        X = self._as_float(X_train)
        self.n_features_in_ = X.shape[1]
        if meta_train is None:
            raise ValueError("PathwaySparseNet needs meta_train with 'study' and 'label'")
        meta = pd.DataFrame(meta_train).reset_index(drop=True)
        labels = meta["label"].astype(str).to_numpy()
        studies = meta["study"].astype(str).to_numpy()
        self.classes_ = np.unique(labels)
        self.study_names_ = np.unique(studies)
        y = np.searchsorted(self.classes_, labels)
        d = np.searchsorted(self.study_names_, studies)

        # Real annotatable ids (e.g. Solyc...) can be injected before fit via
        # ``model.gene_names_ = [...]``; otherwise fall back to positional ids,
        # which is what the synthetic cohorts use.
        gene_names = getattr(self, "gene_names_", None)
        if not gene_names or len(gene_names) != X.shape[1]:
            gene_names = [f"G{i:05d}" for i in range(X.shape[1])]
        self.mask_spec_ = self._resolve_mask(list(gene_names))

        net = self._build(self.mask_spec_, len(self.classes_), len(self.study_names_))
        assert_no_batchnorm(net)
        self.model_ = net.to(self.cfg.device)

        R = self.frontend_.transform(X, meta).astype(np.float64)
        dt = getattr(torch, self.cfg.dtype)
        R_t = torch.tensor(R, dtype=dt, device=self.cfg.device)
        y_t = torch.tensor(y, dtype=torch.long, device=self.cfg.device)
        d_t = torch.tensor(d, dtype=torch.long, device=self.cfg.device)

        opt = torch.optim.AdamW(self.model_.parameters(), lr=self.cfg.lr,
                                weight_decay=self.cfg.weight_decay)
        ce = torch.nn.CrossEntropyLoss(reduction="none")
        n = R.shape[0]
        n_studies = len(self.study_names_)
        q = np.full(n_studies, 1.0 / n_studies)
        gen = torch.Generator().manual_seed(self.cfg.seed)
        self.train_history_ = []

        for epoch in range(self.cfg.epochs):
            self.model_.train()
            perm = torch.randperm(n, generator=gen)
            tot = tot_bio = tot_adv = 0.0
            t = epoch / max(1, self.cfg.epochs - 1)
            lam = self.cfg.lambda_adv_max * (2.0 / (1.0 + np.exp(-10.0 * t)) - 1.0)

            for start in range(0, n, self.cfg.batch_size):
                idx = perm[start:start + self.cfg.batch_size]
                r = R_t[idx]
                if self.cfg.gene_dropout > 0:
                    keep = (torch.rand(r.shape, generator=gen) > self.cfg.gene_dropout).to(dt)
                    r = r * keep / (1.0 - self.cfg.gene_dropout)

                _z, bio, adv, _a = self.model_(r, lam)
                per_sample = ce(bio, y_t[idx])
                if self.cfg.use_group_dro:
                    ids = d[idx.detach().cpu().numpy()]
                    w = torch.tensor(q[ids], dtype=dt, device=self.cfg.device)
                    loss_bio = (per_sample * w).sum() / w.sum()
                else:
                    loss_bio = per_sample.mean()

                if self.cfg.lambda_adv_max > 0:
                    loss_adv = torch.nn.functional.cross_entropy(adv, d_t[idx])
                    loss = loss_bio + lam * loss_adv
                else:
                    loss_adv = torch.zeros((), dtype=dt)
                    loss = loss_bio

                opt.zero_grad()
                loss.backward()
                opt.step()
                # physical sparsity: masked weights are exactly 0.0 after each step
                self.model_.masked.zero_masked_()

                tot += float(loss.detach())
                tot_bio += float(loss_bio.detach())
                tot_adv += float(loss_adv.detach())

            if self.cfg.use_group_dro:
                with torch.no_grad():
                    _z, bio_all, _adv, _a = self.model_(R_t, 0.0)
                    per = ce(bio_all, y_t).detach().cpu().numpy()
                for s in range(n_studies):
                    m = d == s
                    if m.any():
                        q[s] *= np.exp(self.cfg.group_dro_eta * float(per[m].mean()))
                q = q / q.sum()

            self.train_history_.append({
                "epoch": float(epoch), "loss": tot, "bio": tot_bio,
                "adv": tot_adv, "lambda": float(lam),
            })

        self.model_.eval()
        return self

    # ------------------------------------------------------------- inference
    def _embed(self, X: np.ndarray, meta=None) -> np.ndarray:
        torch = _torch()
        X = self._as_float(X)
        self._check_genes(X, self.n_features_in_)
        R = self.frontend_.transform(X, meta).astype(np.float64)
        dt = getattr(torch, self.cfg.dtype)
        with torch.no_grad():
            z = self.model_.embed(torch.tensor(R, dtype=dt, device=self.cfg.device))
        return z.detach().cpu().numpy().astype(np.float64)

    def transform(self, X_test: np.ndarray, meta_test=None) -> np.ndarray:
        if self.model_ is None:
            raise RuntimeError("PathwaySparseNet has not been fitted yet.")
        self.model_.eval()
        return self._embed(X_test, meta_test)

    def predict_proba(self, X_test: np.ndarray) -> np.ndarray:
        torch = _torch()
        if self.model_ is None:
            raise RuntimeError("PathwaySparseNet has not been fitted yet.")
        X = self._as_float(X_test)
        self._check_genes(X, self.n_features_in_)
        R = self.frontend_.transform(X).astype(np.float64)
        dt = getattr(torch, self.cfg.dtype)
        self.model_.eval()
        with torch.no_grad():
            _z, bio, _adv, _a = self.model_(
                torch.tensor(R, dtype=dt, device=self.cfg.device), 0.0)
            p = torch.softmax(bio, dim=1)
        return p.detach().cpu().numpy().astype(np.float64)

    # --------------------------------------------------------- interpretability
    def get_pathway_importances(self) -> dict[str, float] | None:
        """L2 norm of the latent projection weights leaving each pathway node."""
        if self.model_ is None or self.mask_spec_ is None:
            return None
        w = self.model_.to_latent.weight.detach().cpu().numpy()
        n_path = len(self.mask_spec_.pathway_names)
        out: dict[str, float] = {}
        for k, name in enumerate(self.mask_spec_.pathway_names):
            out[name] = float(np.linalg.norm(w[:, k]))
        if self.mask_spec_.n_sink_nodes:
            sink = w[:, n_path:]
            out["__sink_total__"] = float(np.linalg.norm(sink))
        return out


def PathwaySparseDANN(config: PathwaySparseConfig | None = None, **overrides: Any) -> PathwaySparseNet:
    """Plan 2 with the study adversary enabled (``lambda_adv_max`` default 0.20)."""
    if config is None:
        config = PathwaySparseConfig(lambda_adv_max=0.20)
    return PathwaySparseNet(config, **overrides)
