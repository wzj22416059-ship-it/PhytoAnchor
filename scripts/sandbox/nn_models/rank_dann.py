"""Plan 1 -- Rank-DANN: single-sample rank front-end + domain-adversarial encoder.

Implements ``RankDANNConfig`` from the frozen ``interface.py``:

    rank (tie-safe, per sample)  ->  MLP 256 -> LayerNorm -> GELU -> Dropout
                                 ->  residual block
                                 ->  Linear(256->64) -> LayerNorm  =>  z
    z -> bio head (cross-entropy or GroupDRO)
    z -> GRL(lambda) -> adversary head (study classification)

``BatchNorm`` is forbidden anywhere: it couples samples across a mini-batch and
would break the ``n = 1`` guarantee. ``assert_no_batchnorm`` is called right
after construction.

Why the rank front-end: it is invariant to any monotone library-wide rescaling,
which is exactly the "same biology measured with a different global offset"
nuisance that destroyed FSQN/ComBat in T07a/T07b. The network therefore starts
from a representation where the cheapest solution is not "learn the study shift".

CLI-less; used by ``run_nn_benchmark.py`` and ``tests/test_nn_no_leakage.py``.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from scripts.sandbox.norm_bench.methods_a import TSPRank, YuGene

from .interface import (
    NeuralDomainNormalizer,
    RankDANNConfig,
    assert_no_batchnorm,
)


def _torch():
    import torch  # noqa: PLC0415

    return torch


def _frontend(name: str):
    if name == "tsp_rank":
        return TSPRank()
    if name == "yugene":
        return YuGene()
    raise ValueError(f"unknown rank_frontend: {name!r}")


class _GRL:
    """Gradient reversal with the Ganin (2016) schedule."""

    @staticmethod
    def make(torch_mod):
        class _Rev(torch_mod.autograd.Function):
            @staticmethod
            def forward(ctx, x, lam):          # noqa: ANN001
                ctx.lam = float(lam)
                return x.view_as(x)

            @staticmethod
            def backward(ctx, grad_output):     # noqa: ANN001
                return grad_output * (-ctx.lam), None

        return _Rev


class _ResidualBlock:
    """x + Dropout(Linear(GELU(LayerNorm(Linear(x))))) exactly as specified."""

    @staticmethod
    def make(torch_mod, dim: int, dropout: float, dtype=None):
        nn = torch_mod.nn

        class _Block(nn.Module):
            def __init__(self) -> None:
                super().__init__()
                self.fc1 = nn.Linear(dim, dim, dtype=dtype)
                self.norm = nn.LayerNorm(dim, dtype=dtype)
                self.act = nn.GELU()
                self.fc2 = nn.Linear(dim, dim, dtype=dtype)
                self.drop = nn.Dropout(dropout)

            def forward(self, x):               # noqa: ANN001
                h = self.fc1(x)
                h = self.norm(h)
                h = self.act(h)
                h = self.fc2(h)
                h = self.drop(h)
                return x + h

        return _Block()


class RankDANN(NeuralDomainNormalizer):
    """Rank-input domain-adversarial encoder (Plan 1)."""

    name = "rank_dann"
    requires_test_batch = False
    requires_pairing = False

    def __init__(self, config: RankDANNConfig | None = None, **overrides: Any) -> None:
        cfg = config or RankDANNConfig()
        if overrides:
            cfg = RankDANNConfig(**{**cfg.__dict__, **overrides})
        super().__init__(**cfg.__dict__)
        self.cfg = cfg
        self.frontend_ = _frontend(cfg.rank_frontend)
        self.n_features_in_: int | None = None
        self.classes_: np.ndarray | None = None
        self.study_names_: np.ndarray | None = None
        self.model_: Any = None
        self.train_history_: list[dict[str, float]] = []

    # ------------------------------------------------------------------ build
    def _build(self, n_features: int, n_classes: int, n_studies: int) -> Any:
        torch = _torch()
        nn = torch.nn
        dt = getattr(torch, self.cfg.dtype)
        cfg = self.cfg
        rev = _GRL.make(torch)
        block = _ResidualBlock.make(torch, cfg.hidden_dim, cfg.dropout, dt)

        class _Net(nn.Module):
            def __init__(self) -> None:
                super().__init__()
                self.encoder = nn.Sequential(
                    nn.Linear(n_features, cfg.hidden_dim, dtype=dt),
                    nn.LayerNorm(cfg.hidden_dim, dtype=dt),
                    nn.GELU(),
                    nn.Dropout(cfg.dropout),
                    block,
                    nn.Linear(cfg.hidden_dim, cfg.latent_dim, dtype=dt),
                    nn.LayerNorm(cfg.latent_dim, dtype=dt),
                )
                self.bio_head = nn.Linear(cfg.latent_dim, n_classes, dtype=dt)
                self.adv_head = nn.Sequential(
                    nn.Linear(cfg.latent_dim, cfg.latent_dim, dtype=dt),
                    nn.GELU(),
                    nn.Linear(cfg.latent_dim, n_studies, dtype=dt),
                )
                self._rev = rev

            def embed(self, r):                  # noqa: ANN001
                return self.encoder(r)

            def forward(self, r, lam: float = 0.0):   # noqa: ANN001
                z = self.encoder(r)
                bio = self.bio_head(z)
                adv = self.adv_head(self._rev.apply(z, lam))
                return z, bio, adv

        net = _Net()
        return net

    # -------------------------------------------------------------------- fit
    def fit(self, X_train: np.ndarray, meta_train=None) -> "RankDANN":
        import pandas as pd

        torch = _torch()
        torch.manual_seed(self.cfg.seed)
        torch.use_deterministic_algorithms(False)

        X = self._as_float(X_train)
        self.n_features_in_ = X.shape[1]

        if meta_train is None:
            raise ValueError("RankDANN needs meta_train with 'study' and 'label'")
        meta = pd.DataFrame(meta_train).reset_index(drop=True)
        labels = meta["label"].astype(str).to_numpy()
        studies = meta["study"].astype(str).to_numpy()
        self.classes_ = np.unique(labels)
        self.study_names_ = np.unique(studies)

        y = np.searchsorted(self.classes_, labels)
        d = np.searchsorted(self.study_names_, studies)

        net = self._build(X.shape[1], len(self.classes_), len(self.study_names_))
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
        q = np.full(n_studies, 1.0 / n_studies)      # GroupDRO weights
        gen = torch.Generator().manual_seed(self.cfg.seed)
        self.train_history_ = []

        for epoch in range(self.cfg.epochs):
            self.model_.train()
            perm = torch.randperm(n, generator=gen)
            tot, tot_adv, tot_bio = 0.0, 0.0, 0.0
            t = epoch / max(1, self.cfg.epochs - 1)
            lam = self.cfg.lambda_adv_max * (2.0 / (1.0 + np.exp(-10.0 * t)) - 1.0)

            for start in range(0, n, self.cfg.batch_size):
                idx = perm[start:start + self.cfg.batch_size]
                r = R_t[idx]
                # --- Stochastic Gene-Dropout: train() only
                if self.cfg.gene_dropout > 0:
                    keep = (torch.rand(r.shape, generator=gen) > self.cfg.gene_dropout).to(dt)
                    r = r * keep / (1.0 - self.cfg.gene_dropout)

                z, bio, adv = self.model_(r, lam)
                per_sample = ce(bio, y_t[idx])

                if self.cfg.use_group_dro:
                    # worst-study reweighting inside the mini-batch
                    ids = d[idx.detach().cpu().numpy()]
                    w = torch.tensor(q[ids], dtype=dt, device=self.cfg.device)
                    loss_bio = (per_sample * w).sum() / w.sum()
                else:
                    loss_bio = per_sample.mean()

                loss_adv = torch.nn.functional.cross_entropy(adv, d_t[idx])
                loss = loss_bio + lam * loss_adv

                opt.zero_grad()
                loss.backward()
                opt.step()

                tot += float(loss.detach())
                tot_bio += float(loss_bio.detach())
                tot_adv += float(loss_adv.detach())

            if self.cfg.use_group_dro:
                # exponential update of the per-study weights (Sagawa 2020)
                with torch.no_grad():
                    _, bio_all, _ = self.model_(R_t, 0.0)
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

    # -------------------------------------------------------------- inference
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
            raise RuntimeError("RankDANN has not been fitted yet.")
        self.model_.eval()
        return self._embed(X_test, meta_test)

    def predict_proba(self, X_test: np.ndarray) -> np.ndarray:
        torch = _torch()
        if self.model_ is None:
            raise RuntimeError("RankDANN has not been fitted yet.")
        X = self._as_float(X_test)
        self._check_genes(X, self.n_features_in_)
        R = self.frontend_.transform(X).astype(np.float64)
        dt = getattr(torch, self.cfg.dtype)
        self.model_.eval()
        with torch.no_grad():
            _, bio, _ = self.model_(torch.tensor(R, dtype=dt, device=self.cfg.device), 0.0)
            p = torch.softmax(bio, dim=1)
        return p.detach().cpu().numpy().astype(np.float64)
