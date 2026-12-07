"""Synthetic multi-study cohort that reproduces the PhytoAnchor failure geometry.

The simulation is built to stress *exactly* the pathology documented in
``docs/01_methodology_literature_survey_verified.md``:

* **study x label confounding** -- Cramer's V is tuned to a target (default 0.82,
  the tomato figure), so "which study" almost gives away "which genotype";
* **protocol shift** -- a fixed 10 % of genes carry a per-study multiplicative
  offset, mimicking library-protocol artefacts;
* **zero sample overlap** -- studies never share samples, so leave-one-study-out
  is a genuine generalisation test rather than a memorisation test.

Genotypes are shared across studies (otherwise a held-out study would contain
classes the classifier has never seen and macro-F1 would be undefined), but the
*proportions* differ strongly, which is what creates the confound.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

GENOTYPES = ["M82", "Moneymaker", "Micro-Tom", "Ailsa Craig", "Heinz 1706", "LA1589"]


def cramers_v(study: pd.Series, label: pd.Series) -> float:
    """Cramer's V between two categorical vectors (bias-uncorrected)."""
    ct = pd.crosstab(study, label)
    if ct.shape[0] < 2 or ct.shape[1] < 2:
        return 0.0
    obs = ct.to_numpy(dtype=float)
    n = obs.sum()
    exp = np.outer(obs.sum(1), obs.sum(0)) / n
    chi2 = float(((obs - exp) ** 2 / np.where(exp == 0, np.nan, exp)).sum())
    return float(np.sqrt(chi2 / (n * (min(ct.shape) - 1))))


@dataclass
class SimulatedCohort:
    """Container for one simulated cohort."""

    X: np.ndarray                 # (n_samples, n_genes), TPM-like, positive
    meta: pd.DataFrame            # study / label / platform / sample_id
    n_genes: int
    target_v: float
    achieved_v: float
    protocol_genes: np.ndarray = field(repr=False, default_factory=lambda: np.array([], int))

    def __post_init__(self) -> None:
        assert self.X.shape[0] == len(self.meta)
        assert self.meta["label"].notna().all()

    @property
    def studies(self) -> list[str]:
        return list(self.meta["study"].unique())

    def describe(self) -> str:
        ct = pd.crosstab(self.meta["study"], self.meta["label"])
        lines = [
            f"samples={len(self.meta)}  genes={self.n_genes}  studies={len(self.studies)}",
            f"Cramer's V = {self.achieved_v:.3f} (target {self.target_v:.2f})",
            f"genes carrying protocol shift = {len(self.protocol_genes)} "
            f"({100 * len(self.protocol_genes) / self.n_genes:.0f}%)",
            "",
            ct.to_string(),
        ]
        return "\n".join(lines)


def _build_label_assignment(
    studies: list[str],
    genotypes: list[str],
) -> dict[str, np.ndarray]:
    """Give every study a dominant genotype plus a secondary one."""
    # each study gets a primary genotype, cycled so every genotype leads >= once
    primary = [genotypes[i % len(genotypes)] for i in range(len(studies))]
    secondary = [genotypes[(i + 3) % len(genotypes)] for i in range(len(studies))]
    return {"primary": np.asarray(primary), "secondary": np.asarray(secondary)}


def simulate_cohort(
    n_genes: int = 2000,
    n_studies: int = 8,
    n_per_study: tuple[int, int] = (55, 85),
    genotypes: list[str] | None = None,
    target_v: float = 0.82,
    protocol_shift_frac: float = 0.10,
    protocol_shift_log2: float = 0.75,
    global_protocol_log2: float = 0.1375,
    marker_frac: float = 0.10,
    genotype_effect_sd: float = 0.50,
    noise_sd: float = 0.55,
    study_gene_effect_sd: float = 0.30,
    seed: int = 2026,
) -> SimulatedCohort:
    """Generate a confounded, zero-overlap multi-study cohort.

    Two distinct artefacts are injected, because they defeat different families
    of normaliser:

    ``global_protocol_log2`` (default ``log2(1.1)`` = a 10 % shift)
        applied to *every* gene of a study **after** library-size normalisation.
        Rank-based single-sample methods are invariant to it; ``log2`` baselines
        are not.

    ``protocol_shift_frac`` of genes get an additional gene-specific offset.
        No method can recover this without the true protocol labels -- it is
        irreducible noise and keeps the ceiling below 1.0.
    """
    rng = np.random.default_rng(seed)
    genotypes = list(genotypes or GENOTYPES)
    studies = [f"GSE{91000 + i}" for i in range(n_studies)]

    # ---- solve for the label concentration that hits the target Cramer's V
    lo, hi = 0.50, 0.995
    best = None
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        v = _simulate_v_only(studies, genotypes, mid, seed)
        if best is None or abs(v - target_v) < abs(best[1] - target_v):
            best = (mid, v)
        if v < target_v:
            lo = mid
        else:
            hi = mid
    primary_share = best[0]

    # ---- assign labels
    assign = _build_label_assignment(studies, genotypes)
    rows = []
    for si, study in enumerate(studies):
        n_s = int(rng.integers(n_per_study[0], n_per_study[1] + 1))
        prim, sec = assign["primary"][si], assign["secondary"][si]
        n_prim = int(round(n_s * primary_share))
        labels = np.array([prim] * n_prim + [sec] * (n_s - n_prim), dtype=object)
        rng.shuffle(labels)
        for j in range(n_s):
            rows.append(
                {"study": study, "label": labels[j], "platform": f"PF{si % 3}",
                 "sample_id": f"{study}_{j:03d}"}
            )
    meta = pd.DataFrame(rows)

    # ---- gene-level parameters
    base = rng.normal(5.0, 1.0, size=n_genes)                      # log2 baseline
    marker = rng.random(n_genes) < marker_frac
    geno_effect = np.zeros((n_genes, len(genotypes)))
    geno_effect[marker] = rng.normal(0, genotype_effect_sd, size=(marker.sum(), len(genotypes)))

    # ---- gene-specific protocol shift: a fixed subset of genes, per study
    n_proto = max(1, int(round(protocol_shift_frac * n_genes)))
    protocol_genes = rng.choice(n_genes, size=n_proto, replace=False)
    proto = np.zeros((n_genes, n_studies))
    proto[protocol_genes] = rng.choice([-1.0, 1.0], size=(n_proto, n_studies)) * protocol_shift_log2

    gi = {g: i for i, g in enumerate(genotypes)}
    si_map = {s: i for i, s in enumerate(studies)}

    # ---- per-gene, per-study batch effect: the thing that makes the
    #      study x genotype confound lethal (a study's samples all share it)
    study_gene = rng.normal(0, study_gene_effect_sd, size=(n_genes, n_studies))

    logX = np.empty((len(meta), n_genes))
    for r in range(len(meta)):
        study = meta.at[r, "study"]; label = meta.at[r, "label"]
        s, g = si_map[study], gi[label]
        logX[r] = base + geno_effect[:, g] + proto[:, s] + study_gene[:, s]
    logX += rng.normal(0, noise_sd, size=logX.shape)

    X = np.power(2.0, logX)
    X = np.clip(X, 1e-3, None)
    X = X / X.sum(axis=1, keepdims=True) * 1e6        # library-size normalisation

    # ---- global protocol offset applied AFTER normalisation, so it is not
    #      silently cancelled by the line above
    if global_protocol_log2:
        g_shift = rng.integers(-1, 2, size=n_studies) * global_protocol_log2  # {-1,0,+1}
        for r in range(len(meta)):
            X[r] *= 2.0 ** g_shift[si_map[meta.at[r, "study"]]]

    return SimulatedCohort(
        X=X,
        meta=meta,
        n_genes=n_genes,
        target_v=target_v,
        achieved_v=cramers_v(meta["study"], meta["label"]),
        protocol_genes=protocol_genes,
    )


def _simulate_v_only(
    studies: list[str],
    genotypes: list[str],
    primary_share: float,
    seed: int,
) -> float:
    """Cheap Cramer's V estimate for the concentration search (labels only)."""
    assign = _build_label_assignment(studies, genotypes)
    st, lab = [], []
    for si, study in enumerate(studies):
        n_s = 70
        n_prim = int(round(n_s * primary_share))
        st += [study] * n_s
        lab += [assign["primary"][si]] * n_prim + [assign["secondary"][si]] * (n_s - n_prim)
    return cramers_v(pd.Series(st), pd.Series(lab))
