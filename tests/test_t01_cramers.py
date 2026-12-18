"""T24: T01 Cramér's V must include zero-observed contingency cells."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency

from scripts.verify import run_T01_clean_audit as t01


def test_cramers_v_matches_scipy_and_task4_value_0847():
    samples = pd.read_csv(
        t01.CANON / "tomato_samples_clean.csv", dtype=str,
        keep_default_na=False)
    task4_wt = samples.loc[samples["include_for_task4"].eq("True")]
    assert len(task4_wt) == 1126
    pairs = list(zip(task4_wt["canonical_cultivar"], task4_wt["gse"]))

    table = pd.crosstab(task4_wt["canonical_cultivar"], task4_wt["gse"]).to_numpy()
    chi2 = float(chi2_contingency(table, correction=False)[0])
    n = int(table.sum())
    scipy_v = float(np.sqrt(chi2 / (n * (min(table.shape) - 1))))

    got = t01.cramers_v(pairs)
    assert np.isclose(got, scipy_v, atol=1e-12)
    assert round(got, 3) == 0.847
    # The old observed-cells-only implementation gave the superseded 0.822.
    assert abs(got - 0.822) > 0.02
