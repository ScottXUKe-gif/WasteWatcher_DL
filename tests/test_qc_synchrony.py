"""ADR-012 tests: decomposition identity and expectations, flag threshold, sign alignment, groups, stratified diff."""

import numpy as np
import pandas as pd

from wwdl import headroom as H
from wwdl import qc_decomp as Q
from wwdl import synchrony as Y


def test_identity_and_expectation():
    rng = np.random.default_rng(0)
    G, K, n = 60, 4, 20000
    W, d = rng.normal(0, 0.5, (G, K)), rng.uniform(0.5, 1.5, G)
    e = rng.normal(size=(n, K)) @ W.T + rng.normal(size=(n, G)) * np.sqrt(d)
    f, par, perp, ep, eq = Q.decompose(e, W, d)
    np.testing.assert_allclose(par + perp, H.quad_logdet(e, W, d)[0], rtol=1e-8)
    assert abs(par.mean() / ep - 1) < 0.03 and abs(perp.mean() / eq - 1) < 0.03


def test_flag_threshold():
    from scipy.stats import chi2, f
    assert np.isclose(Q.flag_threshold(100, np.inf), chi2.ppf(0.99, 100) / 100)
    assert np.isclose(Q.flag_threshold(100, 10.0), 0.8 * f.ppf(0.99, 100, 10))


def test_align_signs():
    W = np.eye(5)[:, :3]
    s, cos = Q.align_signs(W * np.array([1, -1, 1]), W)
    np.testing.assert_array_equal(s, [1, -1, 1]) and np.testing.assert_allclose(cos, 1)


def test_groups_and_stratified_diff():
    tax = pd.DataFrame(dict(domain=["Bacteria", np.nan, np.nan, np.nan, "Archaea"],
                            **{"class": ["x", "Caudoviricetes", "Pisoniviricetes", "Pisoniviricetes", "y"]},
                            genus=["a", "b", "Enterovirus", "c", "d"]))
    assert list(Y.taxon_group(tax, ["Enterovirus"])) == ["Bacteria", "Phage", "Human-virus panel", "Other virus", "Archaea"]
    df = pd.DataFrame(dict(b=[0.1, 0.2, 0.5, 0.0, 0.3, 0.3, 0.3], tier=[0, 0, 0, 1, 1, 1, 1],
                           group=["Bacteria", "Bacteria", "Phage", "Bacteria", "Phage", "Phage", "Phage"]))
    pt = Y.stratified_diff(df, "Phage", B=50)[0]
    assert np.isclose(pt, 0.25 * (0.5 - 0.15) + 0.75 * (0.3 - 0.0))
