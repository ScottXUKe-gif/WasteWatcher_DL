import numpy as np

from wwdl import headroom as H


def test_crps_matches_monte_carlo():
    rng = np.random.default_rng(0)
    x = rng.normal(0.3, 1.7, 400000)
    y = 1.0
    mc = np.abs(x - y).mean() - 0.5 * np.abs(x[:200000] - x[200000:]).mean()
    np.testing.assert_allclose(H.crps_gauss(y, 0.3, 1.7), mc, rtol=0.01)


def test_woodbury_nll_matches_dense():
    rng = np.random.default_rng(1)
    W, d, e = rng.normal(size=(6, 2)), rng.uniform(0.5, 2, 6), rng.normal(size=(3, 6))
    S = W @ W.T + np.diag(d)
    dense = 0.5 * (np.einsum("ni,ij,nj->n", e, np.linalg.inv(S), e) + np.linalg.slogdet(S)[1] + 6 * np.log(2 * np.pi))
    np.testing.assert_allclose(H.gauss_nll(e, W, d), dense)


def _draws(W, d, rng, m=200):
    return H.sample(W, d, rng.standard_normal((m, len(d))), rng.standard_normal((m, 5)))


def test_lowrank_beats_independent_on_factor_data():
    rng = np.random.default_rng(2)
    L = rng.normal(size=(50, 3))
    r = rng.normal(size=(400, 3)) @ L.T + 0.3 * rng.normal(size=(400, 50))
    tr, te = r[:300], r[300:]
    assert H.gauss_nll(te, *H.fit_lowrank(tr, 3)).mean() < H.gauss_nll(te, *H.fit_lowrank(tr, 0)).mean()
    pairs = np.array([(i, j) for i in range(50) for j in range(i + 1, 50)])
    es = {K: np.mean([H.energy_score(e, _draws(*H.fit_lowrank(tr, K), rng)) for e in te]) for K in (0, 3)}
    vs = {K: np.mean([H.variogram_score(e, _draws(*H.fit_lowrank(tr, K), rng), pairs) for e in te]) for K in (0, 3)}
    assert es[3] < es[0] and vs[3] < vs[0]


def test_lowrank_keeps_marginal_variances_and_shrinkage_picks_zero_on_noise():
    rng = np.random.default_rng(4)
    r = rng.normal(size=(60, 300))  # G >> n, no factor structure
    for K, a in [(5, 1.0), (10, 0.5)]:
        W, d = H.fit_lowrank(r, K, a)
        np.testing.assert_allclose((W ** 2).sum(1) + d, H.fit_lowrank(r, 0)[1])
    groups = np.array_split(r, 4)
    assert H.choose_alpha(groups, 10, [0.0, 0.25, 0.5, 1.0]) == 0.0


def test_hetero_recovers_scale_dependence():
    rng = np.random.default_rng(3)
    f = rng.uniform(0, 2, size=(500, 20, 1))
    r = rng.normal(size=(500, 20)) * np.exp(f[..., 0])  # sd grows with the feature
    sd_g = np.ones(20)
    beta = H.fit_hetero(r, np.ones_like(r, bool), np.log(sd_g), f)
    sd = H.predict_hetero_sd(beta, np.log(sd_g), f)
    assert H.crps_gauss(r, 0, sd).mean() < H.crps_gauss(r, 0, np.sqrt((r ** 2).mean())).mean()
    np.testing.assert_allclose(beta[2], 2.0, atol=0.1)  # log var slope = 2 x log sd slope
