import importlib.util
from pathlib import Path

import numpy as np

from wwdl import cond_joint as CJ
from wwdl import headroom as H
from wwdl.impute_data import assign_folds, holdout_cells, make_fold
from wwdl.toy_panel import make_toy

spec = importlib.util.spec_from_file_location("rh3", Path(__file__).parents[1] / "scripts/run_headroom_v3.py")
rh3 = importlib.util.module_from_spec(spec); spec.loader.exec_module(rh3)
CFG = dict(K=3, alpha_grid=[0.0, 0.5, 1.0], nu_grid=[4, 10, float("inf")], lambda_grid=[1, 100], inner_folds=3)


def test_hidden_cells_do_not_change_anything_fitted_or_used_at_test_time():
    panel, _ = make_toy("both", 0, P_cities=(2, 3), W=24, G=15)
    cells = holdout_cells(panel.obs); fid = assign_folds(cells, 5, 0)
    clr2 = panel.clr.copy()
    test = cells[fid == 1]
    clr2[test[:, 0], test[:, 1]] += 50.0
    for task in "AB":
        a = rh3.fold_task(make_fold(panel.clr, panel.obs, cells, fid, 1), panel.cities, task)
        b = rh3.fold_task(make_fold(clr2, panel.obs, cells, fid, 1), panel.cities, task)
        for key in ("r_tr", "F_tr", "F_te"):
            np.testing.assert_allclose(a[key], b[key])
        Ma, Mb = CJ.fit_models(a["r_tr"], a["F_tr"], CFG, 0), CJ.fit_models(b["r_tr"], b["F_tr"], CFG, 0)
        pa, pb = CJ.predictive(Ma, a["F_te"]), CJ.predictive(Mb, b["F_te"])
        for name in pa:
            for x, y in zip(pa[name][:4], pb[name][:4]):
                np.testing.assert_allclose(x, y)


def test_t_nll_tends_to_gaussian_and_t_draws_match_covariance():
    rng = np.random.default_rng(0)
    W, d, e = rng.normal(size=(8, 2)), rng.uniform(0.5, 2, 8), rng.normal(size=(4, 8))
    q, ld = H.quad_logdet(e, W, d)
    np.testing.assert_allclose(H.t_nll_from(q, ld, 8, 1e7), H.gauss_nll(e, W, d), rtol=1e-4)
    m = 200000
    x = CJ.draws(np.zeros(8), 1.0, W, d, 6.0, rng.standard_normal((m, 8)), rng.standard_normal((m, 2)), rng.uniform(size=m))
    np.testing.assert_allclose(np.cov(x.T), W @ W.T + np.diag(d), atol=0.12)


def test_conditional_mean_recovers_a_shared_factor_and_nu_prefers_heavy_tails():
    rng = np.random.default_rng(1)
    n, G = 600, 40
    L = np.linalg.qr(rng.normal(size=(G, 3)))[0] * 4
    f = rng.normal(size=(n, 3))
    F_raw = f @ L.T / 4 + 0.1 * rng.normal(size=(n, G))       # other plants see the same factor
    scale = np.sqrt(3 / rng.chisquare(5, n))[:, None]          # heavy-tailed sample-level noise
    r = f @ L.T + 0.5 * rng.normal(size=(n, G)) * scale
    M = CJ.fit_models(r[:400], F_raw[:400], dict(CFG, K=3), 0)
    pr = CJ.predictive(M, F_raw[400:])
    e = r[400:]
    assert CJ.nll(e, *pr["t_lr_cmean"]).mean() < CJ.nll(e, *pr["t_lr"]).mean()
    assert ((e - pr["t_lr_cmean"][0]) ** 2).mean() < (e ** 2).mean()
    assert np.isfinite(M["nu"]) and M["nu"] <= 10
