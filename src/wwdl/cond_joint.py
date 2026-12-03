"""Joint (cross-genus) predictive distributions around ridge_combo, fitted inside one fold (headroom probe v3).

Everything is fitted on the fold's visible pseudo targets (leave-week-out normalised, ADR-006a) and applied to
the fold's hidden test cells, so no test value and no other fold is used. Models, all on r = y - ridge_combo:
  indep                 N(0, diag v)
  gauss_lr              N(0, W W^T + D), K factors shrunk by alpha, marginal variances = v
  t_lr                  multivariate t with the same covariance, nu chosen on the training cells
  t_lr_cmean            + conditional factor mean from other plants' same-week innovations (K x K ridge)
  t_lr_cmean_diag       + the same, factor by factor (2K parameters)
  t_lr_cscale           + conditional factor scale from the size of those innovations
  t_lr_cmean_cscale     both
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import minimize

from . import headroom as H
from .impute_baselines import local_level


def innovations(fold, task):
    """(P, W, G) z[q, t] - local level of q at t with (q, t) itself hidden (A: smoother, B: past-only filter)."""
    P, W, G = fold.z.shape
    U = np.full((P, W, G), np.nan)
    for q in range(P):
        for t in np.flatnonzero(fold.visible[q]):
            v = fold.visible.copy()
            v[q, t] = False
            if task == "B":
                v[q, t:] = False
            U[q, t] = fold.z[q, t] - local_level(fold.z, v, q, t, smooth=(task == "A"))
    return U


def other_mean(U, visible, cells):
    """(n, G) mean innovation of the other plants visible in the same week (0 if none), and their count."""
    out, cnt = np.zeros((len(cells), U.shape[2])), np.zeros(len(cells))
    for i, (p, t) in enumerate(cells):
        m = visible[:, t].copy()
        m[p] = False
        if m.any():
            out[i], cnt[i] = U[m, t].mean(0), m.sum()
    return out, cnt


def _groups(n, k, seed):
    return np.random.default_rng(seed).permutation(n) % k


def fit_cmean(F, S, grid, gid):
    """Ridge from projected innovations F (n, K) to factor scores S (n, K); lambda by inner CV. Returns B, lambda."""
    X = np.c_[F, np.ones(len(F))]
    solve = lambda X_, S_, lam: np.linalg.solve(X_.T @ X_ + lam * np.eye(X_.shape[1]), X_.T @ S_)  # noqa: E731
    err = {lam: sum(((X[gid == g] @ solve(X[gid != g], S[gid != g], lam) - S[gid == g]) ** 2).sum()
                    for g in np.unique(gid)) for lam in grid}
    lam = min(err, key=err.get)
    return solve(X, S, lam), lam


def fit_cmean_diag(F, S, grid, gid):
    """Factor-by-factor ridge s_k = a_k + b_k f_k (2K parameters); one lambda by inner CV. Returns (2, K), lambda."""
    def solve(F_, S_, lam):
        fc, sc = F_ - F_.mean(0), S_ - S_.mean(0)
        b = (fc * sc).sum(0) / ((fc ** 2).sum(0) + lam)
        return np.vstack([S_.mean(0) - b * F_.mean(0), b])
    pred = lambda C, F_: C[0] + C[1] * F_  # noqa: E731
    err = {lam: sum(((pred(solve(F[gid != g], S[gid != g], lam), F[gid == g]) - S[gid == g]) ** 2).sum()
                    for g in np.unique(gid)) for lam in grid}
    lam = min(err, key=err.get)
    return solve(F, S, lam), lam


def fit_cscale(h, e, K):
    """ML for factor-scale c_i = exp(g0 + g1 h_i): energy e_i = mean_k s_ik^2 / lambda_k ~ c_i chi2_K / K."""
    def f(g):
        lc = g[0] + g[1] * h
        return np.mean(lc + e * np.exp(-lc)) * K / 2
    return minimize(f, np.zeros(2), method="L-BFGS-B").x


def choose_nu(groups, W_fit, grid):
    """Degrees of freedom by inner leave-one-group-out t NLL (covariance refitted without the held group)."""
    def inner(nu):
        tot = 0.0
        for i, g in enumerate(groups):
            W, d = W_fit(np.concatenate([h for j, h in enumerate(groups) if j != i]))
            q, ld = H.quad_logdet(g, W, d)
            tot += H.t_nll_from(q, ld, g.shape[1], nu).sum()
        return tot
    return min(grid, key=inner)


def fit_models(r, F_raw, cfg, seed):
    """Fit every model on training residuals r (n, G) and other-plant innovations F_raw (n, G)."""
    K, G = cfg["K"], r.shape[1]
    gid = _groups(len(r), cfg["inner_folds"], seed)
    groups = [r[gid == g] for g in range(cfg["inner_folds"])]
    alpha = H.choose_alpha(groups, K, cfg["alpha_grid"])
    W, d = H.fit_lowrank(r, K, alpha)
    nu = choose_nu(groups, lambda x: H.fit_lowrank(x, K, alpha), [float(x) for x in cfg["nu_grid"]])
    V = np.linalg.svd(r, full_matrices=False)[2][:K].T  # (G, K) factor directions
    B, lam_b = fit_cmean(F_raw @ V, r @ V, cfg["lambda_grid"], gid)
    m_tr = np.c_[F_raw @ V, np.ones(len(r))] @ B @ V.T
    Wc, dc = H.fit_lowrank(r - m_tr, K, alpha)  # covariance around the conditional mean
    Cd, lam_d = fit_cmean_diag(F_raw @ V, r @ V, cfg["lambda_grid"], gid)
    Wd, dd = H.fit_lowrank(r - (Cd[0] + Cd[1] * (F_raw @ V)) @ V.T, K, alpha)
    h = np.log(np.mean((F_raw @ V) ** 2, axis=1) + 1e-3)
    lam = ((r @ V) ** 2).mean(0)
    gam = fit_cscale(h, ((r @ V) ** 2 / lam).mean(1), K)
    lam_c = (((r - m_tr) @ V) ** 2).mean(0)
    gam_c = fit_cscale(h, (((r - m_tr) @ V) ** 2 / lam_c).mean(1), K)
    return dict(K=K, alpha=alpha, nu=nu, V=V, B=B, lam_b=lam_b, Cd=Cd, lam_d=lam_d, Wd=Wd, dd=dd, W=W, d=d, Wc=Wc, dc=dc, gam=gam, gam_c=gam_c,
                v=(r ** 2).mean(0) + 1e-4, G=G)


def predictive(M, F_raw):
    """Per model: mean (n, G), per-cell factor scale (n,) and (W, d, nu)."""
    n = len(F_raw)
    Fp = F_raw @ M["V"]
    mean = np.c_[Fp, np.ones(n)] @ M["B"] @ M["V"].T
    mean_d = (M["Cd"][0] + M["Cd"][1] * Fp) @ M["V"].T
    h = np.log(np.mean(Fp ** 2, axis=1) + 1e-3)
    zero, one, inf = np.zeros((n, M["G"])), np.ones(n), np.inf
    sc, scc = np.exp(M["gam"][0] + M["gam"][1] * h), np.exp(M["gam_c"][0] + M["gam_c"][1] * h)
    return {"indep": (zero, one, np.zeros((M["G"], 0)), M["v"], inf),
            "gauss_lr": (zero, one, M["W"], M["d"], inf),
            "t_lr": (zero, one, M["W"], M["d"], M["nu"]),
            "t_lr_cmean": (mean, one, M["Wc"], M["dc"], M["nu"]),
            "t_lr_cmean_diag": (mean_d, one, M["Wd"], M["dd"], M["nu"]),
            "t_lr_cscale": (zero, sc, M["W"], M["d"], M["nu"]),
            "t_lr_cmean_cscale": (mean, scc, M["Wc"], M["dc"], M["nu"])}


def nll(e, mean, scale, W, d, nu):
    """Per-cell NLL of residuals e under one predictive (factor block scaled per cell)."""
    if np.all(scale == 1):
        q, ld = H.quad_logdet(e - mean, W, d)
        return H.t_nll_from(q, ld, e.shape[1], nu)
    out = np.empty(len(e))
    for i in range(len(e)):
        q, ld = H.quad_logdet((e[i] - mean[i])[None], W * np.sqrt(scale[i]), d)
        out[i] = H.t_nll_from(q, ld, e.shape[1], nu)[0]
    return out


def draws(mean_i, scale_i, W, d, nu, zd, zf, chi):
    """(m, G) draws for one cell from shared normals zd, zf and shared chi2(1..) uniforms (CRN)."""
    x = H.sample(W * np.sqrt(scale_i), d, zd, zf)
    if np.isfinite(nu):
        from scipy.stats import chi2
        x = x * np.sqrt((nu - 2) / chi2.ppf(chi, nu))[:, None]
    return mean_i + x
