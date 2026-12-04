"""ADR-010 / 010a: genus-level shrunk conformal recalibration of the sentinel intervals (variant Sg+D).

At target week t, from the pseudo targets of weeks < t only (ADR-008):
  rho_g   = median_i |u_ig| / median_{i,g'} |u_ig'|            robust genus scale
  log tau = w_g log rho_g, shrunk toward 1 (n_g: pseudo cells observed for g)
    ADR-010a (m0 None, primary): w_g = s2_b / (s2_b + V / n_g), s2_b = max(Var_g log rho - mean_g V / n_g, 0)
    ADR-010 (m0 given, descriptive): w_g = n_g / (n_g + m0)
  k_l     = l-quantile of |u_ig| / tau_g over pseudo cells x genera
  interval  +- k_l tau_g sd_g sqrt(f);  density  c_t^2 f T Sigma T, T = diag(tau), c_t refitted on e / tau.
With fewer than MIN_CELLS pseudo cells, tau = 1 and the frozen intervals are used, as in ADR-008.
"""

from __future__ import annotations

import warnings

import numpy as np
from scipy.optimize import minimize_scalar

from . import headroom as H
from .sentinel_calib import LEVELS, MIN_CELLS, frozen_k, t_nll

FLOOR = 1e-6
V_LOG_MEDIAN = 1.36  # n * asymptotic Var(log median |Z|) = 1 / (4 f(m)^2 m^2), m = 0.6745 (ADR-010a)


def genus_tau(u, ok, m0=None):
    """Shrunk robust per-genus scale tau (G,) from |standardised scores| u (n, G) observed where ok, and the
    between-genus variance s2_b (nan for a fixed m0)."""
    n_g = ok.sum(0)
    if not ok.any():
        return np.ones(u.shape[1]), np.nan
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # genera with no observed pseudo cell
        med_g = np.nanmedian(np.where(ok, u, np.nan), axis=0)
    med = max(float(np.median(u[ok])), FLOOR)
    log_rho = np.log(np.maximum(np.nan_to_num(med_g, nan=med), FLOOR) / med)
    has = n_g > 0
    if m0 is not None:
        return np.exp(np.where(has, n_g / (n_g + m0) * log_rho, 0.0)), np.nan
    v = V_LOG_MEDIAN / np.maximum(n_g, 1)
    s2 = max(float(np.var(log_rho[has]) - v[has].mean()), 0.0)
    w = np.where(has, s2 / (s2 + v), 0.0) if s2 > 0 else np.zeros(len(n_g))
    return np.exp(w * log_rho), s2


def intervals_g(e, ok, cells, dt, pseudo, model, gamma, s0, m0=None):
    """As sentinel_calib.intervals with use_s=True, plus the per-genus scale tau (m0 None: empirical Bayes, ADR-010a;
    m0 = inf gives tau = 1, i.e. S+D)."""
    W, d, nu = model["W"], model["d"], model["nu"]
    G = e.shape[1]
    sd = np.sqrt((W ** 2).sum(1) + d)
    pc, pe, pok, pdt = pseudo
    f_t, f_p = s0 * (1 + gamma * (dt - 1)), s0 * (1 + gamma * (pdt - 1))
    ld = H.quad_logdet(np.zeros((1, G)), W, d)[1]
    u = np.abs(pe) / (sd * np.sqrt(f_p)[:, None]) if len(pe) else np.zeros((0, G))
    k0 = frozen_k(nu)
    cov = {lv: np.zeros(e.shape, bool) for lv in LEVELS}
    nll, path, tau, by_week = np.zeros(len(e)), [], np.ones(G), {}
    for t in np.unique(cells[:, 1]):
        sel, pool = cells[:, 1] == t, pc[:, 1] < t
        if pool.sum() >= MIN_CELLS:
            tau, s2 = genus_tau(u[pool], pok[pool], m0)
            uu = (u[pool] / tau)[pok[pool]]
            k = {lv: float(np.quantile(uu, lv)) for lv in LEVELS}
            q_p = H.quad_logdet(pe[pool] / tau, W, d)[0]
            ld_tau = ld + 2 * np.log(tau).sum()  # log|T Sigma T|
            obj = lambda s: t_nll(q_p, ld_tau, G, nu, np.exp(s) * f_p[pool]).sum()
            c2 = float(np.exp(minimize_scalar(obj, bounds=(-3.0, 3.0), method="bounded").x))
        else:
            tau, k, c2, s2 = np.ones(G), k0, 1.0, np.nan
        by_week[int(t)] = tau
        for lv in LEVELS:
            cov[lv][sel] = (np.abs(e[sel]) <= k[lv] * tau * sd * np.sqrt(f_t[sel])[:, None]) & ok[sel]
        q_t = H.quad_logdet(e[sel] / tau, W, d)[0]
        nll[sel] = t_nll(q_t, ld + 2 * np.log(tau).sum(), G, nu, c2 * f_t[sel]) / G
        path.append(dict(week=int(t), pool_cells=int(pool.sum()), c=np.sqrt(c2), sigma2_b=s2, tau_min=float(tau.min()),
                         tau_med=float(np.median(tau)), tau_max=float(tau.max()),
                         **{f"k{int(100 * lv)}": k[lv] for lv in LEVELS}))
    return dict(cov=cov, nll=nll, path=path, tau_last=tau, tau=by_week)
