"""ADR-008: causal recalibration of the sentinel_v1 predictive intervals.

S: online conformal quantiles of |e| / sd from pseudo targets (visible evaluation cells hidden one at a time and
nowcast with the frozen model), using only weeks before the target week; plus a t maximum-likelihood density scale.
D: covariance factor f = s0 (1 + gamma (dt - 1)), dt = weeks since the plant's last visible week; (gamma, s0) fitted
on the marginal calibration replay residuals only (ADR-008a).
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.stats import norm, t as student

from . import headroom as H
from . import sentinel_masks as S
from . import sentinel_run as R

MIN_CELLS = 20
LEVELS = (0.8, 0.95)


def staleness(visible, cells):
    """Weeks since the plant's last visible week before t, per (p, t)."""
    out = np.empty(len(cells), int)
    for i, (p, t) in enumerate(cells):
        past = np.flatnonzero(visible[p, :t])
        out[i] = t - past[-1] if len(past) else t + 1
    return out


def t_nll(q, logdet, G, nu, scale):
    """Per-row t NLL (matched covariance) with covariance scale * Sigma; scale is per row."""
    return H.t_nll_from(q / scale, logdet + G * np.log(scale), G, nu)


def _residuals(z, V, cities, cells, beta):
    X, _, y = R.cell_set(z, V, cities, cells, "B")
    ok = np.isfinite(y)
    return np.where(ok, y - X @ beta, 0.0), ok


def replay_residuals(clr, obs, cities, scenario, warm_end, cal_end, masks, model, n0):
    """Residuals of the frozen ridge on the calibration replay targets (every phase) and their staleness."""
    _, _, z = R.normalise(clr, obs, warm_end, n0)
    E, DT = [], []
    for ph in range(S.CADENCE.get(scenario, 1)):
        V = S.replay(obs, scenario, warm_end, cal_end, phase=ph, **masks)
        cells = S.targets(obs, V, warm_end, cal_end)
        E.append(_residuals(z, V, cities, cells, model["beta"])[0])
        DT.append(staleness(V, cells))
    return np.concatenate(E), np.concatenate(DT)


def fit_gamma(E, DT, model, guard=0.2, gmax=10.0):
    """(gamma, s0) of the variance factor f = s0 (1 + gamma (dt - 1)) by ML of independent matched-variance t
    marginals of u = e / sd_g (ADR-008a). gamma = 0 if < guard of dt >= 2 or if gamma does not lower the NLL."""
    W, d, nu = model["W"], model["d"], model["nu"]
    u2 = E ** 2 / ((W ** 2).sum(1) + d)

    def nll(log_s0, g):
        f = (np.exp(log_s0) * (1 + g * (DT - 1)))[:, None]
        return float(H.t_nll_from(u2 / f, np.log(f), 1, nu).sum())

    r0 = minimize_scalar(lambda a: nll(a, 0.0), bounds=(-3.0, 3.0), method="bounded")
    if (DT >= 2).mean() < guard:
        return 0.0, float(np.exp(r0.x))
    r = minimize(lambda x: nll(x[0], x[1]), x0=[r0.x, 0.05], bounds=[(-3.0, 3.0), (0.0, gmax)], method="L-BFGS-B")
    if r.fun < r0.fun and r.x[1] > 0:
        return float(r.x[1]), float(np.exp(r.x[0]))
    return 0.0, float(np.exp(r0.x))


def pseudo_targets(clr, obs, cities, cal_end, V, model, n0):
    """Every visible evaluation cell hidden alone and nowcast (task B visibility at its week) by the frozen model."""
    _, _, z = R.normalise(clr, obs, cal_end, n0)
    cells = np.argwhere(V[:, cal_end:]) + np.array([0, cal_end])
    E, OK, DT = [], [], []
    for p, t in cells:
        Vh = V.copy()
        Vh[p, t] = False
        e, ok = _residuals(z, Vh, cities, np.array([[p, t]]), model["beta"])
        E.append(e[0]); OK.append(ok[0]); DT.append(staleness(Vh, [(p, t)])[0])
    G = clr.shape[2]
    if not len(cells):
        return cells.reshape(0, 2), np.zeros((0, G)), np.zeros((0, G), bool), np.zeros(0, int)
    return cells, np.stack(E), np.stack(OK), np.array(DT)


def frozen_k(nu):
    """sentinel_v1 marginal t quantiles (matched covariance)."""
    if not np.isfinite(nu):
        return {lv: norm.ppf(0.5 + lv / 2) for lv in LEVELS}
    return {lv: student.ppf(0.5 + lv / 2, nu) * np.sqrt((nu - 2) / nu) for lv in LEVELS}


def intervals(e, ok, cells, dt, pseudo, model, gamma, use_s, s0=1.0):
    """Coverage (n, G) per level, NLL per genus (z scale) and the k / c path, for one variant.

    pseudo = (cells, E, OK, DT) from pseudo_targets. At target week t only pseudo targets of weeks < t are used.
    Variance factor f = s0 (1 + gamma (dt - 1)) (ADR-008a); frozen / S use gamma = 0, s0 = 1."""
    W, d, nu = model["W"], model["d"], model["nu"]
    G = e.shape[1]
    sd = np.sqrt((W ** 2).sum(1) + d)
    pc, pe, pok, pdt = pseudo
    f_t, f_p = s0 * (1 + gamma * (dt - 1)), s0 * (1 + gamma * (pdt - 1))
    q_t, ld = H.quad_logdet(e, W, d)
    q_p = H.quad_logdet(pe, W, d)[0] if len(pe) else np.zeros(0)
    u = np.abs(pe) / (sd * np.sqrt(f_p)[:, None]) if len(pe) else np.zeros((0, G))
    k0 = frozen_k(nu)
    cov = {lv: np.zeros(e.shape, bool) for lv in LEVELS}
    nll, path = np.zeros(len(e)), []
    for t in np.unique(cells[:, 1]):
        sel, pool = cells[:, 1] == t, pc[:, 1] < t
        if use_s and pool.sum() >= MIN_CELLS:
            uu = u[pool][pok[pool]]
            k = {lv: float(np.quantile(uu, lv)) for lv in LEVELS}
            obj = lambda s: t_nll(q_p[pool], ld, G, nu, np.exp(s) * f_p[pool]).sum()
            c2 = float(np.exp(minimize_scalar(obj, bounds=(-3.0, 3.0), method="bounded").x))
        else:
            k, c2 = k0, 1.0
        for lv in LEVELS:
            cov[lv][sel] = (np.abs(e[sel]) <= k[lv] * sd * np.sqrt(f_t[sel])[:, None]) & ok[sel]
        nll[sel] = t_nll(q_t[sel], ld, G, nu, c2 * f_t[sel]) / G
        path.append(dict(week=int(t), pool_cells=int(pool.sum()), c=np.sqrt(c2), **{f"k{int(100 * lv)}": k[lv] for lv in LEVELS}))
    return dict(cov=cov, nll=nll, path=path)
