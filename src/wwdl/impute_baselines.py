"""Statistical estimates of one hidden plant-week (ADR-006). All functions use only cells marked visible.

z: (P, W, G) fold-normalised CLR (NaN where not visible); v: (P, W) visibility for this target; returns (G,).
"""

from __future__ import annotations

import numpy as np

from .baselines import ewma

Q_GRID = (0.01, 0.03, 0.1, 0.3, 1.0)  # state variance per week relative to observation variance 1


def plant_mean(z, v, p, t):
    w = np.flatnonzero(v[p])
    return z[p, w].mean(axis=0) if len(w) else np.zeros(z.shape[2])


def past_ewma(z, v, p, t):
    w = np.flatnonzero(v[p, :t])
    return ewma(z[p, w], 1) if len(w) else np.zeros(z.shape[2])


def neighbours(z, v, p, t):
    """Nearest visible value before and after t (NaN-free: missing side -> the other side, or 0)."""
    before, after = np.flatnonzero(v[p, :t]), t + 1 + np.flatnonzero(v[p, t + 1:])
    G = z.shape[2]
    prev = z[p, before[-1]] if len(before) else None
    nxt = z[p, after[0]] if len(after) else None
    if prev is None and nxt is None:
        return np.zeros(G), np.zeros(G), np.zeros(G)
    prev = nxt if prev is None else prev
    nxt = prev if nxt is None else nxt
    if len(before) and len(after):
        a = (t - before[-1]) / (after[0] - before[-1])
        interp = (1 - a) * prev + a * nxt
    else:
        interp = prev
    return prev, nxt, interp


def _kalman(y, vis, q, smooth):
    """Local level with obs variance 1, state variance q per week. y (W, G); vis (W,). Returns (W, G) estimates
    (smoothed if `smooth`, else one-step predictions) and the one-step predictive MSE on visible weeks."""
    W, G = y.shape
    m, P_ = np.zeros(G), 10.0
    mp, Pp, mf, Pf = np.zeros((W, G)), np.zeros(W), np.zeros((W, G)), np.zeros(W)
    err, n = 0.0, 0
    for t in range(W):
        P_ = P_ + q if t else P_
        mp[t], Pp[t] = m, P_
        if vis[t]:
            if t:
                err += float(np.mean((y[t] - m) ** 2)); n += 1
            k = P_ / (P_ + 1.0)
            m, P_ = m + k * (y[t] - m), (1 - k) * P_
        mf[t], Pf[t] = m, P_
    if not smooth:
        return mp, err / max(n, 1)
    ms = mf.copy()
    for t in range(W - 2, -1, -1):
        c = Pf[t] / Pp[t + 1]
        ms[t] = mf[t] + c * (ms[t + 1] - mp[t + 1])
    return ms, err / max(n, 1)


def local_level(z, v, p, t, smooth):
    """Two-sided smoother (task A) or filter prediction (task B) at week t; q chosen by one-step MSE on p's cells."""
    y = np.nan_to_num(z[p])
    best = min(Q_GRID, key=lambda q: _kalman(y, v[p], q, smooth=False)[1])
    est, _ = _kalman(y, v[p], best, smooth)
    return est[t]


def spatial_means(z, v, cities, p, t):
    """Mean of other plants visible at week t: same city (0 if none) and statewide; plus a same-city indicator."""
    others = v[:, t].copy()
    others[p] = False
    G = z.shape[2]
    same = others & (cities == cities[p])
    city = z[same, t].mean(axis=0) if same.any() else np.zeros(G)
    state = z[others, t].mean(axis=0) if others.any() else np.zeros(G)
    return city, state, float(same.any())


FEATURES = {"A": ["ewma", "prev", "next", "interp", "local_level", "city", "state", "has_city"],
            "B": ["ewma", "prev", "local_level", "city", "state", "has_city"]}


def features(z, v, cities, p, t, task):
    """(G, F) feature matrix for cell (p, t) under the task's visibility v, plus the named simple estimates."""
    prev, nxt, interp = neighbours(z, v, p, t)
    city, state, has_city = spatial_means(z, v, cities, p, t)
    est = dict(plant_mean=plant_mean(z, v, p, t), ewma=past_ewma(z, v, p, t), prev=prev, next=nxt, interp=interp,
               local_level=local_level(z, v, p, t, smooth=(task == "A")), city=city, state=state)
    G = z.shape[2]
    cols = [est[f] if f != "has_city" else np.full(G, has_city) for f in FEATURES[task]]
    return np.stack(cols + [np.ones(G)], axis=1), est


def fit_ridge(X: np.ndarray, y: np.ndarray, lam: float = 1.0) -> np.ndarray:
    """Shared coefficient vector over all rows (cells x genera)."""
    return np.linalg.solve(X.T @ X + lam * np.eye(X.shape[1]), X.T @ y)
