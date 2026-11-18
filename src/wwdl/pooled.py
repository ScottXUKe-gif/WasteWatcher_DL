"""Models that use several plants: shrunk EWMA, pooled AR, cross-plant AR.

All take a History (z units) and a horizon h and return (P, G) z-unit forecasts.
"""

from __future__ import annotations

import numpy as np

from .baselines import DEFAULT_LAMBDA, LAMBDA_GRID, MIN_PAIRS, ewma
from .splits import inner_origins

W_GRID = (0.0, 0.25, 0.5, 0.75, 1.0)


def _inner(T: int, h: int) -> list[int]:
    return [o for o in inner_origins(T, h) if o - h - 2 >= MIN_PAIRS]


def ewma_all(zf: np.ndarray) -> np.ndarray:
    return np.stack([ewma(zf[p], 1) for p in range(zf.shape[0])])


def group_mean(values: np.ndarray, cities: np.ndarray, usable: np.ndarray, loo: bool) -> np.ndarray:
    """Mean over usable plants of the same city (statewide if the city has no other usable plant).

    loo=True leaves the plant itself out. values: (P, ...).
    """
    out = np.zeros_like(values)
    state = values[usable]
    for p in range(len(values)):
        same = usable & (cities == cities[p])
        if loo:
            same = same.copy(); same[p] = False
        if same.sum() >= 1:
            out[p] = values[same].mean(axis=0)
        else:
            others = usable.copy(); others[p] = False if loo else others[p]
            out[p] = values[others].mean(axis=0) if others.any() else 0.0
    return out


def shrunk_ewma(zf, h, cities, usable):
    def pred(z, w):
        e = ewma_all(z)
        return w * e + (1 - w) * group_mean(e, cities, usable, loo=False)

    origins = _inner(zf.shape[1], h)
    if origins:
        err = {w: sum(np.mean((pred(zf[:, :o], w) - zf[:, o + h - 1])[usable] ** 2) for o in origins) for w in W_GRID}
        w = min(err, key=err.get)
    else:
        w = 1.0
    return pred(zf, w)


def _features(zf, cities, usable, p_lags: int, cross: bool):
    """Per-plant feature stack (P, T, F, G): own lags (+ city/state leave-one-out means)."""
    P, T, G = zf.shape
    feats = [np.roll(zf, j, axis=1) for j in range(p_lags)]  # lag j at index t = z[t-j]
    if cross:
        feats.append(np.stack([group_mean(zf[:, t], cities, usable, loo=True) * _has_city(cities, usable)[:, None]
                               for t in range(T)], axis=1))
        feats.append(np.stack([_state_loo(zf[:, t], usable) for t in range(T)], axis=1))
    feats.append(np.ones((P, T, G)))
    return np.stack(feats, axis=2)


def _has_city(cities, usable):
    return np.array([(usable & (cities == c)).sum() - int(usable[p]) >= 1 for p, c in enumerate(cities)], dtype=float)


def _state_loo(v, usable):
    tot, n = v[usable].sum(axis=0), usable.sum()
    return np.stack([(tot - v[p] * usable[p]) / max(n - usable[p], 1) for p in range(len(v))])


def _fit_predict(zf, h, cities, usable, p_lags, cross, scope, lam):
    Fz = _features(zf, cities, usable, p_lags, cross)
    t_idx = np.arange(p_lags - 1, zf.shape[1] - h)
    X = Fz[usable][:, t_idx]  # (Pu, n, F, G)
    y = zf[usable][:, t_idx + h]  # (Pu, n, G)
    Fdim = X.shape[2]
    if scope == "genus":
        X = X.reshape(-1, Fdim, X.shape[-1])
        y = y.reshape(-1, y.shape[-1])
        Gm = np.einsum("nfg,nkg->gfk", X, X) + lam * np.eye(Fdim)[None]
        beta = np.linalg.solve(Gm, np.einsum("nfg,ng->gf", X, y)[..., None])[..., 0]  # (G, F)
        return np.einsum("pfg,gf->pg", Fz[:, -1], beta)
    Xg = np.moveaxis(X, 2, -1).reshape(-1, Fdim)
    beta = np.linalg.solve(Xg.T @ Xg + lam * np.eye(Fdim), Xg.T @ y.reshape(-1))
    return np.einsum("pfg,f->pg", Fz[:, -1], beta)


def pooled_ar(zf, h, cities, usable, p_lags=2, cross=False, scope="genus"):
    origins = _inner(zf.shape[1], h)
    lam = DEFAULT_LAMBDA
    if origins:
        err = {l: sum(np.mean((_fit_predict(zf[:, :o], h, cities, usable, p_lags, cross, scope, l)
                               - zf[:, o + h - 1])[usable] ** 2) for o in origins) for l in LAMBDA_GRID}
        lam = min(err, key=err.get)
    return _fit_predict(zf, h, cities, usable, p_lags, cross, scope, lam)
