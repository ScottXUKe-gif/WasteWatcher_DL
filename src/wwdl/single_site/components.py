"""Classical per-taxon forecast components on the CLR simplex.

Every function consumes only history z[0..t] (rows = observations, columns = taxa,
each row centered to zero mean) and never accesses future target z[t+1].
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass

import numpy as np


def project(values: np.ndarray) -> np.ndarray:
    """Orthogonal projection onto the zero-sum CLR subspace."""
    values = np.asarray(values, dtype=float)
    return values - values.mean(axis=-1, keepdims=True)


@dataclass(frozen=True)
class ARStats:
    """Centered sufficient statistics of lag-one transitions (x = z[v-1], y = z[v])."""

    origin: int
    n: int
    xm: np.ndarray
    ym: np.ndarray
    sxx: np.ndarray
    sxy: np.ndarray
    syy: np.ndarray


def ar_statistics(z: np.ndarray, first_transition: int = 4, first_origin: int = 12) -> Iterator[ARStats]:
    """Online (Welford) transition statistics for origins first_origin..T-1."""
    x, y = z[first_transition:first_origin], z[first_transition + 1 : first_origin + 1]
    xm, ym = x.mean(axis=0), y.mean(axis=0)
    dx, dy = x - xm, y - ym
    sxx, sxy, syy = (dx * dx).sum(axis=0), (dx * dy).sum(axis=0), (dy * dy).sum(axis=0)
    n = first_origin - first_transition
    for origin in range(first_origin, len(z)):
        if origin > first_origin:
            xx, yy = z[origin - 1], z[origin]
            n += 1
            dx, dy = xx - xm, yy - ym
            xm = xm + dx / n
            ym = ym + dy / n
            sxx = sxx + dx * (xx - xm)
            sxy = sxy + dx * (yy - ym)
            syy = syy + dy * (yy - ym)
        yield ARStats(origin, n, xm, ym, np.maximum(sxx, 0.0), sxy, np.maximum(syy, 0.0))


def pooled_slopes(s: ARStats) -> tuple[float, float]:
    """Return (within-taxon pooled slope, across-taxon level-pooled slope)."""
    den = float(s.sxx.sum())
    within = float(s.sxy.sum() / den) if den > 1e-15 else 0.0
    mx, my = s.xm - s.xm.mean(), s.ym - s.ym.mean()
    den = float(s.sxx.sum() + s.n * np.dot(mx, mx))
    across = float((s.sxy.sum() + s.n * np.dot(mx, my)) / den) if den > 1e-15 else 0.0
    return within, across


def shrunk_slopes(s: ARStats, k: float, centered: bool, clip: float = 0.98) -> dict:
    """Empirical-Bayes shrunk AR(1) slopes toward within- or across-taxon pooled target."""
    raw = np.divide(s.sxy, s.sxx, out=np.zeros_like(s.sxy), where=s.sxx > 1e-15)
    within, across = pooled_slopes(s)
    weight = s.n / (s.n + k)
    shrunk = weight * raw + (1.0 - weight) * (within if centered else across)
    beta = np.clip(shrunk, -clip, clip)
    return {
        "raw": raw,
        "beta": beta,
        "within_target": within,
        "historical_target": across,
        "clipped_fraction": float(np.mean(shrunk != beta)),
    }


def shrunk_ar(s: ARStats, current: np.ndarray, k: float, centered: bool, clip: float = 0.98) -> tuple[np.ndarray, dict]:
    """Projected one-step AR(1) forecast with shrunk_slopes."""
    sl = shrunk_slopes(s, k, centered, clip)
    beta = sl["beta"]
    prediction = project(s.ym - beta * s.xm + beta * current)
    return prediction, {key: sl[key] for key in ("within_target", "historical_target", "clipped_fraction")}


def ridge_ar(s: ARStats, current: np.ndarray, ridge_lambda: float, clip: float = 0.98) -> tuple[np.ndarray, dict]:
    """AR(1) slope with ridge shrinkage toward 0 scaled by partially pooled variance."""
    marginal = np.maximum(s.syy / (s.n - 1), 0.0)
    pooled = float(np.median(marginal))
    scale = np.maximum(0.5 * marginal + 0.5 * pooled, 1e-8)
    raw = s.sxy / (s.sxx + ridge_lambda * scale)
    beta = np.clip(raw, -clip, clip)
    prediction = project(s.ym - beta * s.xm + beta * current)
    return prediction, {"clipped_fraction": float(np.mean(raw != beta)), "pooled_working_variance": pooled}


def local_level_states(z: np.ndarray, gaps: np.ndarray, q: float, unit: float) -> np.ndarray:
    """Gap-aware Gaussian local-level Kalman filter; states[t] forecasts z[t+1]."""
    states = np.empty_like(z)
    states[0] = z[0]
    variance = 1.0
    for j in range(1, len(z)):
        prior = variance + q * gaps[j - 1] / unit
        gain = prior / (prior + 1.0)
        states[j] = states[j - 1] + gain * (z[j] - states[j - 1])
        variance = (1.0 - gain) * prior
    return project(states)


def window_means(z: np.ndarray, window: str | int, origins: np.ndarray) -> np.ndarray:
    """Trailing mean of the last `window` observations (or all history) at each origin."""
    return np.stack([
        z[: v + 1].mean(axis=0) if window == "all" else z[max(0, v + 1 - int(window)) : v + 1].mean(axis=0)
        for v in origins
    ])


def mean_deviation(z: np.ndarray, lag_window: int = 4) -> tuple[np.ndarray, float]:
    """Single-lambda mean-reversion model: step = -lambda * (z_t - trailing mean)."""
    origin = len(z) - 1
    dev = z[lag_window:origin] - np.stack([z[v - lag_window : v].mean(axis=0) for v in range(lag_window, origin)])
    step = z[lag_window + 1 : origin + 1] - z[lag_window:origin]
    den = float(np.sum(dev ** 2))
    lam = -float(np.sum(dev * step)) / den if den > 1e-15 else 0.0
    current = z[-1] - z[-1 - lag_window : -1].mean(axis=0)
    return project(z[-1] - lam * current), lam
