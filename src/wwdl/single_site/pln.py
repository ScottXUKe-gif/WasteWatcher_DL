"""Two-parameter Poisson-lognormal local-level state-space forecaster.

For each taxon g and sample t with library depth N_t and elapsed gap D_t (weeks):
    x_{t,g} = x_{t-1,g} + eta_{t,g},   eta_{t,g} ~ N(0, q D_t)
    s_{t,g} = x_{t,g} + eps_{t,g},     eps_{t,g} ~ N(0, tau2)
    c_{t,g} | s_{t,g} ~ Poisson(N_t exp(s_{t,g}))

Shared hyperparameters (q, tau2) are fitted causally on history counts by Laplace-approximate
one-step predictive log-likelihood. One-step CLR forecasts evaluate E[log(c / N_hat + eps)]
by 30-point Gauss-Hermite quadrature paired with exact Poisson summation / delta approximation.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln

INITIAL_LEVEL_VARIANCE = 4.0


def laplace_update(c: np.ndarray, depth: float, m: np.ndarray, v: np.ndarray):
    """Gaussian Laplace approximation to p(s | c) for c ~ Pois(N e^s), s ~ N(m, v)."""
    log_n = np.log(depth)
    sd = np.sqrt(v)
    s = np.clip(np.where(c > 0, np.log(c + 0.5) - log_n, m), m - 6.0 * sd, m + 6.0 * sd)
    for _ in range(40):
        lam = np.exp(s + log_n)
        step = np.clip((c - lam - (s - m) / v) / (lam + 1.0 / v), -2.0, 2.0)
        s = s + step
        if np.max(np.abs(step)) < 1e-8:
            break
    lam = np.exp(s + log_n)
    vs = 1.0 / (lam + 1.0 / v)
    loglik = (
        c * (s + log_n)
        - lam
        - gammaln(c + 1.0)
        - 0.5 * np.log(2.0 * np.pi * v)
        - (s - m) ** 2 / (2.0 * v)
        + 0.5 * np.log(2.0 * np.pi * vs)
    )
    return s, vs, loglik


def _assimilate(c: np.ndarray, depth: float, m: np.ndarray, p: np.ndarray, tau2: float):
    """Kalman-Laplace update for latent x ~ N(m, p) given count vector c."""
    v = p + tau2
    s, vs, ll = laplace_update(c, depth, m, v)
    gain = p / v
    return m + gain * (s - m), p - gain * gain * (v - vs), ll


def filter_local_level(counts: np.ndarray, depth: np.ndarray, gaps: np.ndarray, q: float, tau2: float):
    """Filter (T, G) counts; return (marginal loglik on rows 1..T-1, final mean, final variance)."""
    m = np.log((counts[0] + 0.5) / depth[0])
    p = np.full(counts.shape[1], INITIAL_LEVEL_VARIANCE)
    total = 0.0
    for t in range(counts.shape[0]):
        if t > 0:
            p = p + q * gaps[t - 1]
        m, p, ll = _assimilate(counts[t], depth[t], m, p, tau2)
        if t > 0:
            total += ll.sum()
    return total, m, p


def expected_clr_target(
    m: np.ndarray,
    v: np.ndarray,
    depth: float,
    eps: float,
    n_quad: int = 30,
    c_max: int = 200,
    lam_switch: float = 80.0,
    chunk: int = 1500,
) -> np.ndarray:
    """Compute E[log(c / N + eps)] under s ~ N(m, v), c ~ Pois(N e^s)."""
    nodes, weights = np.polynomial.hermite.hermgauss(n_quad)
    weights = weights / np.sqrt(np.pi)
    grid = np.arange(c_max + 1.0)
    target_grid, log_fact = np.log(grid / depth + eps), gammaln(grid + 1.0)
    out = np.empty_like(m)
    for i0 in range(0, len(m), chunk):
        s = m[i0 : i0 + chunk, None] + np.sqrt(2.0 * v[i0 : i0 + chunk, None]) * nodes[None, :]
        lam = depth * np.exp(s)
        value = np.log(lam / depth + eps) - lam / (2.0 * (lam + eps * depth) ** 2)
        small = lam <= lam_switch
        if small.any():
            ls = lam[small][:, None]
            pmf = np.exp(grid[None, :] * np.log(ls) - ls - log_fact[None, :])
            value[small] = (pmf * target_grid[None, :]).sum(axis=1)
        out[i0 : i0 + chunk] = (value * weights[None, :]).sum(axis=1)
    return out


@dataclass
class LocalLevelPLN:
    """Two-parameter (q, tau2) Poisson-lognormal local-level forecaster with warm-started refits."""

    eps: float
    log_params: np.ndarray | None = None

    def fit(self, counts: np.ndarray, depth: np.ndarray, gaps: np.ndarray) -> tuple[float, float]:
        start = self.log_params if self.log_params is not None else np.log([0.05, 0.2])

        def nll(theta):
            return -filter_local_level(counts, depth, gaps, np.exp(theta[0]), np.exp(theta[1]))[0]

        res = minimize(nll, start, method="Nelder-Mead", options={"maxiter": 150, "xatol": 1e-3, "fatol": 1e-2})
        self.log_params = res.x
        q, tau2 = np.exp(res.x)
        return float(q), float(tau2)

    def forecast(
        self, counts: np.ndarray, depth: np.ndarray, gaps: np.ndarray, next_gap: float
    ) -> tuple[np.ndarray, dict[str, float]]:
        """Fit on (T, G) history counts and return centered one-step CLR forecast + fitted (q, tau2)."""
        q, tau2 = self.fit(counts, depth, gaps)
        _, m, p = filter_local_level(counts, depth, gaps, q, tau2)
        e = expected_clr_target(m, p + q * next_gap + tau2, float(np.median(depth)), self.eps)
        return e - e.mean(), {"q": q, "tau2": tau2}
