"""Poisson-lognormal state-space forecasters (notebook 29 prototypes).

Per unit i and sample t (depth N_t, gap D_t weeks):
    local level : x_t = x_{t-1} + eta,                 Var(eta) = q D_t
    AR(1)       : x_t = mu + rho^D (x_{t-1} - mu) + eta, Var(eta) = v (1 - rho^{2D})
    observation : c_t ~ Poisson(N_t exp(x_t + e_t)),   e_t ~ N(0, tau2)
Hyperparameters are shared across units and fitted by Laplace-approximate one-step
predictive count likelihood on the training history only. The point forecast is the
predictive expectation of the CLR target log(c / N + eps), centered over the reference.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln

INITIAL_LEVEL_VARIANCE = 4.0


def laplace_update(c: np.ndarray, depth: float, m: np.ndarray, v: np.ndarray):
    """Gaussian approximation to p(s | c) for c ~ Pois(N e^s), s ~ N(m, v).

    Returns (posterior mode, posterior variance, Laplace log marginal likelihood).
    """
    log_n = np.log(depth)
    sd = np.sqrt(v)
    s = np.clip(np.where(c > 0, np.log(c + 0.5) - log_n, m), m - 6 * sd, m + 6 * sd)
    for _ in range(40):
        lam = np.exp(s + log_n)
        step = np.clip((c - lam - (s - m) / v) / (lam + 1.0 / v), -2.0, 2.0)
        s = s + step
        if np.max(np.abs(step)) < 1e-8:
            break
    lam = np.exp(s + log_n)
    vs = 1.0 / (lam + 1.0 / v)
    loglik = (c * (s + log_n) - lam - gammaln(c + 1) - 0.5 * np.log(2 * np.pi * v)
              - (s - m) ** 2 / (2 * v) + 0.5 * np.log(2 * np.pi * vs))
    return s, vs, loglik


def _assimilate(c, depth, m, p, tau2):
    """Update latent x ~ N(m, p) with one count vector; returns (m, p, loglik)."""
    v = p + tau2
    s, vs, ll = laplace_update(c, depth, m, v)
    gain = p / v
    return m + gain * (s - m), p - gain * gain * (v - vs), ll


def filter_local_level(counts, depth, gaps, q, tau2):
    """Filter (T, p) counts. Returns (log-likelihood of rows 1..T-1, final mean, final variance)."""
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


def expected_clr_target(m, v, depth, eps, n_quad=30, c_max=200, lam_switch=80.0, chunk=1500):
    """E[log(c / N + eps)] for s ~ N(m, v), c ~ Pois(N e^s), by Gauss-Hermite x exact Poisson sum."""
    nodes, weights = np.polynomial.hermite.hermgauss(n_quad)
    weights = weights / np.sqrt(np.pi)
    grid = np.arange(c_max + 1.0)
    target_grid, log_fact = np.log(grid / depth + eps), gammaln(grid + 1)
    out = np.empty_like(m)
    for i0 in range(0, len(m), chunk):
        s = m[i0:i0 + chunk, None] + np.sqrt(2 * v[i0:i0 + chunk, None]) * nodes[None, :]
        lam = depth * np.exp(s)
        value = np.log(lam / depth + eps) - lam / (2 * (lam + eps * depth) ** 2)  # delta method, large lam
        small = lam <= lam_switch
        if small.any():
            ls = lam[small][:, None]
            pmf = np.exp(grid[None, :] * np.log(ls) - ls - log_fact[None, :])
            value[small] = (pmf * target_grid[None, :]).sum(axis=1)
        out[i0:i0 + chunk] = (value * weights[None, :]).sum(axis=1)
    return out


@dataclass
class LocalLevelPLN:
    """Two-parameter (q, tau2) count local-level forecaster with warm-started refits."""

    eps: float
    log_params: np.ndarray | None = None  # warm start: log(q), log(tau2)

    def fit(self, counts, depth, gaps) -> tuple[float, float]:
        start = self.log_params if self.log_params is not None else np.log([0.05, 0.2])

        def nll(theta):
            return -filter_local_level(counts, depth, gaps, np.exp(theta[0]), np.exp(theta[1]))[0]

        res = minimize(nll, start, method="Nelder-Mead", options={"maxiter": 150, "xatol": 1e-3, "fatol": 1e-2})
        self.log_params = res.x
        q, tau2 = np.exp(res.x)
        return float(q), float(tau2)

    def forecast(self, counts, depth, gaps, next_gap) -> tuple[np.ndarray, dict]:
        """Fit on (T, p) history counts and return the centered CLR forecast of the next sample."""
        q, tau2 = self.fit(counts, depth, gaps)
        _, m, p = filter_local_level(counts, depth, gaps, q, tau2)
        # Target depth is unknown at the origin; use the historical median.
        e = expected_clr_target(m, p + q * next_gap + tau2, float(np.median(depth)), self.eps)
        return e - e.mean(), {"q": q, "tau2": tau2}
