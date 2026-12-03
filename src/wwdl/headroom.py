"""Statistical predictive distributions around ridge_combo and their proper scores (headroom probe, pre-ADR-007).

Building blocks (scores, heteroscedastic spread, low-rank covariance, multivariate t); fitting inside each fold
is done by wwdl.cond_joint and scripts/run_headroom_v3.py.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln
from scipy.stats import norm

# ---------- marginal (per genus) ----------

def crps_gauss(y, mu, sd):
    z = (y - mu) / sd
    return sd * (z * (2 * norm.cdf(z) - 1) + 2 * norm.pdf(z) - 1 / np.sqrt(np.pi))


def covered(y, mu, sd, level):
    return np.abs(y - mu) <= norm.ppf(0.5 + level / 2) * sd


def hetero_design(log_sd_g, feats):
    """(n, G, F) design for log r^2: intercept, per-genus log SD, and cell x genus features (n, G, F')."""
    n, G = feats.shape[:2]
    cols = [np.ones((n, G)), np.broadcast_to(log_sd_g, (n, G))] + [feats[..., j] for j in range(feats.shape[2])]
    return np.stack(cols, axis=-1)


def fit_hetero(r, ok, log_sd_g, feats, lam=1e-3):
    """Gaussian ML for log var = X beta on observed entries: minimise 0.5 * sum(X beta + r^2 exp(-X beta)).

    The intercept's first-order condition gives mean(r^2 / var) = 1, so no post-hoc scale is needed."""
    X = hetero_design(log_sd_g, feats)[ok]
    r2 = r[ok] ** 2

    def f(b):
        eta = X @ b
        w = r2 * np.exp(-eta)
        return 0.5 * (eta + w).mean() + 0.5 * lam * b @ b, 0.5 * X.T @ (1 - w) / len(w) + lam * b

    b0 = np.zeros(X.shape[1]); b0[0] = np.log(r2.mean())
    return minimize(f, b0, jac=True, method="L-BFGS-B").x


def predict_hetero_sd(beta, log_sd_g, feats):
    return np.sqrt(np.exp(hetero_design(log_sd_g, feats) @ beta))


# ---------- joint (cross-genus) ----------

def fit_lowrank(r, K, alpha=1.0):
    """Sigma = W W^T + diag(d) with the marginal variances fixed to the training ones (v_g = mean r_g^2).

    W = sqrt(alpha) x top-K uncentred principal directions (mean 0: the predictive mean is ridge_combo);
    d_g = max(v_g - sum_k W_gk^2, 1e-4). alpha < 1 shrinks the sample factors (inflated when G >> n); K = 0 or
    alpha = 0 is the independent model, so differences between models come from cross-genus covariance only."""
    v = (r ** 2).mean(0) + 1e-4
    if K == 0 or alpha == 0:
        return np.zeros((r.shape[1], 0)), v
    _, s, vt = np.linalg.svd(r, full_matrices=False)
    W = vt[:K].T * (s[:K] / np.sqrt(len(r))) * np.sqrt(alpha)
    return W, np.maximum(v - (W ** 2).sum(1), 1e-4)


def choose_alpha(groups, K, grid):
    """Shrinkage by inner leave-one-group-out NLL over the training folds only."""
    def inner(a):
        return np.mean([gauss_nll(g, *fit_lowrank(np.concatenate([h for j, h in enumerate(groups) if j != i]), K, a)).mean()
                        for i, g in enumerate(groups)])
    return min(grid, key=inner)


def quad_logdet(e, W, d):
    """Quadratic form e^T Sigma^-1 e per row of e (n, G) and log|Sigma| for Sigma = W W^T + diag d (Woodbury)."""
    q = (e ** 2 / d).sum(1)
    logdet = np.log(d).sum()
    if W.shape[1]:
        Dinv_W = W / d[:, None]
        M = np.eye(W.shape[1]) + W.T @ Dinv_W
        u = e @ Dinv_W
        q = q - np.einsum("nk,kl,nl->n", u, np.linalg.inv(M), u)
        logdet = logdet + np.linalg.slogdet(M)[1]
    return q, logdet


def gauss_nll(e, W, d):
    """Per-cell negative log density of residual vectors e (n, G) under N(0, W W^T + diag d)."""
    q, logdet = quad_logdet(e, W, d)
    return 0.5 * (q + logdet + e.shape[1] * np.log(2 * np.pi))


def t_nll_from(q, logdet, G, nu):
    """Multivariate Student-t NLL with covariance Sigma (scale Sigma (nu - 2) / nu), from Gaussian q and log|Sigma|."""
    if not np.isfinite(nu):
        return 0.5 * (q + logdet + G * np.log(2 * np.pi))
    c = (nu - 2) / nu
    return -(gammaln((nu + G) / 2) - gammaln(nu / 2) - 0.5 * G * np.log(nu * np.pi) - 0.5 * (logdet + G * np.log(c))
             - 0.5 * (nu + G) * np.log1p(q / (c * nu)))


def sample(W, d, z_diag, z_fac):
    """(m, G) draws from N(0, W W^T + diag d) from shared standard normals (common random numbers)."""
    return z_diag * np.sqrt(d) + z_fac[:, :W.shape[1]] @ W.T


def energy_score(e, draws):
    """ES for one cell: E||X - e|| - 0.5 E||X - X'|| (X, X' from the draws, split in halves)."""
    a, b = draws[: len(draws) // 2], draws[len(draws) // 2:]
    return np.linalg.norm(draws - e, axis=1).mean() - 0.5 * np.linalg.norm(a - b, axis=1).mean()


def variogram_score(e, draws, pairs, p=0.5):
    """VS_p for one cell over the given genus pairs (i, j)."""
    i, j = pairs[:, 0], pairs[:, 1]
    obs = np.abs(e[i] - e[j]) ** p
    exp = (np.abs(draws[:, i] - draws[:, j]) ** p).mean(0)
    return float(((obs - exp) ** 2).sum())
