"""ADR-009 probe A: low-depth reconstruction — thinning, folds, inputs and the linear baselines.

counts (S, N) raw genus counts over all genera; a fold's genus set `keep` (bool, N) comes from its training
samples only. Inputs x = [thinned CLR (G), zero indicators (G, `_z` models only), campaign]; target = full CLR.
"""

from __future__ import annotations

import numpy as np

from .transform import clr_transform

LAMBDAS = np.logspace(-1, 4, 11)


def thin(counts, depth, rng):
    """Binomial thinning of each row to an expected total of `depth` reads (p capped at 1). The N >= 2 D rule for
    evaluation samples is applied by the caller (`eligible`)."""
    n = counts.sum(1, keepdims=True).astype(float)
    return rng.binomial(counts.astype(np.int64), np.minimum(depth / n, 1.0)).astype(float)


def eligible(counts, depth):
    """Samples that may be evaluated at `depth` (ADR-009: N >= 2 D)."""
    return counts.sum(1) >= 2 * depth


def stored_thin(counts, idx, depth, seed):
    """Thinning with a fixed seed per (sample, depth), so test inputs never depend on anything else."""
    rows = []
    for i in idx:
        rng = np.random.default_rng([seed, int(i), int(depth)])
        rows.append(thin(counts[i:i + 1], depth, rng)[0])
    return np.stack(rows)


def plant_folds(plants, campaigns, k=5):
    """Plants -> fold id, grouped by plant; plants sorted by sample count and dealt in turn (balances sizes)."""
    u, n = np.unique(plants, return_counts=True)
    order = u[np.argsort(-n, kind="stable")]
    fold = {p: i % k for i, p in enumerate(order)}
    f = np.array([fold[p] for p in plants])
    for j in range(k):
        assert len(np.unique(campaigns[f != j])) == len(np.unique(campaigns)), "a training set lacks a campaign"
    return f


def genus_set(counts_train, min_prev=0.5):
    return (counts_train > 0).mean(0) >= min_prev


def inputs(thinned_keep, campaign01, zeros):
    """Model inputs from thinned counts restricted to the genus set."""
    x = clr_transform(thinned_keep)
    cols = [x] + ([(thinned_keep == 0).astype(float)] if zeros else []) + [campaign01[:, None].astype(float)]
    return np.hstack(cols)


class Ridge:
    """Multi-output ridge in dual form on standardised inputs, with an intercept (not penalised).

    offset=True: the target is Y minus the first G input columns (the thinned CLR), so the shrinkage target is
    the naive estimate plus a mean shift instead of the mean. Either way the map from inputs to Y is linear."""

    def __init__(self, offset=False):
        self.offset = offset

    def fit(self, X, Y, lam):
        R = Y - X[:, :Y.shape[1]] if self.offset else Y
        self.mx, self.sx, self.my = X.mean(0), X.std(0) + 1e-8, R.mean(0)
        Xs = (X - self.mx) / self.sx
        a = np.linalg.solve(Xs @ Xs.T + lam * np.eye(len(X)), R - self.my)
        self.W = Xs.T @ a
        return self

    def predict(self, X):
        out = ((X - self.mx) / self.sx) @ self.W + self.my
        return out + X[:, :self.W.shape[1]] if self.offset else out


def choose_lambda(X, Y, groups, lambdas=LAMBDAS, offset=False, return_err=False):
    """Inner CV over plant groups: lambda with the lowest pooled MSE (offset as in Ridge)."""
    err = np.zeros(len(lambdas))
    if offset:
        Y = Y - X[:, :Y.shape[1]]  # the offset is added back to both prediction and truth, so errors are equal
    for g in np.unique(groups):
        tr, te = groups != g, groups == g
        mx, sx, my = X[tr].mean(0), X[tr].std(0) + 1e-8, Y[tr].mean(0)
        A, B = (X[tr] - mx) / sx, (X[te] - mx) / sx
        w, V = np.linalg.eigh(A @ A.T)
        R = V.T @ (Y[tr] - my)
        BA = B @ A.T @ V
        for i, lam in enumerate(lambdas):
            err[i] += (((BA / (w + lam)) @ R + my - Y[te]) ** 2).sum()
    best = float(lambdas[np.argmin(err)])
    return (best, float(err.min())) if return_err else best


def inner_groups(plants, k=4):
    """Plants of a training set -> k inner groups (dealt in turn)."""
    u = np.unique(plants)
    g = {p: i % k for i, p in enumerate(u)}
    return np.array([g[p] for p in plants])


def fit_linear(X, Y, plants, k_inner=4):
    """lambda by inner CV, the full-training fit, and out-of-fold predictions on the training rows."""
    grp = inner_groups(plants, k_inner)
    cv = {o: choose_lambda(X, Y, grp, offset=o, return_err=True) for o in (False, True)}
    off = min(cv, key=lambda o: cv[o][1])  # shrinkage target (mean or naive) chosen with lambda by inner CV
    lam = cv[off][0]
    full = Ridge(off).fit(X, Y, lam)
    oof, inner = np.zeros_like(Y), {}
    for g in np.unique(grp):
        inner[g] = Ridge(off).fit(X[grp != g], Y[grp != g], lam)
        oof[grp == g] = inner[g].predict(X[grp == g])
    return dict(lam=lam, offset=off, full=full, inner=inner, groups=grp, oof=oof)


def top_directions(R, k):
    """Top-k principal directions (G, k) of residual rows R (uncentred: residual means are ~0)."""
    _, _, vt = np.linalg.svd(R, full_matrices=False)
    return vt[:k].T


def gain_share(r_lin, r_new, U):
    """Share of the squared-error gain (lin -> new) that lies in span(U)."""
    total = (r_lin ** 2).sum() - (r_new ** 2).sum()
    inside = ((r_lin @ U) ** 2).sum() - ((r_new @ U) ** 2).sum()
    return float(inside / total) if total != 0 else np.nan
