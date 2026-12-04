"""ADR-012 A: split the low-rank Mahalanobis distance of a residual into shared-factor and genus-specific parts.

Sigma = W W^T + diag(d), M = I + W^T D^-1 W, f = M^-1 W^T D^-1 e, r = e - W f:
  e^T Sigma^-1 e = f^T f + r^T D^-1 r  (= d_par + d_perp), E d_par = K - tr(M^-1), E d_perp = G - E d_par (Gaussian).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import chi2, f as fdist

CELLULAR = ("Bacteria", "Archaea", "Eukaryota")


def decompose(e, W, d):
    """Factor scores f (n, K), d_par, d_perp (n,) and their Gaussian expectations."""
    G, K = W.shape
    DW = W / d[:, None]
    Minv = np.linalg.inv(np.eye(K) + W.T @ DW)
    f = e @ DW @ Minv
    r = e - f @ W.T
    e_par = float(K - np.trace(Minv))
    return f, (f ** 2).sum(1), (r ** 2 / d).sum(1), e_par, G - e_par


def flag_threshold(G, nu, q=0.99):
    """Threshold on e^T Sigma^-1 e / G: ((nu - 2) / nu) F_q(G, nu) for the covariance-matched t; chi2_q(G) / G if nu = inf."""
    if not np.isfinite(nu):
        return float(chi2.ppf(q, G) / G)
    return float((nu - 2) / nu * fdist.ppf(q, G, nu))


def align_signs(W, W_ref):
    """Column signs s (K,) making W[:, j] s_j point like W_ref[:, j], and |cos| between them."""
    dot = (W * W_ref).sum(0)
    cos = np.abs(dot) / (np.linalg.norm(W, axis=0) * np.linalg.norm(W_ref, axis=0) + 1e-12)
    return np.where(dot < 0, -1.0, 1.0), cos


def cell_counts(samples, X, plants, weeks):
    """Raw counts summed over each (plant, week)'s samples, as tx_panel.build_panel does, and the sample IDs."""
    wk = samples.date.dt.to_period("W-SUN").dt.start_time
    pi, wi = pd.Index(plants).get_indexer(samples.plant), pd.Index(weeks).get_indexer(wk)
    ok = (pi >= 0) & (wi >= 0)
    raw = np.zeros((len(plants), len(weeks), X.shape[1]))
    np.add.at(raw, (pi[ok], wi[ok]), X[np.flatnonzero(ok)])
    ids = {}
    for p, w, s in zip(pi[ok], wi[ok], samples.Sample.to_numpy()[ok]):
        ids.setdefault((p, w), []).append(s)
    return raw, ids


def covariates(raw, panel_cols, domain):
    """Per cell (n, Gall) counts: log10 depth, zero fraction over panel genera, virus and Eukaryota read shares."""
    tot = raw.sum(1)
    virus = ~np.isin(domain.astype(str), CELLULAR)
    return pd.DataFrame(dict(log10_depth=np.log10(tot), zero_frac=(raw[:, panel_cols] == 0).mean(1),
                             virus_share=raw[:, virus].sum(1) / tot,
                             euk_share=raw[:, domain.astype(str) == "Eukaryota"].sum(1) / tot))


def centre_within(df, cols, plant):
    """Each column minus its median within plant."""
    return df[cols] - df.groupby(plant)[cols].transform("median")
