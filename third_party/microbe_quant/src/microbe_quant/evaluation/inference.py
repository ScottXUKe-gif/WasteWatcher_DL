"""Shared inference utilities: multiplicity corrections, resampling and Monte Carlo p-values.

Every analysis module uses these instead of private copies. Time-series resampling is the
non-circular moving-block bootstrap from `metrics.block_indices`.
"""

from __future__ import annotations

import numpy as np

from microbe_quant.evaluation.metrics import block_indices

__all__ = ["benjamini_hochberg", "block_bootstrap", "block_indices", "holm", "monte_carlo_pvalue"]


def benjamini_hochberg(p: np.ndarray) -> np.ndarray:
    """BH-adjusted q-values; NaN inputs stay NaN and are excluded from the family."""
    p = np.asarray(p, float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    v = p[ok]
    if v.size:
        order = np.argsort(v)
        ranked = v[order] * v.size / np.arange(1, v.size + 1)
        q = np.minimum.accumulate(ranked[::-1])[::-1].clip(max=1.0)
        res = np.empty_like(v)
        res[order] = q
        out[ok] = res
    return out


def holm(p: np.ndarray) -> np.ndarray:
    """Holm step-down adjusted p-values (family-wise error)."""
    p = np.asarray(p, float)
    order = np.argsort(p)
    m = len(p)
    adjusted = np.maximum.accumulate((m - np.arange(m)) * p[order]).clip(max=1.0)
    out = np.empty_like(p)
    out[order] = adjusted
    return out


def monte_carlo_pvalue(observed: float, null: np.ndarray, alternative: str = "two-sided") -> float:
    """(1 + #{null as or more extreme}) / (1 + n_null)."""
    null = np.asarray(null, float)
    if alternative == "greater":
        hits = np.sum(null >= observed)
    elif alternative == "less":
        hits = np.sum(null <= observed)
    else:
        center = np.median(null)
        hits = np.sum(np.abs(null - center) >= abs(observed - center))
    return float((1 + hits) / (1 + len(null)))


def block_bootstrap(statistic, n: int, *, block: int = 3, draws: int = 4000, seed: int = 0) -> np.ndarray:
    """Evaluate statistic(row_indices) on moving-block resamples of n time points."""
    idx = block_indices(np.random.default_rng(seed), n, block, draws)
    return np.array([statistic(i) for i in idx])
