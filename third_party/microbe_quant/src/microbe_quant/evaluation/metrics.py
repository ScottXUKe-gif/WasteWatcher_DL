"""Date-level losses and paired model comparisons with moving-block bootstrap intervals.

The 25 target dates, not the thousands of taxa, are the units of inference: losses are
averaged over units within a date, then compared across dates.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from microbe_quant.evaluation.rolling import Backtest


def block_indices(rng: np.random.Generator, n: int, block: int, draws: int) -> np.ndarray:
    """(draws, n) moving-block resampling indices over a length-n series."""
    block = min(block, n)
    starts = rng.integers(0, n - block + 1, size=(draws, int(np.ceil(n / block))))
    return (starts[:, :, None] + np.arange(block)).reshape(draws, -1)[:, :n]


def date_losses(pred: np.ndarray, observed: np.ndarray, mask: np.ndarray | None = None,
                recenter: bool = False) -> pd.DataFrame:
    """Per-date MSE and MAE over the units in `mask` (all units by default).

    recenter=True re-centres predictions and targets within the subset (subset CLR).
    """
    a, b = (pred, observed) if mask is None else (pred[:, mask], observed[:, mask])
    if recenter:
        a, b = a - a.mean(axis=1, keepdims=True), b - b.mean(axis=1, keepdims=True)
    err = a - b
    return pd.DataFrame({"MSE": (err ** 2).mean(axis=1), "MAE": np.abs(err).mean(axis=1)})


def score_table(bt: Backtest, mask: np.ndarray | None = None, recenter: bool = False) -> pd.DataFrame:
    """Mean-over-dates MSE, MAE and mean date RMSE for every model."""
    rows = []
    for name, pred in bt.predictions.items():
        d = date_losses(pred, bt.observed, mask, recenter)
        rows.append({"model": name, "MSE": d.MSE.mean(), "MAE": d.MAE.mean(),
                     "mean_date_RMSE": np.sqrt(d.MSE).mean(), "worst_date_RMSE": np.sqrt(d.MSE).max()})
    return pd.DataFrame(rows).set_index("model")


def paired_comparison(bt: Backtest, focal: str, comparators: list[str], *, mask: np.ndarray | None = None,
                      recenter: bool = False, block: int = 3, draws: int = 4000,
                      seed: int = 0) -> pd.DataFrame:
    """Focal-vs-comparator loss differences (positive = focal better) with block-bootstrap CIs.

    One set of resampling indices is drawn and shared by every comparator and metric, so each interval
    depends only on (n_dates, block, draws, seed) — not on which comparators are listed or their order.
    """
    base = date_losses(bt.predictions[focal], bt.observed, mask, recenter)
    idx = block_indices(np.random.default_rng(seed), len(base), block, draws)
    rows = []
    for comp in comparators:
        other = date_losses(bt.predictions[comp], bt.observed, mask, recenter)
        row = {"comparator": comp}
        for metric in ("MSE", "MAE"):
            diff = (other[metric] - base[metric]).to_numpy()
            lo, hi = np.quantile(diff[idx].mean(axis=1), [0.025, 0.975])
            row |= {f"{metric}_reduction_pct": 100 * diff.mean() / other[metric].mean(),
                    f"{metric}_date_wins": int((diff > 0).sum()),
                    f"{metric}_diff_ci_low": lo, f"{metric}_diff_ci_high": hi}
        rows.append(row)
    return pd.DataFrame(rows).set_index("comparator")


def cluster_indices(rng: np.random.Generator, n: int, draws: int) -> np.ndarray:
    """(draws, n) resampling indices over n independent clusters (e.g. plant series), with replacement."""
    return rng.integers(0, n, size=(draws, n))


def cluster_reduction(focal: np.ndarray, comparator: np.ndarray, idx: np.ndarray) -> dict[str, float]:
    """Loss reduction 1 - mean(focal) / mean(comparator) over clusters, with a cluster-bootstrap interval.

    focal, comparator: (n,) per-cluster mean losses; idx: (draws, n) from `cluster_indices`, shared by every
    comparator so intervals do not depend on comparator order. p_one_sided = share of draws with reduction <= 0.
    """
    f, c = np.asarray(focal, float), np.asarray(comparator, float)
    boot = 1 - f[idx].mean(axis=1) / c[idx].mean(axis=1)
    return {"reduction": float(1 - f.mean() / c.mean()), "ci_low": float(np.quantile(boot, 0.025)),
            "ci_high": float(np.quantile(boot, 0.975)), "p_one_sided": float(np.mean(boot <= 0)),
            "clusters_won": int((f < c).sum()), "clusters": len(f)}
