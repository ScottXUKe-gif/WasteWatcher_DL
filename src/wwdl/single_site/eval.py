"""Single-site scoring, bootstrap inference, multiplicity corrections, and abundance strata."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .backtest import Backtest


def block_indices(rng: np.random.Generator, n: int, block: int, draws: int) -> np.ndarray:
    """(draws, n) non-circular moving-block resampling indices over a length-n series."""
    block = min(block, n)
    starts = rng.integers(0, n - block + 1, size=(draws, int(np.ceil(n / block))))
    return (starts[:, :, None] + np.arange(block)).reshape(draws, -1)[:, :n]


def date_losses(
    pred: np.ndarray, observed: np.ndarray, mask: np.ndarray | None = None, recenter: bool = False
) -> pd.DataFrame:
    """Per-date MSE and MAE over units in mask (optionally re-centered within subset)."""
    a, b = (pred, observed) if mask is None else (pred[:, mask], observed[:, mask])
    if recenter:
        a, b = a - a.mean(axis=1, keepdims=True), b - b.mean(axis=1, keepdims=True)
    err = a - b
    return pd.DataFrame({"MSE": (err ** 2).mean(axis=1), "MAE": np.abs(err).mean(axis=1)})


def score_table(bt: Backtest, mask: np.ndarray | None = None, recenter: bool = False) -> pd.DataFrame:
    """Mean-over-dates MSE, MAE, mean date RMSE, and worst date RMSE per model."""
    rows = []
    for name, pred in bt.predictions.items():
        d = date_losses(pred, bt.observed, mask, recenter)
        rows.append({
            "model": name,
            "MSE": d.MSE.mean(),
            "MAE": d.MAE.mean(),
            "mean_date_RMSE": np.sqrt(d.MSE).mean(),
            "worst_date_RMSE": np.sqrt(d.MSE).max(),
        })
    return pd.DataFrame(rows).set_index("model")


def paired_comparison(
    bt: Backtest,
    focal: str,
    comparators: list[str],
    *,
    mask: np.ndarray | None = None,
    recenter: bool = False,
    block: int = 3,
    draws: int = 4000,
    seed: int = 0,
) -> pd.DataFrame:
    """Focal-vs-comparator loss reductions (positive = focal better) with moving-block CIs."""
    base = date_losses(bt.predictions[focal], bt.observed, mask, recenter)
    idx = block_indices(np.random.default_rng(seed), len(base), block, draws)
    rows = []
    for comp in comparators:
        other = date_losses(bt.predictions[comp], bt.observed, mask, recenter)
        row = {"comparator": comp}
        for metric in ("MSE", "MAE"):
            diff = (other[metric] - base[metric]).to_numpy()
            lo, hi = np.quantile(diff[idx].mean(axis=1), [0.025, 0.975])
            row |= {
                f"{metric}_reduction_pct": 100.0 * diff.mean() / other[metric].mean(),
                f"{metric}_date_wins": int((diff > 0).sum()),
                f"{metric}_diff_ci_low": lo,
                f"{metric}_diff_ci_high": hi,
            }
        rows.append(row)
    return pd.DataFrame(rows).set_index("comparator")


def cluster_indices(rng: np.random.Generator, n: int, draws: int) -> np.ndarray:
    """(draws, n) cluster bootstrap indices with replacement."""
    return rng.integers(0, n, size=(draws, n))


def cluster_reduction(focal: np.ndarray, comparator: np.ndarray, idx: np.ndarray) -> dict[str, float]:
    """Cluster-bootstrap loss reduction 1 - mean(focal)/mean(comparator) across independent series."""
    f, c = np.asarray(focal, float), np.asarray(comparator, float)
    boot = 1.0 - f[idx].mean(axis=1) / c[idx].mean(axis=1)
    return {
        "reduction": float(1.0 - f.mean() / c.mean()),
        "ci_low": float(np.quantile(boot, 0.025)),
        "ci_high": float(np.quantile(boot, 0.975)),
        "p_one_sided": float(np.mean(boot <= 0.0)),
        "clusters_won": int((f < c).sum()),
        "clusters": len(f),
    }


def holm(p: np.ndarray) -> np.ndarray:
    """Holm step-down adjusted p-values (family-wise error control)."""
    p = np.asarray(p, float)
    order = np.argsort(p)
    m = len(p)
    adjusted = np.maximum.accumulate((m - np.arange(m)) * p[order]).clip(max=1.0)
    out = np.empty_like(p)
    out[order] = adjusted
    return out


def benjamini_hochberg(p: np.ndarray) -> np.ndarray:
    """BH-adjusted q-values preserving NaNs."""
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


def abundance_tiers(
    initial_rel_abundance: pd.Series, edges: tuple[float, ...], labels: tuple[str, ...]
) -> pd.Series:
    """Quantile tiers of calibration-window mean relative abundance."""
    return pd.qcut(initial_rel_abundance, list(edges), labels=list(labels))


def nonoverlapping_species(taxa: pd.DataFrame) -> pd.Series:
    """Species-level units whose Species name appears once in the reference."""
    is_species = taxa["deepest_rank"].eq("Species")
    dup = taxa.loc[is_species, "Species"].duplicated(keep=False)
    return is_species & ~dup.reindex(taxa.index, fill_value=True)


def standard_subsets(taxa: pd.DataFrame, tiers: pd.Series) -> dict[str, np.ndarray]:
    """Standard outcome-blind unit masks for single-site evaluation."""
    top10 = tiers.isin(["90-95%", "95-99%", "top 1%"])
    nonover = nonoverlapping_species(taxa)
    out = {
        "All units": np.ones(len(taxa), bool),
        "Non-overlapping species": nonover.to_numpy(),
        "Non-overlapping species, top 10%": (nonover & top10).to_numpy(),
        "Genus and higher ranks": taxa["deepest_rank"].ne("Species").to_numpy(),
    }
    for label in tiers.cat.categories:
        out[f"Tier {label}"] = tiers.eq(label).to_numpy()
    return out
