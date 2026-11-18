"""Plant x week panel for one TX campaign, and leakage-free history/target splits.

Shapes: P plants, W weeks, G genera. Missing plant-weeks are NaN / obs=False.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .transform import clr_transform


@dataclass
class Panel:
    plants: np.ndarray  # (P,) plant codes
    cities: np.ndarray  # (P,) city of each plant
    weeks: pd.DatetimeIndex  # (W,) Monday of each week
    clr: np.ndarray  # (P, W, G) CLR over the selected genera, NaN where unobserved
    obs: np.ndarray  # (P, W) bool
    genera: np.ndarray  # (G,) genus taxIDs
    fm_genera: np.ndarray  # (G,) bool: the genera the foundation models are run on


def build_panel(samples: pd.DataFrame, counts: np.ndarray, genera_all: np.ndarray, campaign: str,
                min_weeks: int, min_train: int, min_prev: float = 0.5, n_fm: int = 500) -> Panel:
    s = samples[samples.campaign == campaign].copy()
    s["week"] = s.date.dt.to_period("W-SUN").dt.start_time
    n_weeks = s.groupby("plant").week.nunique()
    s = s[s.plant.isin(n_weeks[n_weeks >= min_weeks].index)]
    plants = s.groupby("plant").city.first().reset_index().sort_values(["city", "plant"])
    weeks = pd.date_range(s.week.min(), s.week.max(), freq="7D")
    P, W = len(plants), len(weeks)
    pi = pd.Index(plants.plant).get_indexer(s.plant)
    wi = weeks.get_indexer(s.week)
    raw = np.zeros((P, W, counts.shape[1]))
    np.add.at(raw, (pi, wi), counts[s.index.to_numpy()])  # several samples in a week are summed
    obs = raw.sum(axis=2) > 0

    head = raw[:, :min_train][obs[:, :min_train]]  # observed plant-weeks of the first min_train weeks
    keep = (head > 0).mean(axis=0) >= min_prev
    rel = head[:, keep] / head[:, keep].sum(axis=1, keepdims=True)
    fm = np.zeros(keep.sum(), dtype=bool)
    fm[np.argsort(rel.mean(axis=0))[::-1][:n_fm]] = True

    clr = np.full((P, W, keep.sum()), np.nan)
    clr[obs] = clr_transform(raw[obs][:, keep])
    return Panel(plants.plant.to_numpy(), plants.city.to_numpy(), weeks, clr, obs,
                 np.asarray(genera_all)[keep], fm)


@dataclass
class History:
    """What a model may see at an origin: weeks 0 .. origin-1 only."""

    zf: np.ndarray  # (P, T, G) z-scored, forward-filled, leading gaps = 0
    clr_ff: np.ndarray  # (P, T, G) forward-filled CLR, leading gaps = NaN
    mean: np.ndarray  # (P, G) training mean (CLR)
    std: np.ndarray  # (P, G) training std (CLR)
    usable: np.ndarray  # (P,) plant has >= min_obs observed training weeks
    first: np.ndarray  # (P,) first observed week index (or T)
    cities: np.ndarray  # (P,)


def ffill(x: np.ndarray) -> np.ndarray:
    """Forward-fill NaN along axis 1 of a (P, T, G) array (past values only)."""
    out = x.copy()
    for t in range(1, out.shape[1]):
        gap = np.isnan(out[:, t])
        out[:, t][gap] = out[:, t - 1][gap]
    return out


def make_history(panel: Panel, origin: int, min_obs: int = 4) -> History:
    hist = panel.clr[:, :origin]
    ob = panel.obs[:, :origin]
    with np.errstate(invalid="ignore"):
        mean = np.nanmean(np.where(ob[..., None], hist, np.nan), axis=1)
        std = np.nanstd(np.where(ob[..., None], hist, np.nan), axis=1)
    mean, std = np.nan_to_num(mean), np.maximum(np.nan_to_num(std), 1e-6)
    clr_ff = ffill(hist)
    zf = np.nan_to_num((clr_ff - mean[:, None]) / std[:, None], nan=0.0)
    first = np.where(ob.any(axis=1), ob.argmax(axis=1), origin)
    return History(zf, clr_ff, mean, std, ob.sum(axis=1) >= min_obs, first, panel.cities)


def target(panel: Panel, hist: History, origin: int, h: int):
    """CLR truth at week origin+h-1 and which plants are evaluated there."""
    t = origin + h - 1
    mask = panel.obs[:, t] & hist.usable
    return panel.clr[:, t], mask


def shuffled_history(hist: History, rng: np.random.Generator) -> History:
    """Same history with the training weeks in a random order, jointly for all plants."""
    perm = rng.permutation(hist.zf.shape[1])
    return History(hist.zf[:, perm], hist.clr_ff[:, perm], hist.mean, hist.std, hist.usable,
                   np.zeros_like(hist.first), hist.cities)
