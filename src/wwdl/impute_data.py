"""Folds, fold-wise normalisation and visibility masks for the imputation / nowcast tasks (ADR-006).

Panel arrays are (P plants, W weeks, G genera). A fold hides its test cells on top of the panel's real gaps.
"""

from __future__ import annotations

from contextlib import contextmanager
from dataclasses import dataclass

import numpy as np


def holdout_cells(obs: np.ndarray) -> np.ndarray:
    """(n, 2) [plant, week] of observed cells that are not a plant's first or last observed week."""
    cells = []
    for p in range(obs.shape[0]):
        w = np.flatnonzero(obs[p])
        cells += [(p, t) for t in w[1:-1]]
    return np.array(cells, dtype=int)


def assign_folds(cells: np.ndarray, k: int, seed: int) -> np.ndarray:
    """Fold id per cell, random but stratified by plant (each plant's cells spread over the k folds)."""
    rng = np.random.default_rng(seed)
    fold = np.empty(len(cells), dtype=int)
    for p in np.unique(cells[:, 0]):
        idx = np.flatnonzero(cells[:, 0] == p)
        fold[idx] = rng.permutation(np.arange(len(idx)) % k)
    return fold


@dataclass
class Fold:
    visible: np.ndarray  # (P, W) bool: observed and not hidden in this fold
    z: np.ndarray  # (P, W, G) fold-normalised CLR, NaN where not visible
    truth: np.ndarray  # (P, W, G) fold-normalised CLR of every observed cell (incl. hidden test cells)
    mean: np.ndarray  # (P, G)
    std: np.ndarray  # (P, G)
    test: np.ndarray  # (n, 2) hidden test cells of this fold


def make_fold(clr: np.ndarray, obs: np.ndarray, cells: np.ndarray, fold_id: np.ndarray, k: int) -> Fold:
    test = cells[fold_id == k]
    visible = obs.copy()
    visible[test[:, 0], test[:, 1]] = False
    with np.errstate(invalid="ignore"):
        v = np.where(visible[..., None], clr, np.nan)
        mean, std = np.nanmean(v, axis=1), np.nanstd(v, axis=1)
    mean, std = np.nan_to_num(mean), np.maximum(np.nan_to_num(std), 1e-6)
    truth = (clr - mean[:, None]) / std[:, None]
    return Fold(visible, np.where(visible[..., None], truth, np.nan), np.where(obs[..., None], truth, np.nan),
                mean, std, test)


def loo_row(fold: Fold, p: int, t: int):
    """Plant p's z row and its target at week t, normalised with week t left out (ADR-006a).

    A test cell is never in its own plant's mean / SD. A visible cell used as a training target must be scaled the
    same way, otherwise the rest of p's row is shifted by -z[p, t] / (m - 1) and anti-correlates with the target.
    """
    keep = fold.visible[p].copy()
    keep[t] = False
    raw = fold.truth[p] * fold.std[p] + fold.mean[p]  # (W, G) CLR, NaN where not observed
    with np.errstate(invalid="ignore"):
        mean, std = np.nanmean(raw[keep], axis=0), np.nanstd(raw[keep], axis=0)
    mean, std = np.nan_to_num(mean), np.maximum(np.nan_to_num(std), 1e-6)
    z = (raw - mean) / std
    return np.where(fold.visible[p][:, None], z, np.nan), z[t]


@contextmanager
def loo_view(fold: Fold, p: int, t: int):
    """Temporarily replace fold.z[p] by its leave-week-t-out normalisation; yields the target z at (p, t)."""
    old = fold.z[p].copy()
    fold.z[p], target = loo_row(fold, p, t)
    try:
        yield target
    finally:
        fold.z[p] = old


def nowcast_ok(visible: np.ndarray, test: np.ndarray, min_past: int = 4) -> np.ndarray:
    """Mask over test cells usable for task B: >= min_past visible earlier weeks of p and >= 1 other plant at t."""
    ok = []
    for p, t in test:
        others = visible[:, t].copy()
        others[p] = False
        ok.append(visible[p, :t].sum() >= min_past and others.any())
    return np.array(ok, dtype=bool)


def task_visibility(visible: np.ndarray, p: int, t: int, task: str) -> np.ndarray:
    """What may be used to estimate cell (p, t). A: every visible cell. B: p's past only, others up to week t."""
    v = visible.copy()
    v[p, t] = False
    if task == "B":
        v[p, t:] = False
        v[:, t + 1:] = False
    return v
