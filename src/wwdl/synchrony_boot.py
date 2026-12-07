"""ADR-016 C: sample-dependence-robust bootstraps (plant, week-block, two-way) for the borrowing spectrum."""

from __future__ import annotations

import numpy as np
import pandas as pd


def cell_errors(d, task: str, folds: int, a: str = "ridge_combo", ref: str = "local_level"):
    """Stack all folds' hidden cells (N, 2) [plant, week] and per-genus squared errors (N, G)."""
    cells, se_a, se_r = [], [], []
    for k in range(folds):
        y = d[f"{task}_{k}_truth"]
        ok, yy = np.isfinite(y), np.nan_to_num(y)
        cells.append(d[f"{task}_{k}_cells"])
        se_a.append(np.where(ok, (d[f"{task}_{k}_pred__{a}"] - yy) ** 2, 0.0))
        se_r.append(np.where(ok, (d[f"{task}_{k}_pred__{ref}"] - yy) ** 2, 0.0))
    return np.concatenate(cells), np.concatenate(se_a), np.concatenate(se_r)


def _group_aggregate(keys: np.ndarray, se_a: np.ndarray, se_r: np.ndarray):
    """Aggregate (N, G) squared errors by sorted unique integer keys -> (U, G) arrays."""
    uniq, inv = np.unique(keys, return_inverse=True)
    U, G = len(uniq), se_a.shape[1]
    pa = np.zeros((U, G), float)
    pr = np.zeros((U, G), float)
    np.add.at(pa, inv, se_a)
    np.add.at(pr, inv, se_r)
    return uniq, pa, pr


def _weight_matrix_cluster(n: int, B: int, rng: np.random.Generator) -> np.ndarray:
    """(B, n) count weights from multinomial/cluster resampling of n units."""
    idx = rng.integers(0, n, size=(B, n))
    w = np.zeros((B, n), float)
    rows = np.repeat(np.arange(B), n)
    np.add.at(w, (rows, idx.ravel()), 1.0)
    return w


def _weight_matrix_block(n: int, block: int, B: int, rng: np.random.Generator) -> np.ndarray:
    """(B, n) count weights from non-circular moving-block resampling of length-n series."""
    b = min(block, n)
    n_blocks = int(np.ceil(n / b))
    starts = rng.integers(0, n - b + 1, size=(B, n_blocks))
    idx = (starts[:, :, None] + np.arange(b)).reshape(B, -1)[:, :n]
    w = np.zeros((B, n), float)
    rows = np.repeat(np.arange(B), n)
    np.add.at(w, (rows, idx.ravel()), 1.0)
    return w


def _stratified_vec(b_mat: np.ndarray, tiers: np.ndarray, groups: np.ndarray, group: str, base: str):
    """Evaluate abundance-quintile stratified difference for each row of b_mat (B, G)."""
    qs = [q for q in np.unique(tiers) if ((tiers == q) & (groups == group)).any() and ((tiers == q) & (groups == base)).any()]
    counts = np.array([int(((tiers == q) & (groups == group)).sum()) for q in qs], float)
    weights = counts / counts.sum()
    out = np.zeros(b_mat.shape[0], float)
    for q, wq in zip(qs, weights):
        gm = (tiers == q) & (groups == group)
        bm = (tiers == q) & (groups == base)
        out += wq * (np.nanmean(b_mat[:, gm], axis=1) - np.nanmean(b_mat[:, bm], axis=1))
    return out, int(counts.sum())


def _stratified_two_way(b_mat: np.ndarray, tiers: np.ndarray, groups: np.ndarray, group: str, base: str, rng):
    """Two-way bootstrap: each row of b_mat already resampled plants; also resample genera within (q, group)."""
    B = b_mat.shape[0]
    qs = [q for q in np.unique(tiers) if ((tiers == q) & (groups == group)).any() and ((tiers == q) & (groups == base)).any()]
    counts = np.array([int(((tiers == q) & (groups == group)).sum()) for q in qs], float)
    weights = counts / counts.sum()
    out = np.zeros(B, float)
    rows = np.arange(B)[:, None]
    for q, wq in zip(qs, weights):
        gi = np.flatnonzero((tiers == q) & (groups == group))
        bi = np.flatnonzero((tiers == q) & (groups == base))
        g_draw = gi[rng.integers(0, len(gi), size=(B, len(gi)))]
        b_draw = bi[rng.integers(0, len(bi), size=(B, len(bi)))]
        out += wq * (np.nanmean(b_mat[rows, g_draw], axis=1) - np.nanmean(b_mat[rows, b_draw], axis=1))
    return out, int(counts.sum())


def bootstrap_borrowing_diffs(
    cells: np.ndarray,
    se_a: np.ndarray,
    se_r: np.ndarray,
    tiers: np.ndarray,
    groups: np.ndarray,
    compare: list[str],
    *,
    base: str = "Bacteria",
    block: int = 2,
    B: int = 2000,
    seed: int = 20261207,
) -> pd.DataFrame:
    """Compute stratified borrowing-gain differences and 95% CIs under 4 bootstrap schemes."""
    b_obs = 1.0 - se_a.sum(0) / se_r.sum(0)
    _, pa, pr = _group_aggregate(cells[:, 0], se_a, se_r)
    _, wa, wr = _group_aggregate(cells[:, 1], se_a, se_r)

    rng_p = np.random.default_rng(seed)
    wp = _weight_matrix_cluster(len(pa), B, rng_p)
    b_plant = 1.0 - (wp @ pa) / np.maximum(wp @ pr, 1e-30)

    rng_w = np.random.default_rng(seed + 1)
    ww = _weight_matrix_block(len(wa), block, B, rng_w)
    b_week = 1.0 - (ww @ wa) / np.maximum(ww @ wr, 1e-30)

    rows = []
    for grp in compare:
        pt, n_g = _stratified_vec(b_obs[None, :], tiers, groups, grp, base)
        pt = float(pt[0])

        # 1. Original genus-only bootstrap (matches ADR-012 C)
        rng_g = np.random.default_rng(seed + 2)
        b_gen, _ = _stratified_two_way(np.broadcast_to(b_obs, (B, len(b_obs))), tiers, groups, grp, base, rng_g)
        # 2. Plant-cluster bootstrap
        b_pl, _ = _stratified_vec(b_plant, tiers, groups, grp, base)
        # 3. Week-block bootstrap
        b_wk, _ = _stratified_vec(b_week, tiers, groups, grp, base)
        # 4. Two-way (plant + genus) bootstrap
        rng_2 = np.random.default_rng(seed + 3)
        b_2w, _ = _stratified_two_way(b_plant, tiers, groups, grp, base, rng_2)

        for scheme, dist in [("genus", b_gen), ("plant", b_pl), ("week_block", b_wk), ("two_way", b_2w)]:
            lo, hi = np.quantile(dist, [0.025, 0.975])
            p_two = 2.0 * min(float(np.mean(dist <= 0.0)), float(np.mean(dist >= 0.0)))
            rows.append(dict(
                group=grp, scheme=scheme, n_genera=n_g, diff_vs_bacteria=pt,
                lo=float(lo), hi=float(hi), se=float(np.std(dist, ddof=1)),
                excludes_zero=bool(lo > 0.0 or hi < 0.0), p_two_sided=min(p_two, 1.0),
            ))
    return pd.DataFrame(rows)
