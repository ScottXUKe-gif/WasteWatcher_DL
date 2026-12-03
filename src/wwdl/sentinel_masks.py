"""Sampling scenarios of ADR-007: which plant-weeks are visited, in deployment and in the calibration replay.

Arrays are (P, W). Week indices are panel weeks; the evaluation window is [cal_end, W), the replay half is
[warm_end, cal_end) and the warm-up half [0, warm_end).
"""

from __future__ import annotations

import numpy as np

CADENCE = {"C50": 2, "C33": 3}


def cadence_groups(plants, cities, n):
    """Group per plant: plants ordered by (city, code) and numbered in turn, so a city's plants alternate."""
    order = sorted(range(len(plants)), key=lambda i: (cities[i], plants[i]))
    g = np.empty(len(plants), int)
    for k, i in enumerate(order):
        g[i] = k % n
    return g


def sentinel_drop(plants, cities, obs, cal_end):
    """Plants dropped by P-sentinel: in each multi-plant city all but the one with most calibration weeks."""
    drop = np.zeros(len(plants), bool)
    n_cal = obs[:, :cal_end].sum(1)
    for c in np.unique(cities):
        idx = np.flatnonzero(cities == c)
        if len(idx) > 1:
            keep = min(idx, key=lambda i: (-n_cal[i], plants[i]))
            drop[idx[idx != keep]] = True
    return drop


def random_drops(n_plants, n_drop, draws, seed):
    """(draws, P) bool: uniformly random sets of n_drop plants."""
    rng = np.random.default_rng(seed)
    out = np.zeros((draws, n_plants), bool)
    for d in range(draws):
        out[d, rng.choice(n_plants, n_drop, replace=False)] = True
    return out


def visited(scenario, shape, start, end, groups=None, drop=None, phase=0):
    """(P, W) bool: weeks in [start, end) visited under the scenario; every other week is True (outside the window)."""
    P, W = shape
    v = np.ones((P, W), bool)
    weeks = np.arange(start, end)
    if scenario in CADENCE:
        n = CADENCE[scenario]
        for j, w in enumerate(weeks):
            v[:, w] = groups == (j + phase) % n
    elif scenario.startswith("P"):
        v[np.ix_(drop, weeks)] = False
    elif scenario != "full":
        raise ValueError(scenario)
    return v


def deployment(obs, scenario, cal_end, **kw):
    """Visible cells in deployment: all observed calibration cells, scenario-visited evaluation cells."""
    return obs & visited(scenario, obs.shape, cal_end, obs.shape[1], **kw)


def replay(obs, scenario, warm_end, cal_end, phase=0, **kw):
    """Visible cells of one calibration replay: warm-up all observed, replay half visited, nothing from cal_end on."""
    v = obs & visited(scenario, obs.shape, warm_end, cal_end, phase=phase, **kw)
    v[:, cal_end:] = False
    return v


def targets(obs, visible, start, end):
    """(n, 2) [plant, week] of observed but unvisited cells in [start, end)."""
    m = obs & ~visible
    m[:, :start] = False
    m[:, end:] = False
    return np.argwhere(m)
