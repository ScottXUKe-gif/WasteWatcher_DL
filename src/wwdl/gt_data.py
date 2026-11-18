"""Graph examples for the spatio-temporal graph transformer (ADR-004).

One graph = one (origin, genus); nodes = plants. Everything is built from a History, i.e. from weeks
before the outer origin only.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .baselines import ewma

L_DEFAULT = 12


def plant_coords(root, plants) -> np.ndarray:
    """(P, 2) lat/lon. 2024 runs carry plant coordinates; 2022-23 runs only the city centre."""
    m = pd.read_csv(Path(root) / "data/raw/sra_metadata/ena_runs.tsv", sep="\t", dtype=str)
    m["lat"], m["lon"] = m.lat.astype(float), m.lon.astype(float)
    m["late"] = m.collection_date >= "2024-01-01"
    out = []
    for p in plants:
        g = m[m.sample_title == p]
        g = g[g.late] if g.late.any() else g
        out.append([g.lat.mode().iat[0], g.lon.mode().iat[0]])
    return np.array(out)


def graph_static(cities: np.ndarray, coords: np.ndarray):
    """same-city indicator and haversine distance (km) between plants, both (P, P)."""
    same = (cities[:, None] == cities[None, :]).astype(np.float32)
    lat, lon = np.deg2rad(coords[:, 0]), np.deg2rad(coords[:, 1])
    a = (np.sin((lat[:, None] - lat[None]) / 2) ** 2
         + np.cos(lat[:, None]) * np.cos(lat[None]) * np.sin((lon[:, None] - lon[None]) / 2) ** 2)
    return same, (2 * 6371 * np.arcsin(np.sqrt(a))).astype(np.float32)


def ewma_levels(zf: np.ndarray) -> np.ndarray:
    """(P, G) EWMA level at the end of zf (P, T, G), alpha chosen per plant as in baselines.ewma."""
    return np.stack([ewma(zf[p], 1) for p in range(zf.shape[0])])


def windows(zf: np.ndarray, obs: np.ndarray, L: int) -> np.ndarray:
    """Last L weeks of (P, T, G) as (G, P, L, 2): [value, observed flag], zero-padded at the front."""
    P, T, G = zf.shape
    x = np.zeros((P, L, G, 2), np.float32)
    k = min(L, T)
    x[:, L - k:, :, 0] = zf[:, T - k:]
    x[:, L - k:, :, 1] = obs[:, T - k:, None]
    return np.transpose(x, (2, 0, 1, 3))


@dataclass
class Examples:
    x: np.ndarray  # (N, P, L, 2)
    level: np.ndarray  # (N, P) EWMA level (z)
    y: np.ndarray  # (N, P, H) target residual (z_target - level) per horizon; 0 where masked
    mask: np.ndarray  # (N, P, H) bool: target observed, plant usable, target inside the history
    genus: np.ndarray  # (N,) genus index
    origin: np.ndarray  # (N,) inner origin of each example


def inner_examples(zf, obs, usable, horizons, L: int = L_DEFAULT, min_hist: int = 4) -> Examples:
    """Training graphs from inner origins o' (history = weeks < o'); horizon h is supervised only if its
    target week o'+h-1 lies inside the outer history (<= T-1)."""
    P, T, G = zf.shape
    H = len(horizons)
    parts = []
    for o in range(min_hist, T):
        lvl = ewma_levels(zf[:, :o])  # (P, G)
        y = np.zeros((G, P, H), np.float32)
        m = np.zeros((G, P, H), bool)
        for k, h in enumerate(horizons):
            t = o + h - 1
            if t > T - 1:
                continue
            ok = obs[:, t] & usable
            m[:, :, k] = ok[None, :]
            y[:, :, k] = np.where(ok[None, :], zf[:, t].T - lvl.T, 0.0)
        if not m.any():
            continue
        parts.append((windows(zf[:, :o], obs[:, :o], L), lvl.T, y, m, np.arange(G), np.full(G, o)))
    if not parts:
        raise ValueError("history too short for any inner example")
    cat = [np.concatenate(a) for a in zip(*parts)]
    return Examples(cat[0], cat[1].astype(np.float32), cat[2], cat[3], cat[4], cat[5])


def outer_inputs(zf, obs, L: int = L_DEFAULT):
    """Inputs at the outer origin: windows (G, P, L, 2) and EWMA level (G, P)."""
    return windows(zf, obs, L), ewma_levels(zf).T.astype(np.float32)


def taxonomy_ids(taxonomy: pd.DataFrame, genera: np.ndarray,
                 ranks=("phylum", "class", "order", "family", "genus")) -> np.ndarray:
    """(G, R) integer ids per rank (0 = unknown) for the panel genera."""
    t = taxonomy.loc[genera, list(ranks)].fillna("")
    return np.stack([pd.factorize(t[r])[0] + 1 for r in ranks], axis=1)
