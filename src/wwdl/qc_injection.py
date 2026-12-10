"""ADR-019: raw-count perturbation injection for semi-synthetic QC detection limits.

Cells are (plant, time-slot) count vectors. Every cell is redrawn once per run (injected cells from their perturbed
composition, the rest from their own), then all cells pass the Bracken 10-read floor.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .wwscan_data import half_week_slots

FLOOR = 10


def cell_table(samples: pd.DataFrame, counts: np.ndarray, *, plant: str, city: str, freq: str):
    """Sum samples into (plant, slot) cells. Returns counts (n_cells, G) and meta (sample, plant, date, city)."""
    d = pd.to_datetime(samples["date"])
    slot = half_week_slots(d) if freq == "halfwk" else d.dt.to_period("W-SUN").dt.start_time
    key = pd.DataFrame({"plant": samples[plant].astype(str).to_numpy(), "date": slot.to_numpy(),
                        "city": samples[city].astype(str).to_numpy()})
    grp = key.groupby(["plant", "date"], sort=True)
    meta = grp["city"].first().reset_index()
    meta["sample"] = meta["plant"] + "|" + meta["date"].dt.strftime("%Y-%m-%d")
    idx = grp.ngroup().to_numpy()
    C = np.zeros((len(meta), counts.shape[1]))
    np.add.at(C, idx, counts)
    return C, meta[["sample", "plant", "date", "city"]]


def _resample(rng, N: np.ndarray, P: np.ndarray) -> np.ndarray:
    """Multinomial(N_i, P_i) per row."""
    out = np.zeros_like(P)
    for i in range(len(N)):
        out[i] = rng.multinomial(int(N[i]), P[i])
    return out


def _perturb(kind: str, strength: float, c: np.ndarray, donor: np.ndarray, euk: np.ndarray, rng) -> np.ndarray:
    """Perturbed composition (T1-T3) of one cell's counts c."""
    pi = c / c.sum()
    if kind == "T1":
        return (1 - strength) * pi + strength * donor / donor.sum()
    if kind == "T2":
        q = pi.copy()
        q[euk] *= strength
        return q / q.sum()
    if kind == "T3":
        nz = np.flatnonzero(c > 0)
        pick = rng.choice(nz, size=max(2, int(round(0.05 * len(nz)))), replace=False)
        q = pi.copy()
        half = len(pick) // 2
        q[pick[:half]] = 0.0
        q[pick[half:]] *= strength
        return q / q.sum()
    raise ValueError(kind)


def inject(C: np.ndarray, meta: pd.DataFrame, eligible: np.ndarray, kind: str, strength: float,
           euk: np.ndarray, seed: int, frac: float = 0.05):
    """Return (perturbed and redrawn counts, boolean label per cell) for one injection run.

    eligible: indices of scored cells that may be injected (interior, not flagged on the unperturbed table).
    """
    rng = np.random.default_rng(seed)
    n_inj = int(round(frac * len(eligible)))
    target = np.sort(rng.choice(eligible, size=n_inj, replace=False))
    label = np.zeros(len(C), bool)
    label[target] = True
    N = C.sum(axis=1)
    P = C / np.maximum(N, 1)[:, None]
    plants = meta["plant"].to_numpy()
    if kind in ("T1", "T2", "T3"):
        for i in target:
            donors = np.flatnonzero(plants != plants[i])
            donor = C[rng.choice(donors)]
            P[i] = _perturb(kind, strength, C[i], donor, euk, rng)
        X = _resample(rng, N, P)
    elif kind == "T4":
        X = _resample(rng, N, P)
        for i in target:
            X[i] = rng.binomial(C[i].astype(np.int64), strength)
    else:
        raise ValueError(kind)
    X[X < FLOOR] = 0
    return X, label


def as_frames(X: np.ndarray, meta: pd.DataFrame, taxa: np.ndarray):
    """Counts and meta frames in the `wwdl qc` input format (one 'sample' per cell)."""
    return pd.DataFrame(X, index=meta["sample"].to_numpy(), columns=taxa), meta
