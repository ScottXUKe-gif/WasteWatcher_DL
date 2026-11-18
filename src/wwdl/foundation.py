"""Zero-shot foundation-model forecasts (Chronos-Bolt, Chronos-2). No training, no fine-tuning.

Both receive forward-filled CLR history and return the median forecast in CLR units.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import torch

REVISIONS = {"amazon/chronos-bolt-small": "772f3d25d38aec6d914c8949dab4462e2d46f5d8",
             "amazon/chronos-2": "29ec3766d36d6f73f0696f85560a422f50e8498c"}
_CACHE: dict = {}


def _load(name: str):
    if name not in _CACHE:
        os.environ.setdefault("HF_HOME", str(Path(__file__).resolve().parents[2] / ".hf_cache"))
        from chronos import Chronos2Pipeline, ChronosBoltPipeline

        cls = ChronosBoltPipeline if "bolt" in name else Chronos2Pipeline
        dev = "cuda" if torch.cuda.is_available() else "cpu"
        _CACHE[name] = cls.from_pretrained(name, revision=REVISIONS[name], device_map=dev)
    return _CACHE[name]


def chronos_bolt(clr_ff: np.ndarray, first: np.ndarray, usable: np.ndarray, gmask: np.ndarray,
                 H: int, batch: int = 4096) -> np.ndarray:
    """Univariate per plant x genus. Returns (H, P, G) CLR medians (NaN outside gmask / unusable)."""
    pipe = _load("amazon/chronos-bolt-small")
    P, T, G = clr_ff.shape
    out = np.full((H, P, G), np.nan)
    gi = np.flatnonzero(gmask)
    for p in np.flatnonzero(usable):
        series = [torch.tensor(clr_ff[p, first[p]:, g], dtype=torch.float32) for g in gi]
        meds = []
        for i in range(0, len(series), batch):
            _, mean = pipe.predict_quantiles(series[i:i + batch], prediction_length=H, quantile_levels=[0.5])
            meds.append(mean.numpy())
        out[:, p, gi] = np.concatenate(meds).T
    return out


def chronos2_multi(clr_ff: np.ndarray, usable: np.ndarray, gmask: np.ndarray, H: int,
                   batch: int = 256) -> np.ndarray:
    """One multivariate input per genus: every usable plant is a variate (other plants in context).

    Leading weeks before a plant's first sample stay NaN (treated as missing by Chronos-2).
    Returns (H, P, G) CLR medians.
    """
    pipe = _load("amazon/chronos-2")
    P, T, G = clr_ff.shape
    out = np.full((H, P, G), np.nan)
    pu, gi = np.flatnonzero(usable), np.flatnonzero(gmask)
    x = np.moveaxis(clr_ff[pu][:, :, gi], 2, 0).astype("float32")  # (G', Pu, T)
    for i in range(0, len(gi), batch):
        _, mean = pipe.predict_quantiles(x[i:i + batch], prediction_length=H, quantile_levels=[0.5])
        m = np.stack([np.asarray(t) for t in mean])  # (b, Pu, H)
        out[:, pu[:, None], gi[i:i + batch][None, :]] = np.moveaxis(m, 2, 0).transpose(0, 2, 1)
    return out
