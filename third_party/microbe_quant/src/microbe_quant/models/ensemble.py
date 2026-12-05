"""Frozen NH_CLR_4way_v1 ensemble and the classical comparators computed alongside it.

`forecast_next` reproduces reports/robust_model_v1_2026_10_08/frozen_v1/robust_models.py
bit-for-bit (see tests/test_regression.py). Tuning is nested: each candidate grid is
scored on inner one-step targets 13..t, all observed at origin t.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from microbe_quant.config import ForecastConfig
from microbe_quant.models import components as C

V1_COMPONENTS = ("Projected Taxon AR", "Nested history mean", "Local-level filter", "Centered shrunk AR")


@dataclass
class Forecast:
    """Next-observation CLR predictions for every model plus audit diagnostics."""

    predictions: dict[str, np.ndarray]
    diagnostics: dict = field(default_factory=dict)

    @property
    def v1(self) -> np.ndarray:
        return self.predictions["v1 (4-way)"]


def validate_history(z: np.ndarray, days: np.ndarray, min_history: int) -> None:
    if z.ndim != 2 or z.shape[1] == 0 or len(z) < min_history:
        raise ValueError(f"Need a 2D history with at least {min_history} rows")
    if days.ndim != 1 or len(days) != len(z):
        raise ValueError("Need one day timestamp per history row")
    if not np.isfinite(z).all() or np.max(np.abs(z.mean(axis=1))) > 1e-8:
        raise ValueError("History must be finite and centered over the full reference")
    if not np.isfinite(days).all() or not np.all(np.diff(days) > 0):
        raise ValueError("Day timestamps must be finite and strictly increasing")


def select_by_inner_mse(bank: dict, targets: np.ndarray) -> tuple[np.ndarray, object, dict]:
    """Pick the candidate with the lowest mean inner MSE; dict order breaks exact ties."""
    scores = {key: float(np.mean((np.asarray(v)[:-1] - targets) ** 2)) for key, v in bank.items()}
    winner = min(scores, key=scores.get)
    return np.asarray(bank[winner])[-1], winner, scores


def forecast_next(history: np.ndarray, days: np.ndarray, cfg: ForecastConfig) -> Forecast:
    """Forecast z[t+1] from z[0..t] (CLR rows) and numeric day stamps."""
    z, days = np.asarray(history, float), np.asarray(days, float)
    validate_history(z, days, cfg.min_history)
    t0 = cfg.first_inner_origin
    targets = z[np.arange(t0, len(z) - 1) + 1]
    origins = np.arange(t0, len(z))

    centered_bank: dict[int, list] = {k: [] for k in cfg.centered_ar_k}
    last = None
    for s in C.ar_statistics(z, cfg.ar_first_transition, t0):
        for k in cfg.centered_ar_k:
            centered_bank[k].append(C.shrunk_ar(s, z[s.origin], k, True, cfg.ar_clip)[0])
        last = s
    historical, hist_diag = C.shrunk_ar(last, z[-1], cfg.historical_ar_k, False, cfg.ar_clip)
    ridge, ridge_diag = C.ridge_ar(last, z[-1], cfg.ridge_lambda, cfg.ar_clip)

    mean_bank = {w: C.window_means(z, w, origins) for w in cfg.mean_windows}
    gaps = np.diff(days)
    unit = float(np.median(gaps[:11]))
    level_bank = {q: C.local_level_states(z, gaps, q, unit)[origins] for q in cfg.local_level_q}

    nested, window, mean_scores = select_by_inner_mse(mean_bank, targets)
    level, q, q_scores = select_by_inner_mse(level_bank, targets)
    centered, k, k_scores = select_by_inner_mse(centered_bank, targets)
    md, md_lambda = C.mean_deviation(z)
    multiscale = C.project(np.mean([mean_bank[w][-1] for w in cfg.mean_windows], axis=0))

    preds = {
        "v1 (4-way)": C.project(np.mean([historical, nested, level, centered], axis=0)),
        "Two-way blend": C.project((historical + nested) / 2),
        "Projected Taxon AR": historical,
        "Nested history mean": nested,
        "Local-level filter": level,
        "Centered shrunk AR": centered,
        "Ridge AR": ridge,
        "Fixed five-point mean": mean_bank[5][-1],
        "Fixed multiscale mean": multiscale,
        "Expanding mean": mean_bank["all"][-1],
        "Mean Deviation": md,
        "Last value": z[-1].copy(),
    }
    diagnostics = {
        "history_samples": len(z), "training_transitions": last.n, "gap_unit_days": unit,
        "mean_window": str(window), "centered_ar_k": int(k), "q_over_r": float(q), "md_lambda": md_lambda,
        "historical_ar": hist_diag, "ridge_ar": ridge_diag,
        "inner_scores": {"mean": {str(a): b for a, b in mean_scores.items()},
                         "centered_ar": {str(a): b for a, b in k_scores.items()},
                         "local_level": {str(a): b for a, b in q_scores.items()}},
    }
    return Forecast(preds, diagnostics)
