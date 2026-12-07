"""Single-site CLR shrinkage ensemble (v1 4-way) and nested classical comparators (SES, Ridge VAR)."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import components as C
from .config import ForecastConfig

V1_COMPONENTS = ("Projected Taxon AR", "Nested history mean", "Local-level filter", "Centered shrunk AR")


@dataclass
class Forecast:
    """Next-observation CLR predictions for each classical model plus audit diagnostics."""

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
    """Select candidate minimizing inner one-step MSE; dict insertion order breaks exact ties."""
    scores = {key: float(np.mean((np.asarray(v)[:-1] - targets) ** 2)) for key, v in bank.items()}
    winner = min(scores, key=scores.get)
    return np.asarray(bank[winner])[-1], winner, scores


def forecast_ensemble(history: np.ndarray, days: np.ndarray, cfg: ForecastConfig) -> Forecast:
    """Forecast z[t+1] from z[0..t] (CLR rows) and numeric day stamps via the 4-way ensemble."""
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
        "Two-way blend": C.project((historical + nested) / 2.0),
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
        "history_samples": len(z),
        "training_transitions": last.n,
        "gap_unit_days": unit,
        "mean_window": str(window),
        "centered_ar_k": int(k),
        "q_over_r": float(q),
        "md_lambda": md_lambda,
        "historical_ar": hist_diag,
        "ridge_ar": ridge_diag,
        "inner_scores": {
            "mean": {str(a): b for a, b in mean_scores.items()},
            "centered_ar": {str(a): b for a, b in k_scores.items()},
            "local_level": {str(a): b for a, b in q_scores.items()},
        },
    }
    return Forecast(preds, diagnostics)


def ses_states(z: np.ndarray, alpha: float) -> np.ndarray:
    """Simple exponential smoothing: m_0 = z_0, m_s = (1 - alpha) m_{s-1} + alpha z_s."""
    if not 0 < alpha <= 1:
        raise ValueError("alpha must be in (0, 1]")
    states = np.empty_like(z)
    states[0] = z[0]
    for t in range(1, len(z)):
        states[t] = (1.0 - alpha) * states[t - 1] + alpha * z[t]
    return C.project(states)


def ridge_var_candidates(z: np.ndarray, gammas: tuple[float, ...], first_transition: int = 4) -> dict[float, np.ndarray]:
    """Dual-form Ridge VAR(1) one-step forecasts for each penalty gamma."""
    origin = len(z) - 1
    x, y = z[first_transition:origin], z[first_transition + 1 : origin + 1]
    n = len(x)
    xm, ym = x.mean(axis=0), y.mean(axis=0)
    xc, yc = x - xm, y - ym
    eigenvalues, q = np.linalg.eigh(xc @ xc.T)
    tol = 1e-10 * max(1.0, float(np.max(np.abs(eigenvalues))))
    if eigenvalues.min() < -tol:
        raise ArithmeticError("Gram matrix has an unexpectedly negative eigenvalue")
    eigenvalues = np.maximum(eigenvalues, 0.0)
    current = ((z[-1] - xm) @ xc.T) @ q
    responses = q.T @ yc
    return {float(g): C.project(ym + (current / (eigenvalues + n * g)) @ responses) for g in gammas}


def forecast_benchmarks(history: np.ndarray, days: np.ndarray, cfg: ForecastConfig) -> dict[str, np.ndarray]:
    """Nested SES and Ridge VAR(1) one-step forecasts of z[t+1]."""
    z = np.asarray(history, float)
    validate_history(z, np.asarray(days, float), cfg.min_history)
    t0 = cfg.first_inner_origin
    bank_origins = np.arange(t0, len(z))
    targets = z[t0 + 1 :]
    ses_bank = {a: ses_states(z, a)[bank_origins] for a in cfg.ses_alpha}
    gammas = tuple(dict.fromkeys(cfg.ridge_var_gamma + cfg.ridge_var_gamma_expanded))
    var_rows: dict[float, list] = {g: [] for g in gammas}
    for v in bank_origins:
        for g, pred in ridge_var_candidates(z[: v + 1], gammas, cfg.ar_first_transition).items():
            var_rows[g].append(pred)
    var_bank = {g: np.stack(rows) for g, rows in var_rows.items()}
    return {
        "SES": select_by_inner_mse(ses_bank, targets)[0],
        "Ridge VAR(1)": select_by_inner_mse({g: var_bank[g] for g in cfg.ridge_var_gamma}, targets)[0],
        "Ridge VAR(1), expanded grid": select_by_inner_mse(
            {g: var_bank[g] for g in cfg.ridge_var_gamma_expanded}, targets
        )[0],
    }
