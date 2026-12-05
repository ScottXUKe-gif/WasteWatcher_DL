"""Additional nested classical comparators: simple exponential smoothing and ridge VAR(1).

Both use the same inner selection as v1 (mean MSE over inner targets 13..t; exact ties go to
the first listed candidate). Ridge VAR is solved in the n x n dual so no p x p matrix is formed.
"""

from __future__ import annotations

import numpy as np

from microbe_quant.config import ForecastConfig
from microbe_quant.models.components import project
from microbe_quant.models.ensemble import select_by_inner_mse, validate_history


def ses_states(z: np.ndarray, alpha: float) -> np.ndarray:
    """m_0 = z_0, m_s = (1 - alpha) m_{s-1} + alpha z_s; m_t forecasts z_{t+1}."""
    if not 0 < alpha <= 1:
        raise ValueError("alpha must be in (0, 1]")
    states = np.empty_like(z)
    states[0] = z[0]
    for t in range(1, len(z)):
        states[t] = (1 - alpha) * states[t - 1] + alpha * z[t]
    return project(states)


def ridge_var_candidates(z: np.ndarray, gammas: tuple[float, ...], first_transition: int = 4) -> dict:
    """Ridge VAR(1) forecasts of z[t+1] for each gamma.

    Minimises ||Yc - Xc B||_F^2 / n + gamma ||B||_F^2 with unpenalised intercepts, using
    the dual form ybar + (z_t - xbar) Xc^T (Xc Xc^T + n gamma I)^{-1} Yc.
    """
    origin = len(z) - 1
    x, y = z[first_transition:origin], z[first_transition + 1:origin + 1]
    n = len(x)
    xm, ym = x.mean(axis=0), y.mean(axis=0)
    xc, yc = x - xm, y - ym
    eigenvalues, q = np.linalg.eigh(xc @ xc.T)
    tol = 1e-10 * max(1.0, float(np.max(np.abs(eigenvalues))))
    if eigenvalues.min() < -tol:
        raise ArithmeticError("Gram matrix has an unexpectedly negative eigenvalue")
    eigenvalues = np.maximum(eigenvalues, 0)
    current = ((z[-1] - xm) @ xc.T) @ q
    responses = q.T @ yc
    return {float(g): project(ym + (current / (eigenvalues + n * g)) @ responses) for g in gammas}


def forecast_benchmarks(history: np.ndarray, days: np.ndarray, cfg: ForecastConfig) -> dict[str, np.ndarray]:
    """Nested SES and ridge VAR(1) forecasts of z[t+1], on both the original and expanded gamma grid."""
    z = np.asarray(history, float)
    validate_history(z, np.asarray(days, float), cfg.min_history)
    t0 = cfg.first_inner_origin
    bank_origins = np.arange(t0, len(z))
    targets = z[t0 + 1:]
    ses_bank = {a: ses_states(z, a)[bank_origins] for a in cfg.ses_alpha}
    gammas = tuple(dict.fromkeys(cfg.ridge_var_gamma + cfg.ridge_var_gamma_expanded))
    var_rows: dict[float, list] = {g: [] for g in gammas}
    for v in bank_origins:
        for g, pred in ridge_var_candidates(z[:v + 1], gammas, cfg.ar_first_transition).items():
            var_rows[g].append(pred)
    var_bank = {g: np.stack(rows) for g, rows in var_rows.items()}
    return {
        "SES": select_by_inner_mse(ses_bank, targets)[0],
        "Ridge VAR(1)": select_by_inner_mse({g: var_bank[g] for g in cfg.ridge_var_gamma}, targets)[0],
        "Ridge VAR(1), expanded grid": select_by_inner_mse(
            {g: var_bank[g] for g in cfg.ridge_var_gamma_expanded}, targets)[0],
    }
