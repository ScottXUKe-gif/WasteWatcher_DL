"""ADR-016 B: statistical power analysis for distinguishing cadence cuts (C50) from plant drops (P-sentinel)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import sentinel_masks as S
from . import sentinel_run as R
from .impute_baselines import fit_ridge


def weekly_plant_mse(clr: np.ndarray, obs: np.ndarray, out: dict, cal_end: int) -> tuple[np.ndarray, np.ndarray]:
    """Return (mse_pw, n_pw) with shape (P, W_eval): full-window per-(plant, week) CLR MSE of ridge_combo.

    Visited observed evaluation cells contribute 0 error and G observations; unvisited observed cells contribute
    their ridge_combo squared CLR error; unobserved cells contribute 0 error and 0 observations.
    """
    P, W, G = clr.shape
    W_ev = W - cal_end
    sse = np.zeros((P, W_ev), float)
    cnt = np.zeros((P, W_ev), float)
    for p in range(P):
        for j, t in enumerate(range(cal_end, W)):
            if obs[p, t]:
                cnt[p, j] = float(np.isfinite(clr[p, t]).sum())
    pr_clr = out["pred"]["ridge_combo"] * out["std"][out["cells"][:, 0]] + out["mean"][out["cells"][:, 0]]
    for i, (p, t) in enumerate(out["cells"]):
        j = int(t) - cal_end
        ok = out["ok"][i]
        diff = np.where(ok, pr_clr[i] - np.nan_to_num(clr[p, t]), 0.0)
        sse[p, j] = float((diff ** 2).sum())
    with np.errstate(divide="ignore", invalid="ignore"):
        mse = np.where(cnt > 0, sse / cnt, np.nan)
    return mse, cnt


def decompose_errors(mse_c50: np.ndarray, mse_psen: np.ndarray, dropped: np.ndarray) -> dict[str, float]:
    """Quantify plant-level vs week-level variance components of TX 2024 C50 and P-sentinel errors."""
    mu_c, mu_p = np.nanmean(mse_c50, axis=1), np.nanmean(mse_psen, axis=1)
    res_c, res_p = mse_c50 - mu_c[:, None], mse_psen - mu_p[:, None]
    return dict(
        n_plants=int(len(dropped)), n_dropped=int(dropped.sum()), n_eval_weeks=int(mse_c50.shape[1]),
        c50_mean=float(np.mean(mu_c)), psen_mean=float(np.mean(mu_p)), ratio=float(np.mean(mu_c) / np.mean(mu_p)),
        c50_between_plant_var=float(np.var(mu_c, ddof=1)), c50_within_week_var=float(np.nanvar(res_c, ddof=1)),
        psen_between_plant_var=float(np.var(mu_p, ddof=1)),
        psen_dropped_between_var=float(np.var(mu_p[dropped], ddof=1)),
        psen_dropped_within_var=float(np.nanvar(res_p[dropped], ddof=1)),
    )


def _block_week_indices(n_weeks: int, target_w: int, block: int, rng: np.random.Generator) -> np.ndarray:
    b = min(block, n_weeks)
    n_blk = int(np.ceil(target_w / b))
    starts = rng.integers(0, n_weeks - b + 1, size=n_blk)
    return (starts[:, None] + np.arange(b)).ravel()[:target_w]


def _ratio_ci_excludes_one(a: np.ndarray, b: np.ndarray, B: int, rng: np.random.Generator) -> tuple[bool, bool, float]:
    """Plant-cluster bootstrap 95% CI on mean(a) / mean(b). Returns (ci_hi < 1, ci_lo > 1, ratio)."""
    n = len(a)
    idx = rng.integers(0, n, size=(B, n))
    denom = b[idx].mean(axis=1)
    num = a[idx].mean(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratios = np.where(denom > 0, num / denom, np.inf)
    lo, hi = np.quantile(ratios, [0.025, 0.975])
    pt = float(a.mean() / b.mean()) if b.mean() > 0 else np.inf
    return bool(hi < 1.0), bool(lo > 1.0), pt


def resampling_power_grid(
    mse_c50: np.ndarray,
    mse_psen: np.ndarray,
    dropped: np.ndarray,
    plant_grid: list[int],
    week_grid: list[int],
    *,
    reps: int = 400,
    boot_draws: int = 1000,
    week_block: int = 2,
    seed: int = 20261207,
) -> pd.DataFrame:
    """Estimate statistical power over (P, W_eval) by variance-component resampling of TX 2024 errors."""
    P0, W0 = mse_c50.shape
    drop_frac = float(dropped.mean())
    kept_idx = np.flatnonzero(~dropped)
    drop_idx = np.flatnonzero(dropped)

    mu_c = np.nanmean(mse_c50, axis=1)
    mu_p = np.nanmean(mse_psen, axis=1)
    res_c = np.nan_to_num(mse_c50 - mu_c[:, None], nan=0.0)
    res_p = np.nan_to_num(mse_psen - mu_p[:, None], nan=0.0)

    rng = np.random.default_rng(seed)
    rows = []
    for P in plant_grid:
        n_drop = max(1, int(round(P * drop_frac)))
        n_keep = max(1, P - n_drop)
        for W in week_grid:
            wins_c50, wins_psen, pts = 0, 0, []
            for _ in range(reps):
                sel_k = rng.choice(kept_idx, size=n_keep, replace=True)
                sel_d = rng.choice(drop_idx, size=n_drop, replace=True)
                sel = np.concatenate([sel_k, sel_d])
                w_idx = _block_week_indices(W0, W, week_block, rng)
                err_c = np.maximum(mu_c[sel] + res_c[np.ix_(sel, w_idx)].mean(axis=1), 0.0)
                err_p = np.maximum(mu_p[sel] + res_p[np.ix_(sel, w_idx)].mean(axis=1), 0.0)
                err_p[:n_keep] = 0.0
                c_win, p_win, pt = _ratio_ci_excludes_one(err_c, err_p, boot_draws, rng)
                wins_c50 += int(c_win)
                wins_psen += int(p_win)
                pts.append(pt)
            rows.append(dict(
                n_plants=int(P), n_dropped=n_drop, n_eval_weeks=int(W), reps=reps,
                power_c50=wins_c50 / reps, power_two_sided=(wins_c50 + wins_psen) / reps,
                median_ratio=float(np.median(pts)), iqr_ratio=float(np.subtract(*np.percentile(pts, [75, 25]))),
            ))
    return pd.DataFrame(rows)


def _make_calibrated_panel(P: int, W: int, G: int, rng: np.random.Generator):
    """Compact TX-calibrated spatiotemporal panel (2-3 plants/city, shared state/city shocks + low-rank t noise)."""
    n_cities = max(2, int(round(P / 2.33)))
    cities = np.array([f"C{i % n_cities}" for i in range(P)])
    ci = pd.factorize(cities)[0]
    phi_p, phi_s, phi_c = 0.85, 0.70, 0.65
    state = np.zeros((W, G))
    city = np.zeros((n_cities, W, G))
    plant = np.zeros((P, W, G))
    for t in range(1, W):
        state[t] = phi_s * state[t - 1] + 0.55 * rng.normal(size=G)
        city[:, t] = phi_c * city[:, t - 1] + 0.45 * rng.normal(size=(n_cities, G))
        plant[:, t] = phi_p * plant[:, t - 1] + 0.50 * rng.normal(size=(P, G))
    K = 8
    load = rng.normal(0, 0.35, size=(G, K))
    fac = rng.standard_t(df=10, size=(P, W, K)) * np.sqrt(8.0 / 10.0)
    noise = fac @ load.T + 0.65 * rng.normal(size=(P, W, G))
    clr = state[None, :, :] + city[ci] + plant + noise
    obs = rng.random((P, W)) > 0.08
    obs[:, :4] = True
    clr = np.where(obs[..., None], clr, np.nan)
    plants = np.array([f"P{i:03d}" for i in range(P)])
    return plants, cities, clr, obs


def _fit_beta_only(clr, obs, cities, scenario, warm_end, cal_end, masks, n0=5):
    _, _, z = R.normalise(clr, obs, warm_end, n0)
    X, y = [], []
    for ph in range(S.CADENCE.get(scenario, 1)):
        V = S.replay(obs, scenario, warm_end, cal_end, phase=ph, **masks)
        cells = S.targets(obs, V, warm_end, cal_end)
        if not len(cells):
            continue
        Xc, _, yc = R.cell_set(z, V, cities, cells, "B")
        X.append(Xc); y.append(yc)
    X, y = np.concatenate(X), np.concatenate(y)
    ok = np.isfinite(y)
    return fit_ridge(X[ok], y[ok])


def _eval_plant_full_mse(clr, obs, cities, scenario, cal_end, masks, beta, n0=5) -> np.ndarray:
    mean, std, z = R.normalise(clr, obs, cal_end, n0)
    V = S.deployment(obs, scenario, cal_end, **masks)
    cells = S.targets(obs, V, cal_end, obs.shape[1])
    X, _, _ = R.cell_set(z, V, cities, cells, "B")
    pr_clr = (X @ beta) * std[cells[:, 0]] + mean[cells[:, 0]]
    sse = np.zeros(len(obs), float)
    for i, (p, t) in enumerate(cells):
        ok = np.isfinite(clr[p, t])
        sse[p] += float(np.where(ok, (pr_clr[i] - np.nan_to_num(clr[p, t])) ** 2, 0.0).sum())
    denom = np.isfinite(clr[:, cal_end:]).sum(axis=(1, 2))
    return sse / np.maximum(denom, 1)


def generative_power_check(
    points: list[tuple[int, int]], *, G: int = 80, cal_end: int = 10, reps: int = 40, boot_draws: int = 1000, seed: int = 99
) -> pd.DataFrame:
    """End-to-end calibrate-then-deploy ridge_combo power check on TX-calibrated synthetic panels."""
    rng = np.random.default_rng(seed)
    rows = []
    for P, W_eval in points:
        wins, ratios = 0, []
        for _ in range(reps):
            plants, cities, clr, obs = _make_calibrated_panel(P, cal_end + W_eval, G, rng)
            m_c50 = dict(groups=S.cadence_groups(plants, cities, 2))
            m_psen = dict(drop=S.sentinel_drop(plants, cities, obs, cal_end))
            b_c = _fit_beta_only(clr, obs, cities, "C50", cal_end // 2, cal_end, m_c50)
            b_p = _fit_beta_only(clr, obs, cities, "P-sentinel", cal_end // 2, cal_end, m_psen)
            e_c = _eval_plant_full_mse(clr, obs, cities, "C50", cal_end, m_c50, b_c)
            e_p = _eval_plant_full_mse(clr, obs, cities, "P-sentinel", cal_end, m_psen, b_p)
            c_win, _, pt = _ratio_ci_excludes_one(e_c, e_p, boot_draws, rng)
            wins += int(c_win)
            ratios.append(pt)
        rows.append(dict(
            n_plants=int(P), n_eval_weeks=int(W_eval), reps=reps,
            power_c50=wins / reps, median_ratio=float(np.median(ratios)),
        ))
    return pd.DataFrame(rows)
