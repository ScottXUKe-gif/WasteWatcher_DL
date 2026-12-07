"""ADR-016 B / 016a: prospective MDE power curves and target-only contrast for C50 vs P-sentinel."""

from __future__ import annotations

import numpy as np
import pandas as pd


def weekly_plant_mse(
    clr: np.ndarray, obs: np.ndarray, out: dict, cal_end: int, *, target_only: bool = False
) -> tuple[np.ndarray, np.ndarray]:
    """Return (mse_pw, n_pw) with shape (P, W_eval) for ridge_combo.

    target_only=False (full_window): visited observed evaluation cells contribute 0 error and G observations.
    target_only=True: only unvisited target cells contribute to both error and count (visited cells -> NaN).
    """
    P, W, _ = clr.shape
    W_ev = W - cal_end
    sse = np.zeros((P, W_ev), float)
    cnt = np.zeros((P, W_ev), float)
    if not target_only:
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
        if target_only:
            cnt[p, j] = float(ok.sum())
    with np.errstate(divide="ignore", invalid="ignore"):
        mse = np.where(cnt > 0, sse / cnt, np.nan)
    return mse, cnt


def decompose_errors(
    mse_c50: np.ndarray, mse_psen: np.ndarray, dropped: np.ndarray, *, label: str = "full_window"
) -> dict[str, float]:
    """Quantify plant-level vs week-level variance components of TX 2024 C50 and P-sentinel errors."""
    with np.errstate(invalid="ignore"):
        mu_c = np.nanmean(mse_c50, axis=1)
        mu_p = np.nanmean(mse_psen, axis=1)
    valid_c = np.isfinite(mu_c)
    valid_p = np.isfinite(mu_p)
    res_c = mse_c50[valid_c] - mu_c[valid_c, None]
    res_p = mse_psen[valid_p] - mu_p[valid_p, None]
    return dict(
        mode=label,
        n_plants_c50=int(valid_c.sum()),
        n_plants_psen=int(valid_p.sum()),
        n_dropped=int(dropped.sum()),
        n_eval_weeks=int(mse_c50.shape[1]),
        c50_mean=float(np.mean(mu_c[valid_c])),
        psen_mean=float(np.mean(mu_p[valid_p])),
        ratio=float(np.mean(mu_c[valid_c]) / np.mean(mu_p[valid_p])),
        c50_between_plant_var=float(np.var(mu_c[valid_c], ddof=1)),
        c50_within_week_var=float(np.nanvar(res_c, ddof=1)),
        psen_between_plant_var=float(np.var(mu_p[valid_p], ddof=1)),
        psen_within_week_var=float(np.nanvar(res_p, ddof=1)),
    )


def _block_week_indices(n_weeks: int, target_w: int, block: int, rng: np.random.Generator) -> np.ndarray:
    b = min(block, n_weeks)
    n_blk = int(np.ceil(target_w / b))
    starts = rng.integers(0, n_weeks - b + 1, size=n_blk)
    return (starts[:, None] + np.arange(b)).ravel()[:target_w]


def ratio_bootstrap_ci(
    a: np.ndarray, b: np.ndarray, B: int, rng: np.random.Generator, *, paired: bool = True
) -> tuple[float, float, float]:
    """Plant-cluster bootstrap 95% CI on mean(a) / mean(b). Returns (pt, lo, hi)."""
    if paired:
        n = len(a)
        idx = rng.integers(0, n, size=(B, n))
        num, denom = a[idx].mean(axis=1), b[idx].mean(axis=1)
    else:
        ia = rng.integers(0, len(a), size=(B, len(a)))
        ib = rng.integers(0, len(b), size=(B, len(b)))
        num, denom = a[ia].mean(axis=1), b[ib].mean(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratios = np.where(denom > 0, num / denom, np.inf)
    lo, hi = np.quantile(ratios, [0.025, 0.975])
    pt = float(a.mean() / b.mean()) if b.mean() > 0 else np.inf
    return pt, float(lo), float(hi)


def mde_power_curves(
    mse_c50: np.ndarray,
    mse_psen: np.ndarray,
    dropped: np.ndarray,
    plant_grid: list[int],
    week_grid: list[int],
    ratio_grid: list[float],
    *,
    target_only: bool = False,
    reps: int = 300,
    boot_draws: int = 800,
    week_block: int = 2,
    seed: int = 20261207,
) -> pd.DataFrame:
    """Prospective power curves across prespecified true MSE ratios r_true < 1 using TX 2024 variance components."""
    W0 = mse_c50.shape[1]
    drop_frac = float(dropped.mean())
    kept_idx, drop_idx = np.flatnonzero(~dropped), np.flatnonzero(dropped)

    with np.errstate(invalid="ignore"):
        mu_c = np.nanmean(mse_c50, axis=1)
        mu_p = np.nanmean(mse_psen, axis=1)
    res_c = np.nan_to_num(mse_c50 - mu_c[:, None], nan=0.0)
    res_p = np.nan_to_num(mse_psen - mu_p[:, None], nan=0.0)

    # Observed ratio under the chosen mode, used purely to rescale C50 to each hypothetical true_ratio
    obs_r = float(np.nanmean(mu_c) / np.nanmean(mu_p[drop_idx] if target_only else mu_p))
    rng = np.random.default_rng(seed)
    rows = []
    for P in plant_grid:
        n_drop = max(2, int(round(P * drop_frac)))
        n_keep = max(1, P - n_drop)
        for W in week_grid:
            for r_true in ratio_grid:
                scale = r_true / obs_r
                wins = 0
                for _ in range(reps):
                    sel_k = rng.choice(kept_idx, size=n_keep, replace=True)
                    sel_d = rng.choice(drop_idx, size=n_drop, replace=True)
                    sel = np.concatenate([sel_k, sel_d])
                    w_idx = _block_week_indices(W0, W, week_block, rng)
                    err_c = np.maximum((mu_c[sel] + res_c[np.ix_(sel, w_idx)].mean(axis=1)) * scale, 0.0)
                    if target_only:
                        err_p = np.maximum(mu_p[sel_d] + res_p[np.ix_(sel_d, w_idx)].mean(axis=1), 0.0)
                        _, _, hi = ratio_bootstrap_ci(err_c, err_p, boot_draws, rng, paired=False)
                    else:
                        err_p = np.maximum(mu_p[sel] + res_p[np.ix_(sel, w_idx)].mean(axis=1), 0.0)
                        err_p[:n_keep] = 0.0
                        _, _, hi = ratio_bootstrap_ci(err_c, err_p, boot_draws, rng, paired=True)
                    wins += int(hi < 1.0)
                rows.append(dict(
                    mode="target_only" if target_only else "full_window",
                    n_plants=int(P), n_dropped=n_drop, n_eval_weeks=int(W),
                    true_ratio=float(r_true), true_reduction_pct=round(100.0 * (1.0 - r_true), 1),
                    reps=reps, power=wins / reps,
                ))
    return pd.DataFrame(rows)


def summarize_mde(curves: pd.DataFrame, target_power: float = 0.80) -> pd.DataFrame:
    """For each (mode, n_plants, n_eval_weeks), interpolate the largest true_ratio achieving target_power (MDE80)."""
    rows = []
    for (mode, P, W), g in curves.groupby(["mode", "n_plants", "n_eval_weeks"], sort=True):
        g = g.sort_values("true_ratio")  # ascending ratio = descending power
        r = g["true_ratio"].to_numpy(float)
        pw = g["power"].to_numpy(float)
        if pw.max() < target_power:
            mde_r = np.nan
        elif pw.min() >= target_power:
            mde_r = float(r[-1])
        else:
            # Linear interpolation on monotonically decreasing power(r)
            idx = int(np.where(pw >= target_power)[0][-1])
            if idx == len(r) - 1:
                mde_r = float(r[-1])
            else:
                frac = (pw[idx] - target_power) / max(pw[idx] - pw[idx + 1], 1e-12)
                mde_r = float(r[idx] + frac * (r[idx + 1] - r[idx]))
        def _at(val: float) -> float:
            s = g.loc[np.isclose(g["true_ratio"], val), "power"]
            return float(s.iloc[0]) if len(s) else float("nan")

        rows.append(dict(
            mode=mode, n_plants=int(P), n_eval_weeks=int(W),
            mde80_ratio=mde_r,
            mde80_reduction_pct=float(100.0 * (1.0 - mde_r)) if np.isfinite(mde_r) else np.nan,
            power_at_r065=_at(0.65),
            power_at_r075=_at(0.75),
            power_at_r085=_at(0.85),
        ))
    return pd.DataFrame(rows)
