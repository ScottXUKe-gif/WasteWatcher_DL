"""ADR-016 A: causal public-health decision metrics (trend direction, surge alerting, onset lag)."""

from __future__ import annotations

import numpy as np
import pandas as pd


def auroc_binary(y_true: np.ndarray, scores: np.ndarray) -> float:
    """Exact AUROC via average ranks (Mann-Whitney U); NaN if only one class present."""
    ok = np.isfinite(y_true) & np.isfinite(scores)
    y, s = y_true[ok].astype(bool), scores[ok].astype(float)
    n_pos = int(y.sum())
    n_neg = len(y) - n_pos
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = pd.Series(s).rank(method="average").to_numpy()
    return float((ranks[y].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def classification_rates(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    """Accuracy, balanced accuracy, sensitivity, specificity, precision, and F1."""
    ok = np.isfinite(y_true) & np.isfinite(y_pred)
    yt, yp = y_true[ok].astype(bool), y_pred[ok].astype(bool)
    tp = int((yt & yp).sum())
    tn = int((~yt & ~yp).sum())
    fp = int((~yt & yp).sum())
    fn = int((yt & ~yp).sum())
    n = tp + tn + fp + fn
    sens = tp / (tp + fn) if (tp + fn) else np.nan
    spec = tn / (tn + fp) if (tn + fp) else np.nan
    prec = tp / (tp + fp) if (tp + fp) else np.nan
    f1 = 2 * tp / (2 * tp + fp + fn) if (2 * tp + fp + fn) else np.nan
    bal = 0.5 * (sens + spec) if np.isfinite(sens) and np.isfinite(spec) else np.nan
    return dict(
        n=n, n_pos=tp + fn, acc=float((tp + tn) / n) if n else np.nan,
        bal_acc=float(bal), sens=float(sens), spec=float(spec), prec=float(prec), f1=float(f1),
    )


def causal_trend_directions(series: np.ndarray, cal_end: int, window: int = 3) -> np.ndarray:
    """For (..., W, V) series, return boolean rising indicator series[..., t] > mean(t-window..t-1) on eval weeks."""
    W = series.shape[-2]
    out = np.full(series.shape[:-2] + (W - cal_end, series.shape[-1]), np.nan)
    for j, t in enumerate(range(cal_end, W)):
        lo = max(0, t - window)
        with np.errstate(invalid="ignore"):
            ref = np.nanmean(series[..., lo:t, :], axis=-2)
        cur = series[..., t, :]
        ok = np.isfinite(cur) & np.isfinite(ref)
        out[..., j, :] = np.where(ok, (cur > ref).astype(float), np.nan)
    return out


def build_operational_series(
    z_true: np.ndarray, obs: np.ndarray, cells: np.ndarray, pred_z: np.ndarray, virus_idx: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (truth_z, op_z, is_target) with shape (P, W, V), NaN where unobserved."""
    P, W, _ = z_true.shape
    V = len(virus_idx)
    truth = np.where(obs[..., None], z_true[:, :, virus_idx], np.nan)
    op = truth.copy()
    is_target = np.zeros((P, W), bool)
    for i, (p, t) in enumerate(cells):
        op[p, t] = pred_z[i, virus_idx]
        is_target[p, t] = True
    return truth, op, is_target


def eval_plant_level(
    truth_z: np.ndarray,
    op_z: np.ndarray,
    is_target: np.ndarray,
    cal_end: int,
    *,
    view: str = "all_eval",
    window: int = 3,
    threshold: float = 1.0,
) -> dict[str, float]:
    """Evaluate plant-week trend accuracy and surge alerting on 'all_eval' or 'nowcast_only' cells."""
    t_dir = causal_trend_directions(truth_z, cal_end, window)
    p_dir = causal_trend_directions(op_z, cal_end, window)
    tz = truth_z[:, cal_end:]
    pz = op_z[:, cal_end:]
    mask = np.isfinite(tz)
    if view == "nowcast_only":
        mask = mask & is_target[:, cal_end:, None]
    tr = classification_rates(t_dir[mask], p_dir[mask])
    yt = (tz[mask] > threshold).astype(float)
    yp = (pz[mask] > threshold).astype(float)
    sg = classification_rates(yt, yp)
    return dict(
        n_trend=tr["n"], trend_acc=tr["acc"], trend_bal_acc=tr["bal_acc"],
        n_surge_eval=sg["n"], n_surge_pos=sg["n_pos"], surge_auroc=auroc_binary(yt, pz[mask]),
        surge_sens=sg["sens"], surge_spec=sg["spec"], surge_prec=sg["prec"], surge_f1=sg["f1"],
    )


def eval_network_level(
    truth_z: np.ndarray, op_z: np.ndarray, cal_end: int, *, window: int = 3, threshold: float = 0.5
) -> dict[str, float]:
    """Evaluate statewide weekly network-mean virus curves across observed plants."""
    with np.errstate(invalid="ignore"):
        net_t = np.nanmean(truth_z, axis=0)  # (W, V)
        net_p = np.nanmean(op_z, axis=0)
    t_dir = causal_trend_directions(net_t, cal_end, window)
    p_dir = causal_trend_directions(net_p, cal_end, window)
    tr = classification_rates(t_dir.ravel(), p_dir.ravel())
    tz, pz = net_t[cal_end:], net_p[cal_end:]
    ok = np.isfinite(tz) & np.isfinite(pz)
    yt = (tz[ok] > threshold).astype(float)
    yp = (pz[ok] > threshold).astype(float)
    sg = classification_rates(yt, yp)
    return dict(
        n_trend=tr["n"], trend_acc=tr["acc"], trend_bal_acc=tr["bal_acc"],
        n_surge_eval=sg["n"], n_surge_pos=sg["n_pos"], surge_auroc=auroc_binary(yt, pz[ok]),
        surge_sens=sg["sens"], surge_spec=sg["spec"], surge_prec=sg["prec"], surge_f1=sg["f1"],
    )


def surge_onset_lags(
    truth_z: np.ndarray, op_z: np.ndarray, cal_end: int, threshold: float = 1.0, max_lag: int = 3
) -> dict[str, float]:
    """For each (plant, virus) surge onset in eval weeks, compute detection rate and median lag (weeks)."""
    P, W, V = truth_z.shape
    lags, detected_1w, n_onsets = [], 0, 0
    for p in range(P):
        for v in range(V):
            tr, pr = truth_z[p, :, v], op_z[p, :, v]
            for t in range(cal_end, W):
                if np.isfinite(tr[t]) and tr[t] > threshold and (t == 0 or not np.isfinite(tr[t - 1]) or tr[t - 1] <= threshold):
                    n_onsets += 1
                    hit = None
                    for dt in range(-1, max_lag + 1):
                        tw = t + dt
                        if cal_end <= tw < W and np.isfinite(pr[tw]) and pr[tw] > threshold:
                            hit = dt
                            break
                    if hit is not None:
                        lags.append(hit)
                        if abs(hit) <= 1:
                            detected_1w += 1
                    break  # first surge onset per (plant, virus)
    return dict(
        n_onsets=n_onsets,
        detected_within_1w=float(detected_1w / n_onsets) if n_onsets else np.nan,
        detected_within_3w=float(len(lags) / n_onsets) if n_onsets else np.nan,
        median_lag_weeks=float(np.median(lags)) if lags else np.nan,
    )


def plant_cluster_ci(
    truth_z: np.ndarray,
    op_a: np.ndarray,
    op_b: np.ndarray,
    is_target: np.ndarray,
    cal_end: int,
    *,
    view: str,
    window: int = 3,
    threshold: float = 1.0,
    B: int = 2000,
    seed: int = 20261207,
) -> dict[str, float]:
    """Plant-cluster bootstrap 95% CIs for trend_acc and surge_auroc of op_a and (op_a - op_b)."""
    P = truth_z.shape[0]
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, P, size=(B, P))
    ta, da, sa, ds = np.empty(B), np.empty(B), np.empty(B), np.empty(B)
    for b in range(B):
        sel = idx[b]
        ra = eval_plant_level(truth_z[sel], op_a[sel], is_target[sel], cal_end, view=view, window=window, threshold=threshold)
        rb = eval_plant_level(truth_z[sel], op_b[sel], is_target[sel], cal_end, view=view, window=window, threshold=threshold)
        ta[b], da[b] = ra["trend_acc"], ra["trend_acc"] - rb["trend_acc"]
        sa[b], ds[b] = ra["surge_auroc"], ra["surge_auroc"] - rb["surge_auroc"]
    q = lambda x: tuple(float(v) for v in np.nanquantile(x, [0.025, 0.975]))
    t_lo, t_hi = q(ta)
    dt_lo, dt_hi = q(da)
    s_lo, s_hi = q(sa)
    ds_lo, ds_hi = q(ds)
    return dict(
        trend_acc_lo=t_lo, trend_acc_hi=t_hi, d_trend_lo=dt_lo, d_trend_hi=dt_hi,
        auroc_lo=s_lo, auroc_hi=s_hi, d_auroc_lo=ds_lo, d_auroc_hi=ds_hi,
    )
