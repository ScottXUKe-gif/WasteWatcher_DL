"""ADR-007 calibrate-then-deploy: fit on a replay of the scenario inside the calibration window, freeze, and
reconstruct the unvisited cells of the evaluation window.

Shapes: clr (P, W, G) with NaN where unobserved; obs / visible (P, W). z is CLR standardised per (plant, genus)
with statistics from a fixed window (warm-up half for the replay, full calibration window for deployment).
"""

from __future__ import annotations

import numpy as np
from scipy.stats import norm, t as student

from . import cond_joint as CJ
from . import headroom as H
from . import sentinel_masks as S
from .impute_baselines import features, fit_ridge
from .impute_data import task_visibility


N0 = 5  # ADR-007a: prior weight (weeks) of the pooled per-genus variance


def normalise(clr, obs, end, n0=N0, min_weeks=3):
    """Per (plant, genus) mean and shrunk SD over the observed cells of weeks [0, end) (ADR-007a), and z.

    s2_pg is the unbiased variance (ddof 1); with df_p = n_p - 1,
    var = (df_p s2_pg + n0 s2_pool_g) / (df_p + n0), s2_pool_g = df_p-weighted mean of s2_pg over plants."""
    n = obs[:, :end].sum(1)
    if (n < min_weeks).any():
        raise ValueError(f"plants with < {min_weeks} observed weeks in the normalisation window: {np.flatnonzero(n < min_weeks)}")
    with np.errstate(invalid="ignore"):
        v = np.where(obs[:, :end, None], clr[:, :end], np.nan)
        mean, var = np.nanmean(v, axis=1), np.nanvar(v, axis=1, ddof=1)
    mean, var = np.nan_to_num(mean), np.nan_to_num(var)
    df = (n - 1)[:, None]
    pool = (df * var).sum(0) / df.sum()
    std = np.sqrt((df * var + n0 * pool) / (df + n0))
    std = np.maximum(std, 1e-6)
    return mean, std, (clr - mean[:, None]) / std[:, None]


def cell_set(z_all, visible, cities, cells, task):
    """Features, simple estimates (incl. carry) and truth for target cells under the task's visibility."""
    z = np.where(visible[..., None], z_all, np.nan)
    X, est, y = [], {k: [] for k in ("carry", "local_level", "state", "city")}, []
    for p, t in cells:
        v = task_visibility(visible, p, t, task)
        f, e = features(z, v, cities, p, t, task)
        past = np.flatnonzero(v[p, :t])
        e["carry"] = z[p, past[-1]] if len(past) else np.zeros(z.shape[2])
        X.append(f); y.append(z_all[p, t])
        for k in est:
            est[k].append(e[k])
    return np.stack(X), {k: np.stack(a) for k, a in est.items()}, np.stack(y)


def fit_joint(r, cell_id, cfg, seed):
    """Shrunk multivariate-t low-rank covariance of residuals r; inner splits keep a cell's repeats together."""
    uniq = np.unique(cell_id)
    grp = dict(zip(uniq, np.random.default_rng(seed).permutation(len(uniq)) % cfg["inner_folds"]))
    gid = np.array([grp[c] for c in cell_id])
    groups = [r[gid == g] for g in range(cfg["inner_folds"])]
    K = int(min(cfg["K"], min(len(r) - len(g) for g in groups) // 4))
    alpha = H.choose_alpha(groups, K, cfg["alpha_grid"])
    nu = CJ.choose_nu(groups, lambda x: H.fit_lowrank(x, K, alpha), [float(x) for x in cfg["nu_grid"]])
    W, d = H.fit_lowrank(r, K, alpha)
    return dict(K=K, alpha=alpha, nu=nu, W=W, d=d)


def fit(clr, obs, cities, scenario, task, warm_end, cal_end, masks, cfg, seed, n0=N0):
    """Replay the scenario in the calibration window (every phase), fit ridge_combo and the joint model."""
    _, _, z = normalise(clr, obs, warm_end, n0)
    X, y, cid = [], [], []
    for ph in range(S.CADENCE.get(scenario, 1)):
        V = S.replay(obs, scenario, warm_end, cal_end, phase=ph, **masks)
        cells = S.targets(obs, V, warm_end, cal_end)
        Xc, _, yc = cell_set(z, V, cities, cells, task)
        X.append(Xc); y.append(yc); cid += [p * obs.shape[1] + t for p, t in cells]
    X, y = np.concatenate(X), np.concatenate(y)
    ok = np.isfinite(y)
    beta = fit_ridge(X[ok], y[ok])
    joint = fit_joint(np.where(ok, y - X @ beta, 0.0), np.array(cid), cfg, seed)
    return dict(beta=beta, n_train=len(y), **joint)


def offset_spatial(z_all, obs, visible, cities, cells, cal_end):
    """Same-week city mean (else state mean) of visible plants plus the plant's calibration offset to it.

    The calibration offset uses the same spatial mean as deployment: only the kept plants (those visited in the
    evaluation window) contribute, so a city whose plants are all dropped falls back to the state mean in both."""
    kept = visible[:, cal_end:].any(1)
    cal_vis = obs & kept[:, None]
    def spatial(vis, p, t):
        others = vis[:, t].copy(); others[p] = False
        same = others & (cities == cities[p])
        use = same if same.any() else others
        return z_all[use, t].mean(0) if use.any() else np.zeros(z_all.shape[2])
    out = []
    for p, t in cells:
        cal = [w for w in range(cal_end) if obs[p, w]]
        off = np.mean([z_all[p, w] - spatial(cal_vis, p, w) for w in cal], axis=0)
        out.append(spatial(visible, p, t) + off)
    return np.stack(out)


def deploy(clr, obs, cities, scenario, task, cal_end, masks, model, n0=N0):
    """Frozen model on the evaluation window: predictions (z), truth (z), CLR statistics and joint scores.

    nll is per genus on the CLR scale (z-scale NLL plus the log-SD Jacobian of each target's plant)."""
    mean, std, z = normalise(clr, obs, cal_end, n0)
    V = S.deployment(obs, scenario, cal_end, **masks)
    cells = S.targets(obs, V, cal_end, obs.shape[1])
    X, est, y = cell_set(z, V, cities, cells, task)
    pred = {"carry": est["carry"], "local_level": est["local_level"], "state": est["state"], "ridge_combo": X @ model["beta"]}
    if scenario.startswith("P"):
        pred["offset_spatial"] = offset_spatial(z, obs, V, cities, cells, cal_end)
    js = joint_scores(y, pred["ridge_combo"], model)
    js["nll"] = js["nll"] + np.log(std[cells[:, 0]]).mean(axis=1)
    return dict(cells=cells, visible=V, y=y, pred=pred, mean=mean, std=std, **js)


def joint_scores(y, mu, model, levels=(0.8, 0.95)):
    """Marginal t-interval coverage (per cell x genus) and joint t NLL per genus of the ridge residuals."""
    ok = np.isfinite(y)
    e = np.where(ok, y - mu, 0.0)
    W, d, nu = model["W"], model["d"], model["nu"]
    sd = np.sqrt((W ** 2).sum(1) + d)
    cov = {}
    for lv in levels:
        q = student.ppf(0.5 + lv / 2, nu) * np.sqrt((nu - 2) / nu) if np.isfinite(nu) else norm.ppf(0.5 + lv / 2)
        cov[f"cov{int(100 * lv)}"] = (np.abs(e) <= q * sd) & ok
    qf, ld = H.quad_logdet(e, W, d)
    return dict(ok=ok, nll=H.t_nll_from(qf, ld, e.shape[1], nu) / e.shape[1], **cov)
