"""Headroom probe v3 before ADR-007 (exploratory, not a gate): joint predictive distributions around ridge_combo,
all fitted inside each fold on its visible pseudo targets (wwdl.cond_joint). One campaign per call.

Usage: python scripts/run_headroom_v3.py experiments/headroom_v3/config.yaml <campaign>
Writes <config dir>/tables/{cells,marginal,fits}_<campaign>.csv.
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from wwdl import cond_joint as CJ
from wwdl import headroom as H
from wwdl.impute_baselines import fit_ridge
from wwdl.impute_data import assign_folds, holdout_cells, make_fold, nowcast_ok
from wwdl.impute_run import _cell_set
from wwdl.tx_data import attach_plants, load_tx
from wwdl.tx_panel import build_panel

ROOT = Path(__file__).resolve().parents[1]


def fold_task(fold, cities, task):
    """Ridge residuals and other-plant innovations for the fold's pseudo (train) and test cells."""
    pseudo = holdout_cells(fold.visible)
    Xtr, etr, ytr, _ = _cell_set(fold, cities, pseudo, task, loo=True)
    ok = np.isfinite(ytr)
    beta = fit_ridge(Xtr[ok], ytr[ok])
    test = fold.test[nowcast_ok(fold.visible, fold.test)] if task == "B" else fold.test
    Xte, ete, yte, _ = _cell_set(fold, cities, test, task)
    U = CJ.innovations(fold, task)
    Ftr, ntr = CJ.other_mean(U, fold.visible, pseudo)
    Fte, nte = CJ.other_mean(U, fold.visible, test)
    return dict(r_tr=np.nan_to_num(ytr - Xtr @ beta), F_tr=Ftr, r_te=yte - Xte @ beta, F_te=Fte, n_oth=nte, test=test,
                h_tr=spread_features(Xtr @ beta, etr, ntr), h_te=spread_features(Xte @ beta, ete, nte),
                ok_tr=np.isfinite(ytr), ok_te=np.isfinite(yte))


def spread_features(mu, est, n_oth):
    """(n, G, 4) log1p |disagreement| between ridge, the plant's own level and the statewide mean; log1p(#others)."""
    ll, st = est["local_level"], est["state"]
    return np.stack([np.log1p(np.abs(st - ll)), np.log1p(np.abs(mu - ll)), np.log1p(np.abs(mu - st)),
                     np.broadcast_to(np.log1p(n_oth)[:, None], mu.shape)], axis=-1)


def marginal(D, nu, tier, levels, k):
    """Per genus spread: homo_genus vs hetero_linear (Gaussian ML), plus t marginals with the joint model's nu."""
    from scipy.stats import t as student
    r, ok = D["r_tr"], D["ok_tr"]
    sd_g = np.sqrt((r ** 2).sum(0) / np.maximum(ok.sum(0), 1)) + 1e-6
    beta = H.fit_hetero(r, ok, np.log(sd_g), D["h_tr"])
    e, oke = np.nan_to_num(D["r_te"]), D["ok_te"]
    sds = {"homo_genus": np.broadcast_to(sd_g, e.shape), "hetero_linear": H.predict_hetero_sd(beta, np.log(sd_g), D["h_te"])}
    rows = []
    for name, sd in sds.items():
        crps = H.crps_gauss(e, 0.0, sd)
        cov = {f"cov{int(100 * lv)}": H.covered(e, 0.0, sd, lv) for lv in levels}
        if name == "homo_genus" and np.isfinite(nu):
            for lv in levels:
                cov[f"cov{int(100 * lv)}_t"] = np.abs(e) <= student.ppf(0.5 + lv / 2, nu) * sd * np.sqrt((nu - 2) / nu)
        for c, (p, t) in enumerate(D["test"]):
            for q in range(5):
                g = (tier == q) & oke[c]
                rows.append(dict(fold=k, plant=int(p), week=int(t), model=name, tier=q, n=int(g.sum()),
                                 crps=crps[c, g].sum(), **{key: v[c, g].sum() for key, v in cov.items()}))
    return rows


def score(M, D, pairs, cfg, seed, k):
    preds = CJ.predictive(M, D["F_te"])
    e = np.nan_to_num(D["r_te"])
    G, m = e.shape[1], cfg["draws"]
    nll = {name: CJ.nll(e, *pr) / G for name, pr in preds.items()}
    rows = []
    for c, (p, t) in enumerate(D["test"]):
        rng = np.random.default_rng([seed, k, c])  # common random numbers across models
        zd, zf, chi = rng.standard_normal((m, G)), rng.standard_normal((m, M["K"])), rng.uniform(size=m)
        for name, (mean, sc, W, d, nu) in preds.items():
            x = CJ.draws(mean[c], sc[c], W, d, nu, zd, zf, chi)
            rows.append(dict(fold=k, plant=int(p), week=int(t), n_oth=int(D["n_oth"][c]), model=name,
                             nll=nll[name][c], mse=float(((e[c] - mean[c]) ** 2).mean()),
                             es=H.energy_score(e[c], x), vs=H.variogram_score(e[c], x, pairs)))
    return rows


def main(cfg_path, camp):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    icfg = yaml.safe_load((ROOT / cfg["impute_config"]).read_text())
    out = Path(cfg_path).parent / "tables"
    out.mkdir(parents=True, exist_ok=True)
    s, X, tax = load_tx(ROOT)
    s = attach_plants(s, ROOT)
    R = icfg["real"]
    pn = build_panel(s, X, tax.index.to_numpy(), camp, R["min_weeks"], R["min_train"][camp], R["min_prevalence"],
                     R["n_fm_genera"])
    cells = holdout_cells(pn.obs)
    fid = assign_folds(cells, icfg["folds"], icfg["fold_seed"])
    G = pn.clr.shape[2]
    sub = np.sort(np.random.default_rng(cfg["seed"]).choice(G, min(cfg["vs_genera"], G), replace=False))
    pairs = np.array([(a, b) for ia, a in enumerate(sub) for b in sub[ia + 1:]])
    tier = pd.qcut(np.nanmean(pn.clr, axis=(0, 1)), 5, labels=False)
    rows, fits, mrows = [], [], []
    for task in icfg["tasks"]:
        for k in range(icfg["folds"]):
            t0 = time.time()
            fold = make_fold(pn.clr, pn.obs, cells, fid, k)
            D = fold_task(fold, pn.cities, task)
            M = CJ.fit_models(D["r_tr"], D["F_tr"], cfg, cfg["seed"] + k)
            fits.append(dict(dataset=camp, task=task, fold=k, n_train=len(D["r_tr"]), alpha=M["alpha"], nu=M["nu"],
                             cscale_slope=M["gam"][1], cscale_slope_cmean=M["gam_c"][1],
                             lambda_cmean=M["lam_b"], lambda_cmean_diag=M["lam_d"]))
            rows += [dict(dataset=camp, task=task, **r) for r in score(M, D, pairs, cfg, cfg["seed"], k)]
            mrows += [dict(dataset=camp, task=task, **r) for r in marginal(D, M["nu"], tier, cfg["levels"], k)]
            print(f"[{camp} {task} fold {k}] alpha={M['alpha']} nu={M['nu']} {time.time() - t0:.0f}s", flush=True)
    pd.DataFrame(rows).to_csv(out / f"cells_{camp}.csv", index=False)
    pd.DataFrame(fits).to_csv(out / f"fits_{camp}.csv", index=False)
    pd.DataFrame(mrows).to_csv(out / f"marginal_{camp}.csv", index=False)
    print("saved", camp, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
