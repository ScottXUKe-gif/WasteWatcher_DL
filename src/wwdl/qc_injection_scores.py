"""ADR-019 scores: `wwdl qc` plus 4 comparison scores, all on the same folds and fold-kept genera.

The `wwdl qc` score reproduces `qc_tool.run_panel_qc` exactly (checked in tests/test_qc_injection.py). Plant medians,
plant means, PCA, ridge weights and residual SDs use the fold's visible cells only.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import cond_joint as CJ
from . import qc_decomp as Q
from .impute_baselines import fit_ridge
from .impute_data import assign_folds, holdout_cells, make_fold
from .impute_run import _cell_set
from .qc_tool import DEFAULT_JOINT, _fold_clr, build_generic_panel


def _plant_median_dev(v: np.ndarray, vis: np.ndarray, p: int, t: int) -> float:
    """|v[p, t] - median over plant p's visible cells|."""
    return float(abs(v[p, t] - np.median(v[p][vis[p]])))


def _pca_spe(clr: np.ndarray, vis: np.ndarray, test, K: int) -> np.ndarray:
    """Squared PCA residual (per genus) of plant-centred CLR; means and PCs fitted on visible cells."""
    P = clr.shape[0]
    mu = np.stack([clr[p][vis[p]].mean(axis=0) if vis[p].any() else np.zeros(clr.shape[2]) for p in range(P)])
    Xv = np.concatenate([clr[p][vis[p]] - mu[p] for p in range(P) if vis[p].any()])
    _, _, Vt = np.linalg.svd(Xv, full_matrices=False)
    V = Vt[:K].T
    out = np.zeros(len(test))
    for i, (p, t) in enumerate(test):
        x = clr[p, t] - mu[p]
        r = x - V @ (V.T @ x)
        out[i] = float(r @ r) / clr.shape[2]
    return out


def score_panel(counts_df: pd.DataFrame, meta_df: pd.DataFrame, *, freq: str = "W", min_prevalence: float = 0.5,
                folds: int = 5, flag_quantile: float = 0.99, seed: int = 0) -> pd.DataFrame:
    """One row per scored cell: wwdl_qc (q_per_genus), d_par, d_perp, flag, and the 4 comparison scores."""
    pn = build_generic_panel(counts_df, meta_df, freq=freq)
    cells = holdout_cells(pn["obs"])
    fid = assign_folds(cells, folds, seed)
    depth = np.log10(np.maximum(pn["raw"].sum(axis=2), 1.0))
    rows = []
    for k in range(folds):
        vis_k = pn["obs"].copy()
        for p, t in cells[fid == k]:
            vis_k[p, t] = False
        keep = (pn["raw"] > 0)[vis_k].mean(axis=0) >= min_prevalence
        clr_k = _fold_clr(pn["raw"], pn["obs"], keep)
        fold = make_fold(clr_k, pn["obs"], cells, fid, k)
        cfg = dict(DEFAULT_JOINT, K=min(DEFAULT_JOINT["K"], max(2, int(keep.sum()) // 10)))

        pseudo = holdout_cells(fold.visible)
        Xtr, _, ytr, _ = _cell_set(fold, pn["cities"], pseudo, "A", loo=True)
        ok = np.isfinite(ytr)
        beta = fit_ridge(Xtr[ok], ytr[ok])
        Xte, _, yte, _ = _cell_set(fold, pn["cities"], fold.test, "A")
        r_tr = np.nan_to_num(ytr - Xtr @ beta)
        r_te = np.nan_to_num(yte - Xte @ beta)
        U = CJ.innovations(fold, "A")
        Ftr, _ = CJ.other_mean(U, fold.visible, pseudo)
        M = CJ.fit_models(r_tr, Ftr, cfg, seed + k)
        f, par, perp, ep, eq = Q.decompose(r_te, M["W"], M["d"])
        thr = Q.flag_threshold(r_te.shape[1], M["nu"], flag_quantile)
        G = r_te.shape[1]
        q_tot = (par + perp) / G
        sd = r_tr.std(axis=0)
        sd = np.where(sd > 1e-12, sd, 1.0)
        diag = ((r_te / sd) ** 2).mean(axis=1)
        spe = _pca_spe(clr_k, fold.visible, fold.test, cfg["K"])
        zf = (pn["raw"][:, :, keep] == 0).mean(axis=2)
        for ci, (p, t) in enumerate(fold.test):
            rows.append(dict(
                sample=pn["ids"][(int(p), int(t))][0], plant=pn["plants"][p], fold=k,
                wwdl_qc=float(q_tot[ci]), flag=bool(q_tot[ci] > thr),
                d_par=float(par[ci] / ep) if ep > 1e-12 else 0.0,
                d_perp=float(perp[ci] / eq) if eq > 1e-12 else 0.0,
                ridge_diag=float(diag[ci]), clr_pca_euclid=float(spe[ci]),
                depth_only=_plant_median_dev(depth, fold.visible, p, t),
                zero_frac_only=_plant_median_dev(zf, fold.visible, p, t),
            ))
    return pd.DataFrame(rows)
