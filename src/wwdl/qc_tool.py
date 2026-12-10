"""Standalone multi-site sample QC tool: exact orthogonal Mahalanobis decomposition on count tables."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import cond_joint as CJ
from . import qc_decomp as Q
from .impute_baselines import fit_ridge
from .impute_data import assign_folds, holdout_cells, make_fold
from .impute_run import _cell_set
from .transform import clr_transform
from .wwscan_data import half_week_slots


DEFAULT_JOINT = dict(
    K=10, inner_folds=4, alpha_grid=[0.0, 0.25, 0.5, 0.75, 1.0],
    nu_grid=[4, 6, 10, 20, 50, float("inf")], lambda_grid=[1.0, 10.0, 100.0],
)


def build_generic_panel(counts_df: pd.DataFrame, meta_df: pd.DataFrame, *, freq: str = "W"):
    """Aggregate sample x taxon raw counts onto a (plant, time-slot) grid without global taxon filtering."""
    meta = meta_df.copy()
    meta["sample"] = meta["sample"].astype(str)
    meta["plant"] = meta["plant"].astype(str)
    meta["date"] = pd.to_datetime(meta["date"])
    meta["city"] = meta["city"].astype(str) if "city" in meta.columns else "network"
    meta["slot"] = half_week_slots(meta["date"]) if freq == "halfwk" else meta["date"].dt.to_period("W-SUN").dt.start_time

    counts = counts_df.copy()
    counts.index = counts.index.astype(str)
    meta = meta.loc[meta["sample"].isin(counts.index)].reset_index(drop=True)
    X = counts.loc[meta["sample"]].to_numpy(dtype=float)
    taxa = counts.columns.to_numpy(dtype=str)

    plants = np.array(sorted(meta["plant"].unique()))
    cities = np.array([meta.loc[meta["plant"] == p, "city"].iloc[0] for p in plants])
    slots = pd.DatetimeIndex(sorted(meta["slot"].unique()))
    P, W, Gall = len(plants), len(slots), X.shape[1]
    raw = np.zeros((P, W, Gall), float)
    obs = np.zeros((P, W), bool)
    ids: dict[tuple[int, int], list[str]] = {}
    p_map, s_map = {p: i for i, p in enumerate(plants)}, {s: j for j, s in enumerate(slots)}
    for i, r in enumerate(meta.itertuples()):
        p, j = p_map[r.plant], s_map[r.slot]
        raw[p, j] += X[i]
        obs[p, j] = True
        ids.setdefault((p, j), []).append(r.sample)
    return dict(plants=plants, cities=cities, slots=slots, obs=obs, raw=raw, taxa=taxa, ids=ids)


def _fold_clr(raw: np.ndarray, obs: np.ndarray, keep: np.ndarray) -> np.ndarray:
    """Per-sample adaptive CLR restricted to fold-selected taxa (no cross-sample leakage)."""
    P, W, _ = raw.shape
    sub = raw[:, :, keep]
    clr = np.full(sub.shape, np.nan, float)
    for p in range(P):
        for t in range(W):
            if obs[p, t]:
                clr[p, t] = clr_transform(sub[p, t : t + 1])[0]
    return clr


def _fold_signs(cols: np.ndarray, W: np.ndarray, cols0: np.ndarray, W0: np.ndarray) -> np.ndarray:
    """Factor signs for this fold, aligned to the reference fold on the genera both folds kept."""
    _, i, i0 = np.intersect1d(cols, cols0, return_indices=True)
    k = min(W.shape[1], W0.shape[1])
    sgn = np.ones(W.shape[1])
    if len(i) and k:
        sgn[:k], _ = Q.align_signs(W[i, :k], W0[i0, :k])
    return sgn


def _profile_label(d_par: float, d_perp: float) -> str:
    if d_par >= 2.0 and d_perp >= 2.0:
        return "shared+specific"
    return "shared_dominant" if d_par >= d_perp else "taxon_specific_dominant"


def run_panel_qc(
    counts_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    *,
    freq: str = "W",
    min_prevalence: float = 0.5,
    folds: int = 5,
    flag_quantile: float = 0.99,
    seed: int = 0,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Run strictly leak-free K-fold CV ridge_combo + shrunk low-rank t orthogonal Mahalanobis QC.

    Taxon prevalence filtering, standardization, ridge weights, and low-rank t covariance are all
    fitted strictly on each fold's visible (training) cells only.
    """
    pn = build_generic_panel(counts_df, meta_df, freq=freq)
    cells = holdout_cells(pn["obs"])
    if len(cells) < folds:
        raise ValueError(f"Too few interior plant-time cells ({len(cells)}) for {folds}-fold CV.")
    fid = assign_folds(cells, folds, seed)

    rows, W0 = [], None
    for k in range(folds):
        vis_k = pn["obs"].copy()
        for p, t in cells[fid == k]:
            vis_k[p, t] = False
        keep = (pn["raw"] > 0)[vis_k].mean(axis=0) >= min_prevalence
        if int(keep.sum()) < 5:
            raise ValueError(f"Fold {k}: only {int(keep.sum())} taxa pass min_prevalence={min_prevalence}.")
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
        W, d, nu = M["W"], M["d"], M["nu"]
        f, par, perp, ep, eq = Q.decompose(r_te, W, d)
        if W.shape[1] > 0:
            W0 = (np.flatnonzero(keep), W) if W0 is None else W0
            sgn = _fold_signs(np.flatnonzero(keep), W, *W0)
        else:
            sgn = np.zeros(0)
        thr = Q.flag_threshold(r_te.shape[1], nu, flag_quantile)
        q_tot = (par + perp) / r_te.shape[1]
        for ci, (p, t) in enumerate(fold.test):
            dp = float(par[ci] / ep) if ep > 1e-12 else 0.0
            dq = float(perp[ci] / eq) if eq > 1e-12 else 0.0
            f1 = float(f[ci, 0] * sgn[0]) if f.shape[1] > 0 else 0.0
            raw_c = pn["raw"][p, t]
            tot = float(raw_c.sum())
            zf = float((raw_c[keep] == 0).mean())
            rows.append(dict(
                plant=pn["plants"][p], city=pn["cities"][p], slot=str(pn["slots"][t].date()),
                samples=";".join(pn["ids"].get((int(p), int(t)), [])), fold=k, n_taxa_fold=int(keep.sum()),
                q_per_genus=float(q_tot[ci]), flag_threshold=thr, flag=bool(q_tot[ci] > thr),
                d_par=dp, d_perp=dq, profile=_profile_label(dp, dq),
                f1=f1, log10_depth=float(np.log10(max(tot, 1.0))), zero_frac=zf,
            ))

    scores = pd.DataFrame(rows).sort_values("q_per_genus", ascending=False).reset_index(drop=True)
    flags = scores[scores["flag"]].reset_index(drop=True)
    return scores, flags


def plot_qc_summary(scores: pd.DataFrame, out_png: Path) -> None:
    """Save a 2-panel QC diagnostic figure (d_par vs d_perp; q_per_genus vs depth)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.2))
    fl = scores["flag"].to_numpy()

    ax = axes[0]
    ax.scatter(scores.loc[~fl, "d_par"], scores.loc[~fl, "d_perp"], s=24, c="#3b6ea8", alpha=0.65, label="Normal")
    ax.scatter(scores.loc[fl, "d_par"], scores.loc[fl, "d_perp"], s=48, c="#d6862a", edgecolor="k", lw=0.6, label=f"Flagged (n={int(fl.sum())})")
    for r in scores.loc[fl].head(8).itertuples():
        ax.annotate(f"{r.plant} {r.slot}", (r.d_par, r.d_perp), xytext=(4, 3), textcoords="offset points", fontsize=7.5)
    ax.axvline(1.0, color="#8c8c8c", ls=":", lw=0.8)
    ax.axhline(1.0, color="#8c8c8c", ls=":", lw=0.8)
    ax.set_xlabel("Shared-factor deviation (δ²∥ / E[δ²∥])")
    ax.set_ylabel("Taxon-specific deviation (δ²⊥ / E[δ²⊥])")
    ax.set_title("A. Orthogonal Mahalanobis QC decomposition")
    ax.legend(frameon=False, fontsize=8.5)

    ax = axes[1]
    ax.scatter(scores.loc[~fl, "log10_depth"], scores.loc[~fl, "q_per_genus"], s=24, c="#3b6ea8", alpha=0.65)
    ax.scatter(scores.loc[fl, "log10_depth"], scores.loc[fl, "q_per_genus"], s=48, c="#d6862a", edgecolor="k", lw=0.6)
    ax.axhline(float(scores["flag_threshold"].median()), color="k", ls="--", lw=1.0, label="99th-pct F threshold")
    ax.set_xlabel("log10(total reads)")
    ax.set_ylabel("Total Mahalanobis score (q / G)")
    ax.set_title("B. Anomalies flagged independently of sequencing depth")
    ax.legend(frameon=False, fontsize=8.5)

    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
