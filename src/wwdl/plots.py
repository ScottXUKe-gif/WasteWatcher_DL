"""Figures for rolling-origin forecast experiments. Reads saved npz / csv only."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Fixed categorical order (default palette slots 1-6); every other model is gray.
HIGHLIGHT = {
    "persistence": "#2a78d6",
    "rolling_mean_4": "#eb6834",
    "mean_revert_taxon": "#1baf7a",
    "ridge_ar1": "#eda100",
    "pca_var4": "#e87ba4",
    "pls_var": "#008300",
}
GRAY, INK, MUTED = "#b4b3ad", "#0b0b0b", "#52514e"

plt.rcParams.update({
    "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb", "axes.edgecolor": MUTED,
    "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True,
    "grid.color": "#e6e5e0", "grid.linewidth": 0.6, "axes.spines.top": False,
    "axes.spines.right": False, "font.size": 9, "legend.frameon": False,
})


def color(model: str) -> str:
    return HIGHLIGHT.get(model, GRAY)


def skill_vs_horizon(summary: pd.DataFrame, ref: str = "rolling_mean_4", models=None):
    subsets = summary.subset.unique()
    fig, axes = plt.subplots(1, len(subsets), figsize=(3.4 * len(subsets), 3.2), sharey=True)
    for ax, s in zip(np.atleast_1d(axes), subsets):
        g = summary[summary.subset == s]
        for m in models or g.model.unique():
            r = g[g.model == m].sort_values("h")
            hl = m in HIGHLIGHT
            ax.plot(r.h, r[f"skill_vs_{ref}"], marker="o", ms=4 if hl else 2, lw=2 if hl else 0.8,
                    color=color(m), label=m if hl else None, zorder=3 if hl else 1)
        ax.axhline(0, color=INK, lw=0.8)
        ax.axhline(0.05, color=MUTED, lw=0.8, ls="--")
        ax.set_title(s), ax.set_xlabel("horizon (weeks)")
    np.atleast_1d(axes)[0].set_ylabel(f"skill vs {ref}  (1 − MSE/MSE_ref)")
    np.atleast_1d(axes)[-1].legend(loc="lower left", fontsize=7)
    fig.tight_layout()
    return fig


def paired_fold_diff(folds: pd.DataFrame, h: int, subset: str, ref: str = "rolling_mean_4"):
    g = folds[(folds.h == h) & (folds.subset == subset)]
    piv = g.pivot(index="origin", columns="model", values="mse")
    models = [m for m in piv.columns if m != ref and not m.startswith("shuffle__")]
    diff = piv[models].sub(piv[ref], axis=0)
    order = diff.median().sort_values().index
    fig, ax = plt.subplots(figsize=(7, 0.32 * len(order) + 1))
    for i, m in enumerate(order):
        y = np.full(len(diff), i) + np.random.default_rng(i).uniform(-0.15, 0.15, len(diff))
        ax.scatter(diff[m], y, s=14, color=color(m), alpha=0.8, edgecolor="#fcfcfb", lw=0.5)
        win = (diff[m] < 0).mean()
        ax.text(1.01, i, f"win {win:.0%}", transform=ax.get_yaxis_transform(),
                va="center", fontsize=7, color=MUTED)
    ax.axvline(0, color=INK, lw=0.8)
    ax.set_yticks(range(len(order)), order)
    ax.set_xlabel(f"fold MSE − {ref} MSE   (left = model better)")
    ax.set_title(f"Paired fold-wise difference, h={h}, subset={subset}")
    fig.tight_layout()
    return fig


def per_taxon_distribution(values: pd.DataFrame, title: str, xlabel: str, clip=(-1.5, 1.0)):
    """Histogram per highlighted model of a per-taxon quantity (e.g. R² vs reference)."""
    models = [m for m in HIGHLIGHT if m in values.columns and values[m].std() > 0]
    fig, axes = plt.subplots(1, len(models), figsize=(2.6 * len(models), 2.6), sharey=True)
    bins = np.linspace(*clip, 50)
    for ax, m in zip(np.atleast_1d(axes), models):
        v = values[m].clip(*clip)
        ax.hist(v, bins=bins, color=color(m), edgecolor="#fcfcfb", lw=0.4)
        ax.axvline(0, color=INK, lw=0.8)
        ax.set_title(f"{m}\nmedian {values[m].median():.3f}, >0: {(values[m] > 0).mean():.0%}", fontsize=8)
        ax.set_xlabel(xlabel)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    return fig


def mse_distribution(per_taxon_mse: pd.DataFrame, title: str):
    """Box plot of per-taxon MSE across folds, one box per model, sorted by median."""
    order = per_taxon_mse.median().sort_values().index
    fig, ax = plt.subplots(figsize=(7, 0.32 * len(order) + 1))
    bp = ax.boxplot([per_taxon_mse[m] for m in order], vert=False, showfliers=False, widths=0.6,
                    patch_artist=True, medianprops=dict(color=INK, lw=1.2))
    for patch, m in zip(bp["boxes"], order):
        patch.set_facecolor(color(m)), patch.set_edgecolor(MUTED), patch.set_linewidth(0.6)
    ax.set_yticks(range(1, len(order) + 1), order)
    ax.set_xlabel("per-taxon MSE across folds (CLR², outliers hidden)")
    ax.set_title(title)
    fig.tight_layout()
    return fig


def rolling_trajectories(d: dict, taxa_idx, models, interval_model="ridge_ar1", level_idx=2):
    """Observed CLR series + one-step (h=1) rolling forecasts and the 90% interval."""
    names, origins = list(d["models"]), d["origins"]
    n = len(taxa_idx)
    cols = 4
    rows = int(np.ceil(n / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(3.3 * cols, 2.3 * rows), squeeze=False)
    full = np.full((origins.max() + 1, d["truth"].shape[1]), np.nan)
    full[origins] = d["truth"]
    first = d["last"][0]
    for ax, j in zip(axes.ravel(), taxa_idx):
        obs_t = np.r_[origins[0] - 1, origins]
        obs = np.r_[first[j], d["truth"][:, j]]
        lo, hi = d[f"lo__{interval_model}"][level_idx][:, j], d[f"hi__{interval_model}"][level_idx][:, j]
        ax.fill_between(origins, lo, hi, color=HIGHLIGHT[interval_model], alpha=0.15, lw=0)
        ax.plot(obs_t, obs, color=INK, lw=1.6, marker="o", ms=2.5, label="observed")
        for m in models:
            ax.plot(origins, d["pred"][names.index(m)][:, j], color=color(m), lw=1.2, label=m)
        ax.set_title(str(d["taxon_ids"][j]), fontsize=8)
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    axes[0, 0].legend(fontsize=6, loc="best")
    fig.supxlabel("week index (forecast target)")
    fig.supylabel("CLR abundance")
    fig.tight_layout()
    return fig


def horizon_fans(ds: dict[int, dict], full_clr: np.ndarray, taxa_idx, origin_list, models, taxon_ids):
    """For a few origins: forecast path at h=1,2,4,6 drawn from that origin."""
    hs = sorted(ds)
    cols = 4
    rows = int(np.ceil(len(taxa_idx) / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(3.3 * cols, 2.3 * rows), squeeze=False)
    for ax, j in zip(axes.ravel(), taxa_idx):
        ax.plot(np.arange(full_clr.shape[0]), full_clr[:, j], color=INK, lw=1.4, marker="o", ms=2)
        for o in origin_list:
            ax.axvline(o - 0.5, color=GRAY, lw=0.6, ls=":")
            for m in models:
                pts = []
                for h in hs:
                    d = ds[h]
                    k = np.flatnonzero(d["origins"] == o)
                    if k.size:
                        pts.append((o + h - 1, d["pred"][list(d["models"]).index(m)][k[0], j]))
                if pts:
                    x, y = zip(*[(o - 1, full_clr[o - 1, j])] + pts)
                    ax.plot(x, y, color=color(m), lw=1.2, marker=".", ms=4)
        ax.set_title(str(taxon_ids[j]), fontsize=8)
    for ax in axes.ravel()[len(taxa_idx):]:
        ax.axis("off")
    fig.supxlabel("week index")
    fig.supylabel("CLR abundance")
    fig.tight_layout()
    return fig
