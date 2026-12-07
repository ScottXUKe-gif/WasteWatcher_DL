"""ADR-016 C runner: plant, week-block, and two-way bootstraps for the borrowing spectrum.

Usage:
    python scripts/run_synchrony_boot.py experiments/synchrony_boot_v1/config.yaml
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

from wwdl import synchrony as Y
from wwdl.synchrony_boot import bootstrap_borrowing_diffs, cell_errors
from wwdl.tx_data import attach_plants, load_tx
from wwdl.tx_panel import build_panel

ROOT = Path(__file__).resolve().parents[1]


def _plot_forest(df: pd.DataFrame, out_png: Path) -> None:
    groups = list(df.group.unique())
    schemes = ["genus", "plant", "week_block", "two_way"]
    colors = {"genus": "#8c8c8c", "plant": "#3b6ea8", "week_block": "#2a9d8f", "two_way": "#d6862a"}
    camps = list(df.dataset.unique())
    fig, axes = plt.subplots(1, len(camps), figsize=(9.5, 4.2), sharey=True)
    if len(camps) == 1:
        axes = [axes]
    offsets = np.linspace(-0.24, 0.24, len(schemes))
    for ax, camp in zip(axes, camps):
        sub = df[df.dataset == camp]
        ax.axvline(0.0, color="k", lw=0.8, ls="--")
        for gi, grp in enumerate(groups):
            for si, sc in enumerate(schemes):
                r = sub[(sub.group == grp) & (sub.scheme == sc)].iloc[0]
                y = gi + offsets[si]
                ax.errorbar(
                    r.diff_vs_bacteria, y, xerr=[[r.diff_vs_bacteria - r.lo], [r.hi - r.diff_vs_bacteria]],
                    fmt="o", ms=4.5, color=colors[sc], capsize=2.5, label=sc if (gi == 0 and camp == camps[0]) else None,
                )
        ax.set_yticks(range(len(groups)))
        ax.set_yticklabels(groups)
        ax.invert_yaxis()
        ax.set_title(camp)
        ax.set_xlabel("Abundance-stratified Δ borrowing gain vs Bacteria")
    axes[0].legend(title="Bootstrap", fontsize=8, frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(out_png, dpi=160)
    plt.close(fig)


def main(cfg_path: str) -> None:
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    icfg = yaml.safe_load((ROOT / cfg["impute_config"]).read_text())
    out_dir = Path(cfg_path).parent
    (out_dir / "tables").mkdir(parents=True, exist_ok=True)
    (out_dir / "figures").mkdir(parents=True, exist_ok=True)

    ref_genus = pd.read_csv(ROOT / cfg["ref_synchrony_genus"])
    ref_strat = pd.read_csv(ROOT / cfg["ref_synchrony_stratified"])

    s, X, tax = load_tx(ROOT)
    s = attach_plants(s, ROOT)
    R = icfg["real"]
    frames, checks = [], []
    for camp in cfg["campaigns"]:
        pn = build_panel(
            s, X, tax.index.to_numpy(), camp, R["min_weeks"], R["min_train"][camp], R["min_prevalence"], R["n_fm_genera"]
        )
        d = np.load(ROOT / cfg["predictions"] / f"{camp}.npz")
        cells, se_a, se_r = cell_errors(d, cfg["task"], icfg["folds"])
        b_obs = 1.0 - se_a.sum(0) / se_r.sum(0)

        # Consistency check against ADR-012 C committed genus table (float32 vs float64 accumulation <= 1e-5)
        rg = ref_genus[ref_genus.dataset == camp].reset_index(drop=True)
        max_b_diff = float(np.max(np.abs(b_obs - rg.b.to_numpy())))
        assert max_b_diff < 1e-5, f"b_g mismatch on {camp}: {max_b_diff}"

        t = tax.loc[pn.genera]
        groups = Y.taxon_group(t, cfg["virus_genera"]).to_numpy()
        tiers = np.asarray(pd.qcut(np.nanmean(pn.clr, axis=(0, 1)), 5, labels=False), dtype=int)
        res = bootstrap_borrowing_diffs(
            cells, se_a, se_r, tiers, groups, cfg["compare"],
            block=cfg["bootstrap"]["week_block"], B=cfg["bootstrap"]["draws"], seed=cfg["bootstrap"]["seed"],
        )
        res.insert(0, "dataset", camp)
        frames.append(res)

        # Verify exact point-estimate parity with synchrony_v1/tables/stratified.csv
        rs = ref_strat[ref_strat.dataset == camp].set_index("group")
        sub = res[res.scheme == "plant"].set_index("group")
        common = [g for g in rs.index if g in sub.index]
        max_pt_diff = float(np.max(np.abs(sub.loc[common, "diff_vs_bacteria"] - rs.loc[common, "diff_vs_bacteria"])))
        assert max_pt_diff < 1e-5, f"stratified diff mismatch on {camp}: {max_pt_diff}"
        checks.append(dict(dataset=camp, n_cells=len(cells), n_plants=len(np.unique(cells[:, 0])),
                           n_weeks=len(np.unique(cells[:, 1])), max_b_diff=max_b_diff, max_pt_diff=max_pt_diff))

    all_res = pd.concat(frames, ignore_index=True)
    reading = []
    for grp, x in all_res.groupby("group"):
        row = dict(group=grp)
        for sc in ("genus", "plant", "week_block", "two_way"):
            sx = x[x.scheme == sc]
            row[f"robust_{sc}"] = bool(sx.excludes_zero.all() and len(np.unique(np.sign(sx.diff_vs_bacteria))) == 1)
        row["robust_all_sample_schemes"] = bool(row["robust_plant"] and row["robust_week_block"] and row["robust_two_way"])
        reading.append(row)

    all_res.to_csv(out_dir / "tables/stratified_boot.csv", index=False)
    pd.DataFrame(reading).to_csv(out_dir / "tables/reading.csv", index=False)
    pd.DataFrame(checks).to_csv(out_dir / "tables/consistency_checks.csv", index=False)
    _plot_forest(all_res, out_dir / "figures/borrowing_boot_forest.png")
    print(all_res.round(4).to_string(index=False))
    print()
    print(pd.DataFrame(reading).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1])
