"""ADR-016 B runner: statistical power analysis for distinguishing C50 vs P-sentinel.

Usage:
    python scripts/run_sentinel_power.py experiments/sentinel_power_v1/config.yaml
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

from wwdl import sentinel_masks as S
from wwdl import sentinel_power as SP
from wwdl import sentinel_run as R
from wwdl.tx_data import attach_plants, load_tx
from wwdl.tx_panel import Panel, build_panel

ROOT = Path(__file__).resolve().parents[1]


def _load_tx2024(scfg: dict):
    icfg = yaml.safe_load((ROOT / scfg["impute_config"]).read_text())["real"]
    s, X, tax = load_tx(ROOT)
    s = attach_plants(s, ROOT)
    panel = build_panel(
        s, X, tax.index.to_numpy(), "2024", icfg["min_weeks"], icfg["min_train"]["2024"],
        icfg["min_prevalence"], icfg["n_fm_genera"],
    )
    start = int(np.argmax(panel.obs.mean(0) >= scfg["panel_start_min_coverage"]))
    panel = Panel(
        panel.plants, panel.cities, panel.weeks[start:], panel.clr[:, start:], panel.obs[:, start:],
        panel.genera, panel.fm_genera,
    )
    return panel, icfg["min_train"]["2024"]


def _plot_heatmap(grid: pd.DataFrame, out_png: Path) -> None:
    piv = grid.pivot(index="n_plants", columns="n_eval_weeks", values="power_c50")
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    im = ax.imshow(piv.to_numpy(), origin="lower", aspect="auto", vmin=0.0, vmax=1.0, cmap="YlGnBu")
    ax.set_xticks(range(len(piv.columns)), [str(w) for w in piv.columns])
    ax.set_yticks(range(len(piv.index)), [str(p) for p in piv.index])
    ax.set_xlabel("Evaluation window length (weeks)")
    ax.set_ylabel("Number of plants in surveillance network (P)")
    ax.set_title("Power to separate C50 vs P-sentinel (TX 2024 effect size, ratio ≈ 0.77)")
    for i, p in enumerate(piv.index):
        for j, w in enumerate(piv.columns):
            val = piv.iloc[i, j]
            txt = f"{100 * val:.0f}%"
            if p == 21 and w == 12:
                txt += "\n(TX 24)"
            ax.text(j, i, txt, ha="center", va="center", fontsize=8.5,
                    color="white" if val >= 0.55 else "black", fontweight="bold" if (p == 21 and w == 12) else "normal")
    cbar = fig.colorbar(im, ax=ax, label="Power (P[95% CI upper < 1])")
    cbar.ax.axhline(0.80, color="#d6862a", lw=2.0, ls="--")
    fig.tight_layout()
    fig.savefig(out_png, dpi=160)
    plt.close(fig)


def main(cfg_path: str) -> None:
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    scfg = yaml.safe_load((ROOT / cfg["sentinel_config"]).read_text())
    out_dir = Path(cfg_path).parent
    (out_dir / "tables").mkdir(parents=True, exist_ok=True)
    (out_dir / "figures").mkdir(parents=True, exist_ok=True)

    panel, cal_end = _load_tx2024(scfg)
    warm_end = cal_end // 2
    m_c50 = dict(groups=S.cadence_groups(panel.plants, panel.cities, 2))
    drop = S.sentinel_drop(panel.plants, panel.cities, panel.obs, cal_end)
    m_psen = dict(drop=drop)

    mod_c = R.fit(panel.clr, panel.obs, panel.cities, "C50", "B", warm_end, cal_end, m_c50, scfg["joint"], scfg["seed"], scfg["sd_shrink_n0"])
    out_c = R.deploy(panel.clr, panel.obs, panel.cities, "C50", "B", cal_end, m_c50, mod_c, scfg["sd_shrink_n0"])
    mod_p = R.fit(panel.clr, panel.obs, panel.cities, "P-sentinel", "B", warm_end, cal_end, m_psen, scfg["joint"], scfg["seed"], scfg["sd_shrink_n0"])
    out_p = R.deploy(panel.clr, panel.obs, panel.cities, "P-sentinel", "B", cal_end, m_psen, mod_p, scfg["sd_shrink_n0"])

    mse_c, cnt_c = SP.weekly_plant_mse(panel.clr, panel.obs, out_c, cal_end)
    mse_p, cnt_p = SP.weekly_plant_mse(panel.clr, panel.obs, out_p, cal_end)

    # Exact consistency check against committed sentinel_v1 Gate 4 ratio (0.772...)
    gates = pd.read_csv(ROOT / "experiments/sentinel_v1/real/tables/gates.csv")
    ref_ratio = float(gates.loc[gates.gate.str.startswith("4 "), "value"].iloc[0])
    obs_ratio = float(np.nansum(mse_c * cnt_c) / np.nansum(mse_p * cnt_p))
    assert abs(obs_ratio - ref_ratio) < 1e-10, f"Gate 4 ratio mismatch: {obs_ratio} vs {ref_ratio}"

    decomp = SP.decompose_errors(mse_c, mse_p, drop)
    decomp["weighted_gate4_ratio"] = obs_ratio
    decomp["gate4_ratio_diff"] = abs(obs_ratio - ref_ratio)
    pd.DataFrame([decomp]).to_csv(out_dir / "tables/tx2024_variance_decomp.csv", index=False)

    grid = SP.resampling_power_grid(
        mse_c, mse_p, drop, cfg["plant_grid"], cfg["week_grid"],
        reps=cfg["reps"], boot_draws=cfg["boot_draws"], week_block=cfg["week_block"], seed=cfg["seed"],
    )
    grid.to_csv(out_dir / "tables/power_grid.csv", index=False)
    _plot_heatmap(grid, out_dir / "figures/power_heatmap.png")

    gen_pts = [tuple(x) for x in cfg["generative"]["points"]]
    gen = SP.generative_power_check(
        gen_pts, G=cfg["generative"]["G"], cal_end=cfg["generative"]["cal_end"],
        reps=cfg["generative"]["reps"], boot_draws=cfg["boot_draws"], seed=cfg["seed"] + 100,
    )
    gen.to_csv(out_dir / "tables/power_generative_check.csv", index=False)

    print("=== TX 2024 error variance decomposition ===")
    print(pd.DataFrame([decomp]).round(4).to_string(index=False))
    print("\n=== Power grid (P[95% CI upper < 1]) ===")
    print(grid.pivot(index="n_plants", columns="n_eval_weeks", values="power_c50").round(3))
    print("\n=== End-to-end generative check ===")
    print(gen.round(3).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1])
