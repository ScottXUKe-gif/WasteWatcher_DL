"""ADR-016 B / 016a runner: prospective MDE curves and target-only contrast for C50 vs P-sentinel.

Usage:
    python scripts/run_sentinel_power.py experiments/sentinel_power_v1/config.yaml
"""

from __future__ import annotations

import sys
from pathlib import Path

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


def main(cfg_path: str) -> None:
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    scfg = yaml.safe_load((ROOT / cfg["sentinel_config"]).read_text())
    out_dir = Path(cfg_path).parent
    (out_dir / "tables").mkdir(parents=True, exist_ok=True)

    panel, cal_end = _load_tx2024(scfg)
    warm_end = cal_end // 2
    m_c50 = dict(groups=S.cadence_groups(panel.plants, panel.cities, 2))
    drop = S.sentinel_drop(panel.plants, panel.cities, panel.obs, cal_end)
    m_psen = dict(drop=drop)

    mod_c = R.fit(panel.clr, panel.obs, panel.cities, "C50", "B", warm_end, cal_end, m_c50, scfg["joint"], scfg["seed"], scfg["sd_shrink_n0"])
    out_c = R.deploy(panel.clr, panel.obs, panel.cities, "C50", "B", cal_end, m_c50, mod_c, scfg["sd_shrink_n0"])
    mod_p = R.fit(panel.clr, panel.obs, panel.cities, "P-sentinel", "B", warm_end, cal_end, m_psen, scfg["joint"], scfg["seed"], scfg["sd_shrink_n0"])
    out_p = R.deploy(panel.clr, panel.obs, panel.cities, "P-sentinel", "B", cal_end, m_psen, mod_p, scfg["sd_shrink_n0"])

    # Full-window and target-only per-(plant, week) MSE matrices
    mse_cf, cnt_cf = SP.weekly_plant_mse(panel.clr, panel.obs, out_c, cal_end, target_only=False)
    mse_pf, cnt_pf = SP.weekly_plant_mse(panel.clr, panel.obs, out_p, cal_end, target_only=False)
    mse_ct, cnt_ct = SP.weekly_plant_mse(panel.clr, panel.obs, out_c, cal_end, target_only=True)
    mse_pt, cnt_pt = SP.weekly_plant_mse(panel.clr, panel.obs, out_p, cal_end, target_only=True)

    # Exact consistency check against committed sentinel_v1 Gate 4 ratio
    gates = pd.read_csv(ROOT / "experiments/sentinel_v1/real/tables/gates.csv")
    ref_ratio = float(gates.loc[gates.gate.str.startswith("4 "), "value"].iloc[0])
    obs_fw = float(np.nansum(mse_cf * cnt_cf) / np.nansum(mse_pf * cnt_pf))
    assert abs(obs_fw - ref_ratio) < 1e-10, f"Gate 4 ratio mismatch: {obs_fw} vs {ref_ratio}"

    # TX 2024 direct comparison: full_window vs target_only (plant-cluster 95% CIs)
    rng = np.random.default_rng(cfg["seed"])
    mu_cf, mu_pf = np.nanmean(mse_cf, axis=1), np.nanmean(mse_pf, axis=1)
    with np.errstate(invalid="ignore"):
        mu_ct, mu_pt = np.nanmean(mse_ct, axis=1), np.nanmean(mse_pt, axis=1)
    fw_pt, fw_lo, fw_hi = SP.ratio_bootstrap_ci(mu_cf, mu_pf, 2000, rng, paired=True)
    to_pt, to_lo, to_hi = SP.ratio_bootstrap_ci(mu_ct[np.isfinite(mu_ct)], mu_pt[np.isfinite(mu_pt)], 2000, rng, paired=False)
    obs_to_weighted = float(
        (np.nansum(mse_ct * cnt_ct) / np.nansum(cnt_ct)) / (np.nansum(mse_pt * cnt_pt) / np.nansum(cnt_pt))
    )

    decomp = pd.DataFrame([
        dict(**SP.decompose_errors(mse_cf, mse_pf, drop, label="full_window"),
             weighted_ratio=obs_fw, ci_low=fw_lo, ci_high=fw_hi, gate4_diff=abs(obs_fw - ref_ratio)),
        dict(**SP.decompose_errors(mse_ct, mse_pt, drop, label="target_only"),
             weighted_ratio=obs_to_weighted, ci_low=to_lo, ci_high=to_hi, gate4_diff=np.nan),
    ])
    decomp.to_csv(out_dir / "tables/target_only_comparison.csv", index=False)

    # Prospective MDE power curves across prespecified true ratios for BOTH full_window and target_only
    fw_curves = SP.mde_power_curves(
        mse_cf, mse_pf, drop, cfg["plant_grid"], cfg["week_grid"], cfg["ratio_grid"],
        target_only=False, reps=cfg["reps"], boot_draws=cfg["boot_draws"], week_block=cfg["week_block"], seed=cfg["seed"],
    )
    to_curves = SP.mde_power_curves(
        mse_ct, mse_pt, drop, cfg["plant_grid"], cfg["week_grid"], cfg["ratio_grid"],
        target_only=True, reps=cfg["reps"], boot_draws=cfg["boot_draws"], week_block=cfg["week_block"], seed=cfg["seed"] + 50,
    )
    curves = pd.concat([fw_curves, to_curves], ignore_index=True)
    curves.to_csv(out_dir / "tables/mde_power_curves.csv", index=False)
    mde = SP.summarize_mde(curves, target_power=0.80)
    mde.to_csv(out_dir / "tables/mde_summary.csv", index=False)

    print("=== TX 2024: full_window vs target_only ===")
    print(decomp[["mode", "n_plants_c50", "n_plants_psen", "c50_mean", "psen_mean", "weighted_ratio", "ci_low", "ci_high", "c50_between_plant_var", "psen_between_plant_var"]].round(4).to_string(index=False))
    print("\n=== MDE80 summary (largest true MSE ratio < 1 detectable at 80% power) ===")
    print(mde.round(3).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1])
