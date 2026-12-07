"""ADR-016 A runner: public-health decision metrics on the 10 human-virus genera under reduced sampling.

Usage:
    python scripts/run_decision_metrics.py experiments/decision_metrics_v1/config.yaml
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from wwdl import decision_metrics as DM
from wwdl import sentinel_masks as S
from wwdl import sentinel_run as R
from wwdl.tx_data import attach_plants, load_tx
from wwdl.tx_panel import Panel, build_panel

ROOT = Path(__file__).resolve().parents[1]


def _load_panel(scfg: dict, camp: str):
    icfg = yaml.safe_load((ROOT / scfg["impute_config"]).read_text())["real"]
    s, X, tax = load_tx(ROOT)
    s = attach_plants(s, ROOT)
    panel = build_panel(
        s, X, tax.index.to_numpy(), camp, icfg["min_weeks"], icfg["min_train"][camp],
        icfg["min_prevalence"], icfg["n_fm_genera"],
    )
    names = tax.loc[panel.genera, "genus"].astype(str).to_numpy()
    virus_idx = np.flatnonzero(np.isin(names, scfg["virus_genera"]))
    start = int(np.argmax(panel.obs.mean(0) >= scfg["panel_start_min_coverage"]))
    panel = Panel(
        panel.plants, panel.cities, panel.weeks[start:], panel.clr[:, start:], panel.obs[:, start:],
        panel.genera, panel.fm_genera,
    )
    return panel, icfg["min_train"][camp], virus_idx, names[virus_idx]


def _scenario_masks(sc: str, panel: Panel, cal_end: int, scfg: dict) -> dict:
    if sc in S.CADENCE:
        return dict(groups=S.cadence_groups(panel.plants, panel.cities, S.CADENCE[sc]))
    drop = S.sentinel_drop(panel.plants, panel.cities, panel.obs, cal_end)
    if sc == "P-sentinel":
        return dict(drop=drop)
    return dict(drop=S.random_drops(len(panel.plants), int(drop.sum()), scfg["random_draws"], scfg["seed"])[0])


def _verify_parity(camp: str, sc: str, panel: Panel, out: dict, cal_end: int, virus_idx, virus_names) -> float:
    ref = pd.read_csv(ROOT / f"experiments/sentinel_v1/real/tables/trajectories_{camp}.csv")
    ref = ref[(ref.scenario == sc) & (ref.task == "B") & (ref.draw == 0) & (~ref.visited)]
    pr_clr = out["pred"]["ridge_combo"] * out["std"][out["cells"][:, 0]] + out["mean"][out["cells"][:, 0]]
    p_map = {p: i for i, p in enumerate(panel.plants)}
    v_map = {g: idx for g, idx in zip(virus_names, virus_idx)}
    c_map = {(int(p), int(t)): i for i, (p, t) in enumerate(out["cells"])}
    diffs = [abs(pr_clr[c_map[(p_map[r.plant], int(r.week))], v_map[r.genus]] - r.recon) for r in ref.itertuples()]
    mx = float(max(diffs)) if diffs else 0.0
    assert mx < 1e-10, f"trajectory mismatch ({camp} {sc}): {mx}"
    return mx


def main(cfg_path: str) -> None:
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    scfg = yaml.safe_load((ROOT / cfg["sentinel_config"]).read_text())
    out_dir = Path(cfg_path).parent
    (out_dir / "tables").mkdir(parents=True, exist_ok=True)

    win = int(cfg["trend_window"])
    th_p, th_n = float(cfg["plant_surge_z"]), float(cfg["network_surge_z"])
    B, seed = int(cfg["bootstrap"]["draws"]), int(cfg["bootstrap"]["seed"])

    plant_rows, net_rows, virus_rows, check_rows = [], [], [], []
    for camp in cfg["campaigns"]:
        panel, cal_end, v_idx, v_names = _load_panel(scfg, camp)
        warm_end = cal_end // 2
        _, _, z_true = R.normalise(panel.clr, panel.obs, cal_end, scfg["sd_shrink_n0"])
        for sc in scfg["real"]["scenarios"][camp]:
            masks = _scenario_masks(sc, panel, cal_end, scfg)
            model = R.fit(panel.clr, panel.obs, panel.cities, sc, "B", warm_end, cal_end, masks, scfg["joint"],
                          scfg["seed"], scfg["sd_shrink_n0"])
            out = R.deploy(panel.clr, panel.obs, panel.cities, sc, "B", cal_end, masks, model, scfg["sd_shrink_n0"])
            mx = _verify_parity(camp, sc, panel, out, cal_end, v_idx, v_names)
            check_rows.append(dict(dataset=camp, scenario=sc, max_recon_diff=mx, n_targets=len(out["cells"])))

            ops = {}
            for m in ("ridge_combo", "local_level", "carry"):
                truth_z, op_z, is_tgt = DM.build_operational_series(z_true, panel.obs, out["cells"], out["pred"][m], v_idx)
                ops[m] = op_z

            for view in ("all_eval", "nowcast_only"):
                ci = DM.plant_cluster_ci(
                    truth_z, ops["ridge_combo"], ops["local_level"], is_tgt, cal_end,
                    view=view, window=win, threshold=th_p, B=B, seed=seed,
                )
                for m in ("ridge_combo", "local_level", "carry"):
                    met = DM.eval_plant_level(truth_z, ops[m], is_tgt, cal_end, view=view, window=win, threshold=th_p)
                    lag = DM.surge_onset_lags(truth_z, ops[m], cal_end, threshold=th_p) if view == "all_eval" else {}
                    row = dict(dataset=camp, scenario=sc, view=view, model=m, **met, **lag)
                    if m == "ridge_combo":
                        row |= ci
                    plant_rows.append(row)

            for m in ("ridge_combo", "local_level", "carry"):
                net = DM.eval_network_level(truth_z, ops[m], cal_end, window=win, threshold=th_n)
                net_rows.append(dict(dataset=camp, scenario=sc, model=m, **net))

            for vi, gname in enumerate(v_names):
                for view in ("all_eval", "nowcast_only"):
                    met = DM.eval_plant_level(
                        truth_z[:, :, vi : vi + 1], ops["ridge_combo"][:, :, vi : vi + 1], is_tgt, cal_end,
                        view=view, window=win, threshold=th_p,
                    )
                    virus_rows.append(dict(dataset=camp, scenario=sc, view=view, genus=gname, **met))

    pd.DataFrame(plant_rows).to_csv(out_dir / "tables/plant_decision_metrics.csv", index=False)
    pd.DataFrame(net_rows).to_csv(out_dir / "tables/network_decision_metrics.csv", index=False)
    pd.DataFrame(virus_rows).to_csv(out_dir / "tables/per_virus_decision_metrics.csv", index=False)
    pd.DataFrame(check_rows).to_csv(out_dir / "tables/consistency_checks.csv", index=False)

    pf = pd.DataFrame(plant_rows)
    nf = pd.DataFrame(net_rows)
    print("=== Network-level (statewide mean curve) ===")
    print(nf[nf.model != "carry"][["dataset", "scenario", "model", "trend_acc", "trend_bal_acc", "surge_auroc", "surge_sens", "surge_f1"]].round(3).to_string(index=False))
    print("\n=== Plant-level (ridge_combo vs local_level) ===")
    cols = ["dataset", "scenario", "view", "model", "trend_acc", "surge_auroc", "surge_sens", "detected_within_1w", "median_lag_weeks", "d_trend_lo", "d_auroc_lo"]
    print(pf[pf.model != "carry"][cols].round(3).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1])
