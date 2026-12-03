"""ADR-007 reduced-sampling simulation, one dataset per call.

Usage:
  python scripts/run_sentinel.py experiments/sentinel_v1/config.yaml toy <setting> <toy_seed>
  python scripts/run_sentinel.py experiments/sentinel_v1/config.yaml real <campaign>
Writes <config dir>/<mode>/tables/{plant_metrics,fits,trajectories}_<name>.csv.
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from wwdl import sentinel_masks as S
from wwdl import sentinel_run as R

ROOT = Path(__file__).resolve().parents[1]


def load(cfg, mode, args):
    if mode == "toy":
        from wwdl.toy_panel import make_toy
        t = cfg["toy"]
        panel, _ = make_toy(args[0], int(args[1]), P_cities=tuple(t["P_cities"]), W=t["W"], G=t["G"], miss=t["miss"])
        return panel, t["cal_end"], t["scenarios"], t["tasks"], f"{args[0]}_{args[1]}", None
    from wwdl.tx_data import attach_plants, load_tx
    from wwdl.tx_panel import Panel, build_panel
    icfg = yaml.safe_load((ROOT / cfg["impute_config"]).read_text())["real"]
    camp = args[0]
    s, X, tax = load_tx(ROOT)
    s = attach_plants(s, ROOT)
    panel = build_panel(s, X, tax.index.to_numpy(), camp, icfg["min_weeks"], icfg["min_train"][camp],
                        icfg["min_prevalence"], icfg["n_fm_genera"])
    names = tax.loc[panel.genera, "genus"].astype(str).to_numpy()
    virus = np.flatnonzero(np.isin(names, cfg["virus_genera"]))
    start = int(np.argmax(panel.obs.mean(0) >= cfg["panel_start_min_coverage"]))  # ADR-007a
    panel = Panel(panel.plants, panel.cities, panel.weeks[start:], panel.clr[:, start:], panel.obs[:, start:],
                  panel.genera, panel.fm_genera)
    print(f"[{camp}] panel starts at week index {start} ({panel.weeks[0].date()}), {panel.obs.shape[1]} weeks", flush=True)
    return panel, icfg["min_train"][camp], cfg["real"]["scenarios"][camp], cfg["tasks"], camp, (virus, names)


def mask_sets(scenario, panel, cal_end, cfg):
    """List of (draw, mask kwargs) for a scenario."""
    if scenario in S.CADENCE:
        return [(0, dict(groups=S.cadence_groups(panel.plants, panel.cities, S.CADENCE[scenario])))]
    drop = S.sentinel_drop(panel.plants, panel.cities, panel.obs, cal_end)
    if scenario == "P-sentinel":
        return [(0, dict(drop=drop))]
    draws = S.random_drops(len(panel.plants), int(drop.sum()), cfg["random_draws"], cfg["seed"])
    return [(d, dict(drop=dr)) for d, dr in enumerate(draws)]


def plant_rows(panel, out, cal_end, meta):
    """Per plant: CLR squared error per estimator on its targets, and the full-window denominator."""
    clr, cells = panel.clr, out["cells"]
    ev = np.isfinite(clr[:, cal_end:]).sum(axis=(1, 2))
    rows = []
    for p in range(len(panel.plants)):
        sel = cells[:, 0] == p
        ok = out["ok"][sel]
        row = dict(**meta, plant=panel.plants[p], n_all=int(ev[p]), n_target=int(ok.sum()), cells=int(sel.sum()),
                   nll=float(out["nll"][sel].sum()), cov80=int(out["cov80"][sel].sum()), cov95=int(out["cov95"][sel].sum()))
        for m, z in out["pred"].items():
            c = z[sel] * out["std"][p] + out["mean"][p]
            row[f"sse_{m}"] = float(np.where(ok, (c - np.nan_to_num(clr[p, cells[sel, 1]])) ** 2, 0).sum())
        rows.append(row)
    return rows


def trajectories(panel, out, cal_end, virus, meta):
    idx, names = virus
    pr = out["pred"]["ridge_combo"] * out["std"][out["cells"][:, 0]] + out["mean"][out["cells"][:, 0]]
    est = {(p, t): i for i, (p, t) in enumerate(out["cells"])}
    rows = []
    for p in range(len(panel.plants)):
        for t in range(cal_end, panel.clr.shape[1]):
            if panel.obs[p, t]:
                i = est.get((p, t))
                for g in idx:
                    rows.append(dict(**meta, plant=panel.plants[p], week=t, genus=names[g], truth=panel.clr[p, t, g],
                                     recon=panel.clr[p, t, g] if i is None else pr[i, g], visited=i is None))
    return rows


def main(cfg_path, mode, *args):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    panel, cal_end, scenarios, tasks, name, virus = load(cfg, mode, args)
    warm_end = cal_end // 2
    out_dir = Path(cfg_path).parent / mode / "tables"
    out_dir.mkdir(parents=True, exist_ok=True)
    prows, frows, trows = [], [], []
    for sc in scenarios:
        for draw, masks in mask_sets(sc, panel, cal_end, cfg):
            for task in tasks:
                t0 = time.time()
                meta = dict(dataset=name, scenario=sc, draw=draw, task=task)
                model = R.fit(panel.clr, panel.obs, panel.cities, sc, task, warm_end, cal_end, masks, cfg["joint"],
                              cfg["seed"] + draw, cfg["sd_shrink_n0"])
                out = R.deploy(panel.clr, panel.obs, panel.cities, sc, task, cal_end, masks, model, cfg["sd_shrink_n0"])
                visit = out["visible"][:, cal_end:].sum() / panel.obs[:, cal_end:].sum()
                frows.append(dict(**meta, n_train=model["n_train"], n_targets=len(out["cells"]), visited=visit,
                                  K=model["K"], alpha=model["alpha"], nu=model["nu"], **{f"beta{i}": b for i, b in enumerate(model["beta"])}))
                prows += plant_rows(panel, out, cal_end, meta)
                if virus is not None and task == "B" and draw == 0:
                    trows += trajectories(panel, out, cal_end, virus, meta)
                if draw < 2 or draw % 10 == 0:
                    print(f"[{name} {sc} draw {draw} {task}] train {model['n_train']} targets {len(out['cells'])} "
                          f"K={model['K']} a={model['alpha']} nu={model['nu']} {time.time() - t0:.0f}s", flush=True)
    pd.DataFrame(prows).to_csv(out_dir / f"plant_metrics_{name}.csv", index=False)
    pd.DataFrame(frows).to_csv(out_dir / f"fits_{name}.csv", index=False)
    if trows:
        pd.DataFrame(trows).to_csv(out_dir / f"trajectories_{name}.csv", index=False)
    print("saved", name, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
