"""ADR-010 genus-level recalibration, one dataset per call.

Usage:
  python scripts/run_sentinel_gcal.py experiments/sentinel_gcal_v1/config.yaml toy <run> <toy_seed>
  python scripts/run_sentinel_gcal.py experiments/sentinel_gcal_v1/config.yaml real <campaign>
Writes <mode>/tables/{plant,path,fits,genus}_<name>.csv and plant_genus_<name>.csv.gz (per plant x genus x variant
target and covered counts; P-random summed over its draws).
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_sentinel as RS  # noqa: E402
import run_sentinel_calib as RC  # noqa: E402  (genus_info, rows_for)
from wwdl import sentinel_calib as C  # noqa: E402
from wwdl import sentinel_gcal as GC  # noqa: E402
from wwdl import sentinel_run as R  # noqa: E402


def load(cfg, mode, args):
    if mode == "toy":
        from wwdl.toy_panel import make_toy
        t, r = cfg["toy"], cfg["toy"]["runs"][args[0]]
        shift = (t["cal_end"], tuple(r["genus_shift"])) if r.get("genus_shift") else None
        panel, truth = make_toy(r["setting"], int(args[1]), P_cities=tuple(r["P_cities"]), W=t["W"], G=t["G"],
                                miss=t["miss"], genus_shift=shift)
        return panel, t["cal_end"], [r["scenario"]], f"{args[0]}_{args[1]}", panel.genera, truth["genus_factor"]
    panel, cal_end, scenarios, _, name, virus = RS.load(cfg, "real", args)
    return panel, cal_end, scenarios, name, virus[1], None


def variants(cfg):
    """name -> m0 for Sg+D variants (None: empirical Bayes, ADR-010a); frozen / S+D use the ADR-008 code path."""
    v = {"frozen": None, "S+D": None, "Sg+D": cfg["m0"]}
    v.update({f"Sg+D_m{m}": m for m in cfg["m0_sensitivity"]})
    return v


def main(cfg_path, mode, *args):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    assert cfg["min_pseudo_cells"] == C.MIN_CELLS
    panel, cal_end, scenarios, name, names, factor = load(cfg, mode, args)
    clr, obs, cities, n0, warm_end = panel.clr, panel.obs, panel.cities, cfg["sd_shrink_n0"], cal_end // 2
    out_dir = Path(cfg_path).parent / mode / "tables"
    out_dir.mkdir(parents=True, exist_ok=True)
    T = {k: [] for k in ("plant", "path", "fits")}
    pg, taus = {}, {}  # (scenario, variant) -> (3, P, G) counts summed over draws; tau_last summed over draws
    for sc in scenarios:
        n_draws = 0
        for draw, masks in RS.mask_sets(sc, panel, cal_end, cfg):
            t0 = time.time()
            n_draws += 1
            model = R.fit(clr, obs, cities, sc, "B", warm_end, cal_end, masks, cfg["joint"], cfg["seed"] + draw, n0)
            out = R.deploy(clr, obs, cities, sc, "B", cal_end, masks, model, n0)
            Er, DTr = C.replay_residuals(clr, obs, cities, sc, warm_end, cal_end, masks, model, n0)
            gamma, s0 = C.fit_gamma(Er, DTr, model, cfg["gamma_guard"])
            pseudo = C.pseudo_targets(clr, obs, cities, cal_end, out["visible"], model, n0)
            cells, ok = out["cells"], out["ok"]
            e = np.where(ok, out["y"] - out["pred"]["ridge_combo"], 0.0)
            dt = C.staleness(out["visible"], cells)
            jac = np.log(out["std"][cells[:, 0]]).mean(axis=1)
            T["fits"].append(dict(dataset=name, scenario=sc, draw=draw, gamma=gamma, s0=s0, n_pseudo=len(pseudo[0]),
                                  K=model["K"], alpha=model["alpha"], nu=model["nu"]))
            for var, m0 in variants(cfg).items():
                if var == "frozen":
                    res = C.intervals(e, ok, cells, dt, pseudo, model, 0.0, use_s=False)
                elif var == "S+D":
                    res = C.intervals(e, ok, cells, dt, pseudo, model, gamma, use_s=True, s0=s0)
                else:
                    res = GC.intervals_g(e, ok, cells, dt, pseudo, model, gamma, s0, m0)
                    taus[(sc, var)] = taus.get((sc, var), 0) + res["tau_last"]
                meta = dict(dataset=name, scenario=sc, draw=draw, variant=var)
                T["plant"] += RC.rows_for(res, meta, panel, cells, ok, dt, res["nll"] + jac, masks.get("drop"))[0]
                if var != "frozen":
                    T["path"] += [dict(**meta, **r) for r in res["path"]]
                a = np.zeros((3, len(panel.plants), clr.shape[2]))
                for j, m in enumerate([ok, res["cov"][0.8], res["cov"][0.95]]):
                    np.add.at(a[j], cells[:, 0], m)
                pg[(sc, var)] = pg.get((sc, var), 0) + a
            if draw < 2 or draw % 10 == 0:
                print(f"[{name} {sc} draw {draw}] gamma={gamma:.3f} s0={s0:.3f} pseudo={len(pseudo[0])} "
                      f"{time.time() - t0:.0f}s", flush=True)
        for var in variants(cfg):
            if (sc, var) in taus:
                taus[(sc, var)] = taus[(sc, var)] / n_draws
    info = RC.genus_info(panel, cal_end, names).assign(gidx=np.arange(len(names)))
    if factor is not None:
        info["true_factor"] = factor
    info.to_csv(out_dir / f"genus_{name}.csv", index=False)
    pd.DataFrame([dict(scenario=sc, variant=v, gidx=g, tau_last=x) for (sc, v), tl in taus.items()
                  for g, x in enumerate(tl)]).to_csv(out_dir / f"tau_{name}.csv", index=False)
    rows = []
    for (sc, var), a in pg.items():
        p, g = np.nonzero(a[0])
        rows.append(pd.DataFrame(dict(dataset=name, scenario=sc, variant=var, plant=panel.plants[p], gidx=g,
                                      n_target=a[0, p, g].astype(int), cov80=a[1, p, g].astype(int),
                                      cov95=a[2, p, g].astype(int))))
    pd.concat(rows).to_csv(out_dir / f"plant_genus_{name}.csv.gz", index=False)
    for k, v in T.items():
        pd.DataFrame(v).to_csv(out_dir / f"{k}_{name}.csv", index=False)
    print("saved", name, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
