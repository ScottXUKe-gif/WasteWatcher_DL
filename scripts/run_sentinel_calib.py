"""ADR-008 interval recalibration, one dataset per call.

Usage:
  python scripts/run_sentinel_calib.py experiments/sentinel_calib_v1/config.yaml toy <run> <toy_seed>
  python scripts/run_sentinel_calib.py experiments/sentinel_calib_v1/config.yaml real <campaign>
Writes <mode>/tables/{plant,week,staleness,path,fits}_<name>.csv; real also genus_<name>.csv (per-genus coverage).
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_sentinel as RS  # noqa: E402  (panel loading and scenario masks of sentinel_v1)
from wwdl import sentinel_calib as C  # noqa: E402
from wwdl import sentinel_run as R  # noqa: E402

VARIANTS = ["frozen", "S", "D", "S+D"]


def load(cfg, mode, args):
    if mode == "toy":
        from wwdl.toy_panel import make_toy
        t, r = cfg["toy"], cfg["toy"]["runs"][args[0]]
        ramp = (t["cal_end"], r["noise_ramp"]) if r.get("noise_ramp") else None
        panel, _ = make_toy(r["setting"], int(args[1]), P_cities=tuple(r["P_cities"]), W=t["W"], G=t["G"],
                            miss=t["miss"], noise_ramp=ramp)
        return panel, t["cal_end"], [r["scenario"]], f"{args[0]}_{args[1]}", None
    panel, cal_end, scenarios, _, name, virus = RS.load(cfg, "real", args)
    return panel, cal_end, scenarios, name, virus[1]


def genus_info(panel, cal_end, names):
    """Genus names and abundance quintile (0 = rarest) from the calibration window's mean CLR over observed cells."""
    v = np.where(panel.obs[:, :cal_end, None], panel.clr[:, :cal_end], np.nan)
    m = np.nanmean(v.reshape(-1, v.shape[2]), axis=0)
    tier = pd.qcut(m, 5, labels=False)
    return pd.DataFrame(dict(genus=names, calib_mean_clr=m, tier=tier))


def rows_for(res, meta, panel, cells, ok, dt, nll, drop):
    plant, week, stale = [], [], []
    for p in np.unique(cells[:, 0]):
        s = cells[:, 0] == p
        plant.append(dict(**meta, plant=panel.plants[p], dropped=bool(drop[p]) if drop is not None else False,
                          cells=int(s.sum()), n_target=int(ok[s].sum()), nll=float(nll[s].sum()),
                          cov80=int(res["cov"][0.8][s].sum()), cov95=int(res["cov"][0.95][s].sum())))
    for key, col, out in [("week", cells[:, 1], week), ("dt", np.minimum(dt, 6), stale)]:
        for v in np.unique(col):
            s = col == v
            out.append(dict(**meta, **{key: int(v)}, cells=int(s.sum()), n_target=int(ok[s].sum()),
                            cov80=int(res["cov"][0.8][s].sum()), cov95=int(res["cov"][0.95][s].sum())))
    return plant, week, stale


def main(cfg_path, mode, *args):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    assert cfg["min_pseudo_cells"] == C.MIN_CELLS
    panel, cal_end, scenarios, name, names = load(cfg, mode, args)
    clr, obs, cities, n0, warm_end = panel.clr, panel.obs, panel.cities, cfg["sd_shrink_n0"], cal_end // 2
    out_dir = Path(cfg_path).parent / mode / "tables"
    out_dir.mkdir(parents=True, exist_ok=True)
    T = {k: [] for k in ("plant", "week", "staleness", "path", "fits")}
    gen = {}  # (scenario, variant) -> per-genus [n_target, cov80, cov95] summed over draws (real only)
    for sc in scenarios:
        for draw, masks in RS.mask_sets(sc, panel, cal_end, cfg):
            t0 = time.time()
            model = R.fit(clr, obs, cities, sc, "B", warm_end, cal_end, masks, cfg["joint"], cfg["seed"] + draw, n0)
            out = R.deploy(clr, obs, cities, sc, "B", cal_end, masks, model, n0)
            Er, DTr = C.replay_residuals(clr, obs, cities, sc, warm_end, cal_end, masks, model, n0)
            gamma, s0 = C.fit_gamma(Er, DTr, model, cfg["gamma_guard"])
            pseudo = C.pseudo_targets(clr, obs, cities, cal_end, out["visible"], model, n0)
            cells, ok = out["cells"], out["ok"]
            e = np.where(ok, out["y"] - out["pred"]["ridge_combo"], 0.0)
            dt = C.staleness(out["visible"], cells)
            jac = np.log(out["std"][cells[:, 0]]).mean(axis=1)
            T["fits"].append(dict(dataset=name, scenario=sc, draw=draw, gamma=gamma, s0=s0, replay_frac_dt2=float((DTr >= 2).mean()),
                                  n_pseudo=len(pseudo[0]), pseudo_dt_mean=float(pseudo[3].mean()) if len(pseudo[3]) else np.nan,
                                  K=model["K"], alpha=model["alpha"], nu=model["nu"]))
            for var in VARIANTS:
                g, s = (gamma, s0) if "D" in var else (0.0, 1.0)
                res = C.intervals(e, ok, cells, dt, pseudo, model, g, use_s=var.startswith("S"), s0=s)
                meta = dict(dataset=name, scenario=sc, draw=draw, variant=var)
                pl, wk, st = rows_for(res, meta, panel, cells, ok, dt, res["nll"] + jac, masks.get("drop"))
                T["plant"] += pl; T["week"] += wk; T["staleness"] += st
                if names is not None:
                    a = np.stack([ok.sum(0), res["cov"][0.8].sum(0), res["cov"][0.95].sum(0)])
                    gen[(sc, var)] = gen.get((sc, var), 0) + a
                if var.startswith("S"):
                    T["path"] += [dict(**meta, **r) for r in res["path"]]
            if draw < 2 or draw % 10 == 0:
                print(f"[{name} {sc} draw {draw}] gamma={gamma:.3f} s0={s0:.3f} pseudo={len(pseudo[0])} "
                      f"replay dt>=2 {(DTr >= 2).mean():.2f} {time.time() - t0:.0f}s", flush=True)
    if names is not None:
        info = genus_info(panel, cal_end, names)
        pd.concat([info.assign(dataset=name, scenario=sc, variant=var, n_target=a[0], cov80=a[1], cov95=a[2])
                   for (sc, var), a in gen.items()]).to_csv(out_dir / f"genus_{name}.csv", index=False)
    for k, v in T.items():
        pd.DataFrame(v).to_csv(out_dir / f"{k}_{name}.csv", index=False)
    print("saved", name, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
