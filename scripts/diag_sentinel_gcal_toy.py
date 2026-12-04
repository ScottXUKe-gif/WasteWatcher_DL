"""ADR-010 toy diagnostic: how low can Delta go in this toy?

Per shift / noshift seed: Delta of S+D, Sg+D, and Sg+D with an oracle tau (non-causal: robust genus scale of the
evaluation targets' own errors, unshrunk), plus the binomial floor (Delta if every genus had true coverage 0.95
with its target count). Writes toy/tables/diag_oracle_floor.csv.
Usage: python scripts/diag_sentinel_gcal_toy.py experiments/sentinel_gcal_v1/config.yaml
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_sentinel as RS  # noqa: E402
from run_sentinel_gcal import load  # noqa: E402
from wwdl import sentinel_calib as C  # noqa: E402
from wwdl import sentinel_gcal as GC  # noqa: E402
from wwdl import sentinel_run as R  # noqa: E402


def delta(cov95, ok):
    c = cov95.sum(0) / ok.sum(0)
    return float(np.mean(np.abs(c - 0.95)))


def main(cfg_path):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    rows = []
    for run in cfg["toy"]["runs"]:
        for s in cfg["toy"]["seeds"]:
            panel, cal_end, (sc,), name, _, _ = load(cfg, "toy", [run, s])
            clr, obs, cities, n0 = panel.clr, panel.obs, panel.cities, cfg["sd_shrink_n0"]
            (draw, masks), = RS.mask_sets(sc, panel, cal_end, cfg)
            model = R.fit(clr, obs, cities, sc, "B", cal_end // 2, cal_end, masks, cfg["joint"], cfg["seed"] + draw, n0)
            out = R.deploy(clr, obs, cities, sc, "B", cal_end, masks, model, n0)
            Er, DTr = C.replay_residuals(clr, obs, cities, sc, cal_end // 2, cal_end, masks, model, n0)
            gamma, s0 = C.fit_gamma(Er, DTr, model, cfg["gamma_guard"])
            pseudo = C.pseudo_targets(clr, obs, cities, cal_end, out["visible"], model, n0)
            cells, ok = out["cells"], out["ok"]
            e = np.where(ok, out["y"] - out["pred"]["ridge_combo"], 0.0)
            dt = C.staleness(out["visible"], cells)
            sd = np.sqrt((model["W"] ** 2).sum(1) + model["d"])
            u_t = np.abs(e) / (sd * np.sqrt(s0 * (1 + gamma * (dt - 1)))[:, None])
            r = dict(run=run, seed=s, n_per_genus=float(ok.sum(0).mean()))
            r["S+D"] = delta(C.intervals(e, ok, cells, dt, pseudo, model, gamma, True, s0)["cov"][0.95], ok)
            r["Sg+D"] = delta(GC.intervals_g(e, ok, cells, dt, pseudo, model, gamma, s0, cfg["m0"])["cov"][0.95], ok)
            r["Sg+D_m50"] = delta(GC.intervals_g(e, ok, cells, dt, pseudo, model, gamma, s0, 50.0)["cov"][0.95], ok)
            orig = GC.genus_tau
            GC.genus_tau = lambda u, k, m0: (orig(u_t, ok, 0.0)[0], np.nan)  # oracle: target errors' own genus scale
            r["oracle_tau"] = delta(GC.intervals_g(e, ok, cells, dt, pseudo, model, gamma, s0, 0.0)["cov"][0.95], ok)
            GC.genus_tau = orig
            sim = np.random.default_rng(s).binomial(ok.sum(0), 0.95, (2000, ok.shape[1])) / ok.sum(0)
            r["binomial_floor"] = float(np.abs(sim - 0.95).mean())
            rows.append(r)
            print(r, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(Path(cfg_path).parent / "toy" / "tables" / "diag_oracle_floor.csv", index=False)
    m = df.groupby("run")[["S+D", "Sg+D", "Sg+D_m50", "oracle_tau", "binomial_floor"]].mean()
    m["ratio_Sg"], m["ratio_oracle"] = m["Sg+D"] / m["S+D"], m["oracle_tau"] / m["S+D"]
    print(m.round(4))


if __name__ == "__main__":
    main(sys.argv[1])
