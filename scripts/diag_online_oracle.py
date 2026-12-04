"""ADR-011 design check: headroom of refitting the ridge_combo weights beta on the evaluation window.

Oracle (non-causal upper bound): beta fitted on the evaluation-window targets themselves, under deployment features,
compared with the frozen calibration-replay beta on the same targets. Also on the second half of the evaluation weeks
with beta fitted on that half only. Task B, normalisation from the calibration window (as deployment).
Usage: python scripts/diag_online_oracle.py experiments/sentinel_online_v1/config.yaml toy
Writes <mode>/design/oracle_beta.csv.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_sentinel as RS  # noqa: E402
from wwdl import sentinel_masks as S  # noqa: E402
from wwdl import sentinel_run as R  # noqa: E402
from wwdl.impute_baselines import FEATURES, fit_ridge  # noqa: E402
from wwdl.toy_panel import make_toy  # noqa: E402


def skill(X, y, beta):
    ok = np.isfinite(y)
    Xf, yf = X[ok], y[ok]
    b = fit_ridge(Xf, yf)
    return 1 - np.mean((yf - Xf @ b) ** 2) / np.mean((yf - Xf @ beta) ** 2), b


def one(panel, cal_end, sc, masks, cfg, seed, meta):
    clr, obs, cities, n0 = panel.clr, panel.obs, panel.cities, cfg["sd_shrink_n0"]
    model = R.fit(clr, obs, cities, sc, "B", cal_end // 2, cal_end, masks, cfg["joint"], seed, n0)
    _, _, z = R.normalise(clr, obs, cal_end, n0)
    V = S.deployment(obs, sc, cal_end, **masks)
    cells = S.targets(obs, V, cal_end, obs.shape[1])
    X, _, y = R.cell_set(z, V, cities, cells, "B")
    half = cells[:, 1] >= cal_end + (obs.shape[1] - cal_end) // 2
    s_all, b_all = skill(X, y, model["beta"])
    s_half, _ = skill(X[half], y[half], model["beta"])
    names = FEATURES["B"] + ["intercept"]
    return dict(**meta, scenario=sc, n_cells=len(cells), oracle_skill=s_all, oracle_skill_2nd_half=s_half,
                **{f"frozen_{k}": v for k, v in zip(names, model["beta"])}, **{f"oracle_{k}": v for k, v in zip(names, b_all)})


def main(cfg_path, mode):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    rows = []
    if mode == "toy":
        t = cfg["toy"]
        for run, r in t["design_runs"].items():
            reg = (t["cal_end"], *r["regime"]) if r.get("regime") else None
            for s in t["seeds"]:
                panel, _ = make_toy("both", s, P_cities=tuple(r["P_cities"]), W=t["W"], G=t["G"], miss=t["miss"], regime=reg)
                sc = r["scenario"]
                m = (dict(groups=S.cadence_groups(panel.plants, panel.cities, S.CADENCE[sc])) if sc in S.CADENCE
                     else dict(drop=S.sentinel_drop(panel.plants, panel.cities, panel.obs, t["cal_end"])))
                rows.append(one(panel, t["cal_end"], sc, m, cfg, cfg["seed"], dict(run=run, seed=s)))
                print(run, s, round(rows[-1]["oracle_skill"], 4), flush=True)
    else:
        raise SystemExit("real mode runs only after ADR-011 is accepted (step 0)")
    out = Path(cfg_path).parent / mode / "design"
    out.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows)
    df.to_csv(out / "oracle_beta.csv", index=False)
    print(df.groupby("run")[["oracle_skill", "oracle_skill_2nd_half"]].agg(["mean", "min", "max"]).round(4))


if __name__ == "__main__":
    main(*sys.argv[1:])
