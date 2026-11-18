"""ADR-004 toy gate: skill tables, effective filters vs the true filter, gates T1-T4.

Usage: python scripts/summarize_gt_toy.py experiments/gt_v1/toy/config.yaml
Writes tables/{toy_skill.csv, toy_filters.csv, toy_gates.csv}.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from wwdl.toy_panel import population_filter


def origin_mse(pred, truth, mask):
    e = np.where(mask[None, ..., None], (pred - truth[None]) ** 2, np.nan)  # (M,O,P,G)
    return np.nanmean(e, axis=(2, 3))  # (M,O)


def main(cfg_path):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    exp = Path(cfg_path).parent
    (exp / "tables").mkdir(exist_ok=True)
    g = cfg["gates"]
    rows, frows = [], []
    true_f = {h: population_filter("temporal", h) for h in cfg["horizons"]}
    for st in cfg["settings"]:
        for sd in cfg["toy_seeds"]:
            d = np.load(exp / "predictions" / f"{st}_{sd}.npz")
            models = list(d["models"])
            for h in cfg["horizons"]:
                mse = origin_mse(d[f"h{h}_pred"], d[f"h{h}_truth"], d[f"h{h}_mask"])
                ref = mse[models.index("ewma")]
                for mi, m in enumerate(models):
                    rows.append(dict(setting=st, toy_seed=sd, h=h, model=m, skill=1 - mse[mi].mean() / ref.mean(),
                                     win=float(np.mean(mse[mi] < ref))))
            for n in list(d["gt_models"]) + ["ewma"]:
                f = d[f"filter_{n}"].mean(0)  # (H, L) averaged over origins
                for k, h in enumerate(cfg["horizons"]):
                    frows.append(dict(setting=st, toy_seed=sd, model=n, h=h, **{f"lag{12 - j}": f[k, j] for j in range(12)}))
    sk = pd.DataFrame(rows); sk.to_csv(exp / "tables/toy_skill.csv", index=False)
    fl = pd.DataFrame(frows); fl.to_csv(exp / "tables/toy_filters.csv", index=False)

    m1 = sk[sk.h == 1].groupby(["setting", "model"]).skill.mean().unstack(0)
    gt = list(cfg["variants"])
    best = {st: m1.loc[gt, st].idxmax() for st in cfg["settings"]}
    gates = []
    for st in ("temporal", "cross", "both"):
        v = m1.loc[best[st], st]; o = m1.loc["oracle", st]
        gates.append(dict(gate="T1", setting=st, model=best[st], value=v, threshold=g["T1_frac_of_oracle"] * o,
                          passed=bool(v >= g["T1_frac_of_oracle"] * o),
                          note=f"oracle {o:.3f}; signal captured vs oracle increment over null: "
                               f"{v / max(o - m1.loc['oracle', 'null'], 1e-9):.2f}"))
    gmax, gmin = m1.loc[gt, "null"].max(), m1.loc[gt, "null"].min()
    gates.append(dict(gate="T2", setting="null", model="all variants", value=gmax, threshold=g["T2_max_gain"],
                      passed=bool(gmax <= g["T2_max_gain"] and gmin >= -g["T2_max_loss"]), note=f"min {gmin:.3f}"))
    lagc = [f"lag{12 - j}" for j in range(12)]
    ft = fl[(fl.setting == "temporal") & (fl.h == 1) & (fl.model == best["temporal"])][lagc].mean().to_numpy()
    r = float(np.corrcoef(ft, true_f[1])[0, 1])
    gates.append(dict(gate="T3", setting="temporal", model=best["temporal"], value=r, threshold=g["T3_min_r"],
                      passed=bool(r >= g["T3_min_r"]), note="effective filter vs population linear predictor, h=1"))
    sp = max(m1.loc[v, "cross"] for v in gt if v != "gt_temporal")
    t4 = bool(sp > m1.loc["gt_temporal", "cross"] and sp - m1.loc["cross_ar1", "cross"] >= g["T4_vs_cross_ar1"])
    gates.append(dict(gate="T4", setting="cross", model="best spatial variant", value=sp, threshold=None, passed=t4,
                      note=f"gt_temporal {m1.loc['gt_temporal', 'cross']:.3f}, cross_ar1 {m1.loc['cross_ar1', 'cross']:.3f}"))
    gt_tbl = pd.DataFrame(gates); gt_tbl.to_csv(exp / "tables/toy_gates.csv", index=False)
    pd.set_option("display.width", 200)
    print(m1.round(3).to_string()); print(); print(gt_tbl.round(3).to_string(index=False))
    print("\nALL GATES PASSED:", bool(gt_tbl.passed.all()))


if __name__ == "__main__":
    main(sys.argv[1])
