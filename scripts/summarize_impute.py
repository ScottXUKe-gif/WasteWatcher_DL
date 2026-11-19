"""ADR-006 tables and gates from saved predictions (never refits).

Usage: python scripts/summarize_impute.py experiments/impute_v1/config.yaml <toy|real>
Writes <mode>/tables/{skill.csv, per_plant_mse.csv, gates.csv}.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

REFS = ["plant_mean", "local_level", "ridge_combo"]


def per_plant(d, task, folds):
    """Per plant: summed squared error and count over its hidden cells x genera, per method."""
    rows = []
    methods = sorted({k.split("__")[1] for k in d.files if k.startswith(f"{task}_0_pred__")})
    for k in range(folds):
        y, cells = d[f"{task}_{k}_truth"], d[f"{task}_{k}_cells"]
        ok = np.isfinite(y)
        for m in methods:
            e = np.where(ok, (d[f"{task}_{k}_pred__{m}"] - np.nan_to_num(y)) ** 2, 0.0).sum(axis=1)
            for p in np.unique(cells[:, 0]):
                sel = cells[:, 0] == p
                rows.append(dict(plant=int(p), method=m, sse=float(e[sel].sum()), n=int(ok[sel].sum())))
    t = pd.DataFrame(rows).groupby(["plant", "method"])[["sse", "n"]].sum().reset_index()
    return t.assign(mse=t.sse / t.n)


def skill_rows(pp, name, task, draws, seed):
    sse = pp.pivot(index="plant", columns="method", values="sse"); n = pp.pivot(index="plant", columns="method", values="n")
    idx = np.random.default_rng(seed).integers(0, len(sse), size=(draws, len(sse)))
    rows = []
    for m in sse.columns:
        for ref in REFS:
            if m == ref:
                continue
            red = 1 - sse[m].sum() / sse[ref].sum()
            boot = 1 - sse[m].to_numpy()[idx].sum(1) / sse[ref].to_numpy()[idx].sum(1)
            rows.append(dict(dataset=name, task=task, method=m, reference=ref, skill=red,
                             ci_low=np.quantile(boot, 0.025), ci_high=np.quantile(boot, 0.975),
                             plants_won=int((sse[m] / n[m] < sse[ref] / n[ref]).sum()), plants=len(sse),
                             mse=sse[m].sum() / n[m].sum()))
    return rows


def main(cfg_path, mode):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    base = Path(cfg_path).parent / mode
    (base / "tables").mkdir(exist_ok=True)
    names = ([f"{s}_{k}" for s in cfg["toy"]["settings"] for k in cfg["toy"]["seeds"]] if mode == "toy"
             else cfg["real"]["campaigns"])
    rows, pps = [], []
    for name in names:
        d = np.load(base / "predictions" / f"{name}.npz")
        for task in cfg["tasks"]:
            pp = per_plant(d, task, cfg["folds"])
            pps.append(pp.assign(dataset=name, task=task))
            rows += skill_rows(pp, name, task, cfg["bootstrap"]["draws"], cfg["bootstrap"]["seed"])
    sk = pd.DataFrame(rows); sk.to_csv(base / "tables/skill.csv", index=False)
    pd.concat(pps).to_csv(base / "tables/per_plant_mse.csv", index=False)
    g = cfg["gates"]
    gates = []
    if mode == "toy":
        sk["setting"] = sk.dataset.str.rsplit("_", n=1).str[0]
        m = sk.groupby(["setting", "task", "method", "reference"]).skill.mean().reset_index()
        for (st, task), x in m.groupby(["setting", "task"]):
            v = x[(x.method == "gt_impute") & (x.reference == "ridge_combo")].skill.iat[0]
            gates.append(dict(gate="gt >= ridge - 0.01", setting=st, task=task, value=v,
                              passed=bool(v >= g["toy_min_skill_vs_ridge"])))
            if st == "both":
                r = x[(x.method == "ridge_combo") & (x.reference == "plant_mean")].skill.iat[0]
                gates.append(dict(gate="ridge beats plant mean", setting=st, task=task, value=r, passed=bool(r > 0)))
    else:
        for (ds, task), x in sk.groupby(["dataset", "task"]):
            for m_, ref, label in [("ridge_combo", "local_level", "linear model useful"),
                                   ("gt_impute", "ridge_combo", "deep model useful")]:
                r = x[(x.method == m_) & (x.reference == ref)].iloc[0]
                gates.append(dict(gate=label, dataset=ds, task=task, value=r.skill, ci_low=r.ci_low,
                                  passed=bool(r.skill > g["real_min_skill"] and r.ci_low > 0)))
    gt = pd.DataFrame(gates); gt.to_csv(base / "tables/gates.csv", index=False)
    pd.set_option("display.width", 200)
    print(gt.round(4).to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
