"""ADR-009 probe A summary and decision rules.

Usage: python scripts/summarize_lowdepth.py experiments/lowdepth_v1/config.yaml <toy|real>
Writes <mode>/tables/{summary,gates,tier_summary[,virus_summary]}.csv.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

MODELS = ["naive", "lin_ridge", "lin_ridge_z", "mlp"]


def load(tab, kind):
    fs = sorted(tab.glob(f"{kind}_*.csv"))
    return pd.concat([pd.read_csv(f) for f in fs]) if fs else None


def skill(df, model, ref, B, seed, err="sse", n="n"):
    """1 - MSE(model) / MSE(ref) with a plant-cluster bootstrap 95% interval."""
    p = df.groupby(["plant", "model"])[[err, n]].sum().unstack("model")
    a, b = p[(err, model)].to_numpy(), p[(err, ref)].to_numpy()
    idx = np.random.default_rng(seed).integers(0, len(a), (B, len(a)))
    bs = 1 - a[idx].sum(1) / b[idx].sum(1)
    return 1 - a.sum() / b.sum(), *np.quantile(bs, [0.025, 0.975])


def main(cfg_path, mode):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    tab = Path(cfg_path).parent / mode / "tables"
    B, seed, g = cfg["bootstrap"]["draws"], cfg["bootstrap"]["seed"], cfg["gates"]
    smp, dec, tiers, vir = load(tab, "samples"), load(tab, "decomp"), load(tab, "tiers"), load(tab, "virus")
    rows = []
    for (ds, D), x in smp.groupby(["dataset", "depth"]):
        r = dict(dataset=ds, depth=D, n_samples=x["sample"].nunique())
        for m in MODELS:
            y = x[x.model == m]
            r[f"mse_{m}"] = y.sse.sum() / y.n.sum()
        r["skill"], r["skill_lo"], r["skill_hi"] = skill(x, "mlp", "lin_ridge_z", B, seed)
        r["skill_lin_z_vs_lin"] = 1 - r["mse_lin_ridge_z"] / r["mse_lin_ridge"]
        d = dec[(dec.dataset == ds) & (dec.depth == D)].groupby("k")[["gain_total", "gain_inside"]].sum()
        for k in d.index:
            r[f"top{k}_share"] = d.loc[k, "gain_inside"] / d.loc[k, "gain_total"]
        rows.append(r)
    sm = pd.DataFrame(rows)
    sm.to_csv(tab / "summary.csv", index=False)
    t = tiers.groupby(["dataset", "depth", "tier", "model"])[["sse", "n"]].sum()
    (t.sse / t.n).unstack("model").to_csv(tab / "tier_summary.csv")
    if vir is not None:
        v = vir.groupby(["depth", "genus", "model"]).err2.mean().unstack("model")
        vs = []
        for (D, ge), x in vir.groupby(["depth", "genus"]):
            s, lo, hi = skill(x.assign(n=1), "mlp", "lin_ridge_z", B, seed, err="err2")
            vs.append(dict(depth=D, genus=ge, skill=s, lo=lo, hi=hi))
        v.join(pd.DataFrame(vs).set_index(["depth", "genus"])).to_csv(tab / "virus_summary.csv")
    gates = []
    if mode == "toy":
        t = cfg["toy"]
        sm["kind"] = sm.dataset.str.rsplit("_", n=1).str[0]
        lin = sm[sm.kind == "linear"]
        gates.append(dict(gate="(i) linear: |skill mlp vs lin_ridge_z| <= tol at every depth", value=lin.skill.abs().max(),
                          passed=bool((lin.skill.abs() <= t["linear_tol"]).all())))
        nl = sm[(sm.kind == "nonlinear") & (sm.depth == t["nonlinear_depth"])]
        gates.append(dict(gate="(ii) nonlinear: skill > min at 1e5", value=nl.skill.mean(),
                          passed=bool((nl.skill > t["nonlinear_min_skill"]).all())))
    else:
        for _, r in sm.iterrows():
            ok = r.skill > g["min_skill"] and r.skill_lo > 0 and r.top3_share < g["max_top3_share"]
            gates.append(dict(gate="nonlinear useful", depth=r.depth, value=r.skill, ci_low=r.skill_lo,
                              top3_share=r.top3_share, passed=bool(ok)))
        gates.append(dict(gate="any depth passes", passed=any(x["passed"] for x in gates)))
    gt = pd.DataFrame(gates)
    gt.to_csv(tab / "gates.csv", index=False)
    pd.set_option("display.width", 220)
    print(sm.round(4).to_string(index=False)); print(); print(gt.round(4).to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
