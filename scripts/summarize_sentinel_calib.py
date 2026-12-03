"""ADR-008 summary and decision rules.

Usage: python scripts/summarize_sentinel_calib.py experiments/sentinel_calib_v1/config.yaml <toy|real>
Writes <mode>/tables/{summary,gates}.csv.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

KEYS = ["dataset", "scenario", "variant"]


def load(tab, kind):
    return pd.concat([pd.read_csv(f, dtype={"dataset": str}) for f in sorted(tab.glob(f"{kind}_*.csv"))])


def pooled(df, by):
    s = df.groupby(by)[["n_target", "cells", "nll", "cov80", "cov95"]].sum().reset_index()
    return s.assign(cov80=s.cov80 / s.n_target, cov95=s.cov95 / s.n_target, nll_clr_per_genus=s.nll / s.cells)


def in_band(r, g):
    return bool(g["cov80"][0] <= r.cov80 <= g["cov80"][1] and g["cov95"][0] <= r.cov95 <= g["cov95"][1])


def nll_diff(pl, ds, sc, B, seed):
    """S+D minus frozen NLL per genus (CLR), plants resampled (P-random: per-plant sums over draws)."""
    x = pl[(pl.dataset == ds) & (pl.scenario == sc)].groupby(["variant", "plant"])[["nll", "cells"]].sum()
    a, f = x.loc["S+D"], x.loc["frozen"].loc[x.loc["S+D"].index]
    d, n = (a.nll - f.nll).to_numpy(), a.cells.to_numpy()
    idx = np.random.default_rng(seed).integers(0, len(d), (B, len(d)))
    bs = d[idx].sum(1) / n[idx].sum(1)
    return d.sum() / n.sum(), *np.quantile(bs, [0.025, 0.975])


def main(cfg_path, mode):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    tab = Path(cfg_path).parent / mode / "tables"
    pl, fits, g = load(tab, "plant"), load(tab, "fits"), cfg["gates"]
    gates = []
    if mode == "toy":
        pl["run"] = pl.dataset.str.rsplit("_", n=1).str[0]
        fits["run"] = fits.dataset.str.rsplit("_", n=1).str[0]
        sm = pooled(pl, ["run", "variant"])
        dr = pooled(pl[pl.dropped], ["run", "variant"]).set_index(["run", "variant"])
        v = sm.set_index(["run", "variant"])
        gates.append(dict(run="ramp", requirement="frozen cov95 < 0.92 and S cov95 in [0.92, 0.98]",
                          value=v.loc[("ramp", "frozen"), "cov95"], value2=v.loc[("ramp", "S"), "cov95"],
                          passed=bool(v.loc[("ramp", "frozen"), "cov95"] < g["cov95"][0]
                                      and g["cov95"][0] <= v.loc[("ramp", "S"), "cov95"] <= g["cov95"][1])))
        gates.append(dict(run="noramp", requirement="S coverage inside both bands", value=v.loc[("noramp", "S"), "cov80"],
                          value2=v.loc[("noramp", "S"), "cov95"], passed=in_band(v.loc[("noramp", "S")], g)))
        gam = fits[fits.run == "psent"].gamma
        a, b = dr.loc[("psent", "S+D"), "cov95"], dr.loc[("psent", "S"), "cov95"]
        gates.append(dict(run="psent", requirement="gamma > 0 (every seed) and S+D dropped-plant cov95 closer to 0.95 than S",
                          value=gam.min(), value2=a, value3=b, passed=bool((gam > 0).all() and abs(a - 0.95) < abs(b - 0.95))))
    else:
        sm = pooled(pl, KEYS)
        B, seed = cfg["bootstrap"]["draws"], cfg["bootstrap"]["seed"]
        n_pass = 0
        for (ds, sc), x in sm.groupby(["dataset", "scenario"]):
            r = x.set_index("variant").loc["S+D"]
            ok = in_band(r, g)
            n_pass += ok
            gates.append(dict(rule="1 recalibrated (S+D)", dataset=ds, scenario=sc, value=r.cov80, value2=r.cov95, passed=ok))
            v, lo, hi = nll_diff(pl, ds, sc, B, seed)
            gates.append(dict(rule="2 better density (S+D - frozen, nats/genus)", dataset=ds, scenario=sc, value=v,
                              ci_low=lo, ci_high=hi, passed=bool(hi < 0)))
        gates.append(dict(rule="adopt S+D", value=n_pass, passed=bool(n_pass >= g["min_scenarios_pass"])))
    sm.to_csv(tab / "summary.csv", index=False)
    gt = pd.DataFrame(gates)
    gt.to_csv(tab / "gates.csv", index=False)
    pd.set_option("display.width", 220)
    print(sm.round(4).to_string(index=False)); print(); print(gt.round(4).to_string(index=False))
    print(); print(fits.groupby([c for c in ("run", "dataset") if c in fits][:1] + ["scenario"])[["gamma", "replay_frac_dt2", "n_pseudo", "pseudo_dt_mean"]].mean().round(3))


if __name__ == "__main__":
    main(*sys.argv[1:])
