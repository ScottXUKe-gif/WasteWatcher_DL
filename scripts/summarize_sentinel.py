"""ADR-007 summary and gates.

Usage: python scripts/summarize_sentinel.py experiments/sentinel_v1/config.yaml <toy|real>
Writes <mode>/tables/{summary,gates}.csv.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

EST = ["carry", "local_level", "state", "ridge_combo", "offset_spatial"]


def per_plant(df):
    """Per plant sums, averaged over draws (P-random: each draw weighs the same)."""
    n_draws = df.draw.nunique()
    cols = [c for c in df.columns if c.startswith("sse_")] + ["n_all", "n_target", "cells", "nll", "cov80", "cov95"]
    return df.groupby("plant")[cols].sum() / n_draws


def boot(num, den, draws, rng):
    """Ratio sum(num)/sum(den) with a plant-cluster bootstrap 95% interval (num, den: per-plant arrays)."""
    idx = rng.integers(0, len(num), (draws, len(num)))
    b = num[idx].sum(1) / den[idx].sum(1)
    return num.sum() / den.sum(), *np.quantile(b, [0.025, 0.975])


def summary(df, B, seed):
    rows = []
    for (ds, task, sc), g in df.groupby(["dataset", "task", "scenario"]):
        pp = per_plant(g)
        rng = np.random.default_rng(seed)
        r = dict(dataset=ds, task=task, scenario=sc)
        for ref in ("local_level", "carry"):
            v, lo, hi = boot(pp["sse_ridge_combo"].to_numpy(), pp[f"sse_{ref}"].to_numpy(), B, rng)
            r.update({f"skill_vs_{ref}": 1 - v, f"skill_vs_{ref}_lo": 1 - hi, f"skill_vs_{ref}_hi": 1 - lo})
        for m in EST:
            if f"sse_{m}" in g and g[f"sse_{m}"].notna().any():  # offset_spatial exists for P scenarios only
                r[f"target_mse_{m}"] = pp[f"sse_{m}"].sum() / pp.n_target.sum()
                r[f"full_mse_{m}"] = pp[f"sse_{m}"].sum() / pp.n_all.sum()
        r.update(cov80=pp.cov80.sum() / pp.n_target.sum(), cov95=pp.cov95.sum() / pp.n_target.sum(),
                 nll_clr_per_genus=pp.nll.sum() / pp.cells.sum(), n_plants=len(pp))
        rows.append(r)
    return pd.DataFrame(rows)


def ratio(df, a, b, ds, task, B, seed):
    """Full-window MSE ratio scenario a / scenario b (ridge_combo), plants resampled jointly."""
    pa = per_plant(df[(df.dataset == ds) & (df.task == task) & (df.scenario == a)])
    pb = per_plant(df[(df.dataset == ds) & (df.task == task) & (df.scenario == b)]).loc[pa.index]
    sa, na, sb, nb = (x.to_numpy() for x in (pa.sse_ridge_combo, pa.n_all, pb.sse_ridge_combo, pb.n_all))
    idx = np.random.default_rng(seed).integers(0, len(sa), (B, len(sa)))
    bs = (sa[idx].sum(1) / na[idx].sum(1)) / (sb[idx].sum(1) / nb[idx].sum(1))
    return (sa.sum() / na.sum()) / (sb.sum() / nb.sum()), *np.quantile(bs, [0.025, 0.975])


def main(cfg_path, mode):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    tab = Path(cfg_path).parent / mode / "tables"
    df = pd.concat([pd.read_csv(f, dtype={"dataset": str}) for f in sorted(tab.glob("plant_metrics_*.csv"))])
    B, seed, g = cfg["bootstrap"]["draws"], cfg["bootstrap"]["seed"], cfg["gates"]
    sm = summary(df, B, seed)
    sm.to_csv(tab / "summary.csv", index=False)
    gates = []
    if mode == "toy":
        sm["setting"] = sm.dataset.str.rsplit("_", n=1).str[0]
        for st, x in sm.groupby("setting"):
            v = x.skill_vs_local_level.mean()
            ok = v > cfg["toy"]["gate_both_min_skill"] if st == "both" else abs(v) <= cfg["toy"]["gate_null_tol"]
            gates.append(dict(gate="ridge vs local_level (C50 nowcast)", setting=st, value=v, passed=bool(ok)))
    else:
        for _, r in sm[sm.task == "B"].iterrows():
            gates.append(dict(gate="1 spatial borrowing pays", dataset=r.dataset, scenario=r.scenario,
                              value=r.skill_vs_local_level, ci_low=r.skill_vs_local_level_lo,
                              passed=bool(r.skill_vs_local_level > g["skill_vs_local_level"] and r.skill_vs_local_level_lo > 0)))
            ok = g["cov80"][0] <= r.cov80 <= g["cov80"][1] and g["cov95"][0] <= r.cov95 <= g["cov95"][1]
            gates.append(dict(gate="2 calibrated", dataset=r.dataset, scenario=r.scenario, value=r.cov80,
                              value2=r.cov95, passed=bool(ok)))
        if {"P-sentinel", "P-random"} <= set(df.scenario):
            v, lo, hi = ratio(df, "P-sentinel", "P-random", "2024", "B", B, seed)
            gates.append(dict(gate="3 sentinel choice matters (MSE ratio sentinel/random)", dataset="2024",
                              value=v, ci_low=lo, ci_high=hi, passed=bool(hi < 1)))
            v, lo, hi = ratio(df, "C50", "P-sentinel", "2024", "B", B, seed)
            gates.append(dict(gate="4 cadence vs plants (MSE ratio C50/P-sentinel)", dataset="2024", value=v,
                              ci_low=lo, ci_high=hi, passed=bool(hi < 1 or lo > 1)))
    gt = pd.DataFrame(gates)
    gt.to_csv(tab / "gates.csv", index=False)
    pd.set_option("display.width", 220)
    print(sm.round(4).to_string(index=False)); print(); print(gt.round(4).to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
