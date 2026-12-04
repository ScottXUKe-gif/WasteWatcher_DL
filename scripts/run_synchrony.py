"""ADR-012 C: per-genus borrowing gain b = 1 - SSE(ridge_combo) / SSE(local_level) (task B, fold z scale), by taxon
group within abundance quintiles, and the stratified difference of each group vs Bacteria.

Usage: python scripts/run_synchrony.py experiments/synchrony_v1/config.yaml
Writes tables/{genus,quintile,stratified,virus,reading}.csv.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from wwdl import synchrony as Y
from wwdl.tx_data import attach_plants, load_tx
from wwdl.tx_panel import build_panel

ROOT = Path(__file__).resolve().parents[1]


def boot_mean(x, B, rng):
    m = x[rng.integers(0, len(x), (B, len(x)))].mean(1)
    return x.mean(), *np.quantile(m, [0.025, 0.975])


def main(cfg_path):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    icfg = yaml.safe_load((ROOT / cfg["impute_config"]).read_text())
    out = Path(cfg_path).parent / "tables"
    out.mkdir(parents=True, exist_ok=True)
    B, seed = cfg["bootstrap"]["draws"], cfg["bootstrap"]["seed"]
    s, X, tax = load_tx(ROOT)
    s = attach_plants(s, ROOT)
    R = icfg["real"]
    genus, quint, strat, virus = [], [], [], []
    for camp in cfg["campaigns"]:
        pn = build_panel(s, X, tax.index.to_numpy(), camp, R["min_weeks"], R["min_train"][camp], R["min_prevalence"],
                         R["n_fm_genera"])
        d = np.load(ROOT / cfg["predictions"] / f"{camp}.npz")
        assert (d["genera"] == np.asarray(pn.genera).astype("U16")).all()
        t = tax.loc[pn.genera]
        g = Y.borrowing_gain(d, cfg["task"], icfg["folds"]).assign(
            dataset=camp, genus=t.genus.astype(str).to_numpy(), cls=t["class"].astype(str).to_numpy(),
            group=Y.taxon_group(t, cfg["virus_genera"]).to_numpy(),
            mean_clr=np.nanmean(pn.clr, axis=(0, 1)))
        g["tier"] = pd.qcut(g.mean_clr, 5, labels=False)
        genus.append(g)
        rng = np.random.default_rng(seed)
        for (q, grp), x in g.groupby(["tier", "group"]):
            m, lo, hi = boot_mean(x.b.to_numpy(), B, rng)
            quint.append(dict(dataset=camp, tier=q, group=grp, n_genera=len(x), mean_b=m, lo=lo, hi=hi))
        for grp in cfg["compare"]:
            pt, lo, hi, n = Y.stratified_diff(g, grp, B=B, seed=seed)
            strat.append(dict(dataset=camp, group=grp, diff_vs_bacteria=pt, lo=lo, hi=hi, n_genera=n))
        base = g[g.group == "Bacteria"].groupby("tier").b.mean()
        for _, r in g[g.group == "Human-virus panel"].iterrows():
            virus.append(dict(dataset=camp, genus=r.genus, tier=r.tier, b=r.b, bacteria_mean_b_in_tier=base.get(r.tier)))
    st = pd.DataFrame(strat)
    reading = []
    for grp, x in st.groupby("group"):
        excl = ((x.lo > 0) | (x.hi < 0)).all()
        same = len(np.unique(np.sign(x.diff_vs_bacteria))) == 1
        reading.append(dict(group=grp, differs_from_bacteria=bool(excl and same),
                            **{f"diff_{r.dataset}": r.diff_vs_bacteria for r in x.itertuples()}))
    for name, df in [("genus", pd.concat(genus)), ("quintile", pd.DataFrame(quint)), ("stratified", st),
                     ("virus", pd.DataFrame(virus)), ("reading", pd.DataFrame(reading))]:
        df.to_csv(out / f"{name}.csv", index=False)
    pd.set_option("display.width", 200)
    print(st.round(4).to_string(index=False)); print(pd.DataFrame(reading).round(4).to_string(index=False))
    print(pd.DataFrame(quint).pivot_table(index=["dataset", "tier"], columns="group", values="mean_b").round(3))


if __name__ == "__main__":
    main(sys.argv[1])
