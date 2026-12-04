"""ADR-010 summary and decision rules.

Usage: python scripts/summarize_sentinel_gcal.py experiments/sentinel_gcal_v1/config.yaml <toy|real>
Writes <mode>/tables/{summary,dispersion,groups,gates}.csv; real also virus.csv.
Delta = mean over genera of |cov95_g - 0.95|; ratios Sg+D / S+D with a plant-cluster bootstrap (real).
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from summarize_sentinel_calib import in_band, load, pooled  # noqa: E402

KEYS = ["dataset", "scenario", "variant"]
LO, HI = 0.92, 0.98


def arrays(x, plants):
    """(P, G) target and covered-95 counts of one (dataset, scenario, variant) from the plant x genus table."""
    p = x.pivot_table(index="plant", columns="gidx", values=["n_target", "cov95"], aggfunc="sum", fill_value=0)
    return p["n_target"].reindex(plants, fill_value=0).to_numpy(), p["cov95"].reindex(plants, fill_value=0).to_numpy()


def disp(n, c, cols=None):
    """Delta and share of genera outside [0.92, 0.98]; n, c (..., P, G) summed over plants."""
    N, Cv = n.sum(-2), c.sum(-2)
    if cols is not None:
        N, Cv = N[..., cols], Cv[..., cols]
    cov = np.where(N > 0, Cv / np.maximum(N, 1), np.nan)
    return np.nanmean(np.abs(cov - 0.95), -1), np.nanmean((cov < LO) | (cov > HI), -1)


def ratio(a, b, B, seed, cols=None):
    """Delta(a) / Delta(b) with plants resampled jointly; a, b = (n, c) arrays (P, G)."""
    idx = np.random.default_rng(seed).integers(0, a[0].shape[0], (B, a[0].shape[0]))
    da, db = disp(a[0][idx], a[1][idx], cols)[0], disp(b[0][idx], b[1][idx], cols)[0]
    return disp(*a, cols)[0] / disp(*b, cols)[0], *np.quantile(da / db, [0.025, 0.975])


def nll_diff(pl, ds, sc, B, seed):
    x = pl[(pl.dataset == ds) & (pl.scenario == sc)].groupby(["variant", "plant"])[["nll", "cells"]].sum()
    a, f = x.loc["Sg+D"], x.loc["S+D"].loc[x.loc["Sg+D"].index]
    d, n = (a.nll - f.nll).to_numpy(), a.cells.to_numpy()
    idx = np.random.default_rng(seed).integers(0, len(d), (B, len(d)))
    return d.sum() / n.sum(), *np.quantile(d[idx].sum(1) / n[idx].sum(1), [0.025, 0.975])


def main(cfg_path, mode):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    tab = Path(cfg_path).parent / mode / "tables"
    B, seed, g = cfg["bootstrap"]["draws"], cfg["bootstrap"]["seed"], cfg["gates"]
    pl = load(tab, "plant")
    pgt = pd.concat([pd.read_csv(f, dtype={"dataset": str}) for f in sorted(tab.glob("plant_genus_*.csv.gz"))])
    info = {f.stem.split("_", 1)[1]: pd.read_csv(f) for f in sorted(tab.glob("genus_*.csv"))}
    sm = pooled(pl, KEYS)
    rows, groups, virus, dsp = [], [], [], []
    group_col = "true_factor" if mode == "toy" else "tier"
    for (ds, sc), x in pgt.groupby(["dataset", "scenario"]):
        plants, gi = sorted(x.plant.unique()), info[ds]
        A = {v: arrays(y, plants) for v, y in x.groupby("variant")}
        vir = np.flatnonzero(gi.genus.isin(cfg["virus_genera"]).to_numpy()) if mode == "real" else None
        for v, (n, c) in A.items():
            d, sh = disp(n, c)
            r = dict(dataset=ds, scenario=sc, variant=v, delta=d, share_out=sh)
            if vir is not None:
                r["delta_virus"] = disp(n, c, vir)[0]
            rows.append(r)
            N, Cv = n.sum(0), c.sum(0)
            for lev, cols in gi.groupby(group_col).gidx:
                cols = cols.to_numpy()
                groups.append(dict(dataset=ds, scenario=sc, variant=v, group=lev, cov95=Cv[cols].sum() / N[cols].sum(),
                                   delta=disp(n, c, cols)[0]))
            if vir is not None:
                N80 = x[x.variant == v].groupby("gidx")[["n_target", "cov80", "cov95"]].sum()
                for j in vir:
                    virus.append(dict(dataset=ds, scenario=sc, variant=v, genus=gi.genus[j], n=N80.n_target.get(j, 0),
                                      cov80=N80.cov80.get(j, 0) / N80.n_target.get(j, 1),
                                      cov95=N80.cov95.get(j, 0) / N80.n_target.get(j, 1)))
        for v in [k for k in A if k.startswith("Sg+D")]:
            r = dict(dataset=ds, scenario=sc, variant=v)
            r["ratio"], r["ratio_lo"], r["ratio_hi"] = ratio(A[v], A["S+D"], B, seed)
            if vir is not None:
                r["ratio_virus"], r["ratio_virus_lo"], r["ratio_virus_hi"] = ratio(A[v], A["S+D"], B, seed, vir)
            dsp.append(r)
    sm = sm.merge(pd.DataFrame(rows), on=KEYS)
    dsp = pd.DataFrame(dsp)
    gates = []
    if mode == "toy":
        t = cfg["toy"]
        for df in (sm, dsp):
            df["run"] = df.dataset.str.rsplit("_", n=1).str[0]
        cov = pooled(pl.assign(run=pl.dataset.str.rsplit("_", n=1).str[0]), ["run", "variant"]).set_index(["run", "variant"])
        dl = sm.groupby(["run", "variant"]).delta.mean()
        for run, lim in (("shift", t["max_ratio_shift"]), ("noshift", t["max_ratio_noshift"])):
            rr, c = dl[(run, "Sg+D")] / dl[(run, "S+D")], cov.loc[(run, "Sg+D")]
            gates.append(dict(run=run, requirement=f"mean Delta(Sg+D) / Delta(S+D) <= {lim}, Sg+D pooled in both bands",
                              value=rr, value2=c.cov80, value3=c.cov95, passed=bool(rr <= lim and in_band(c, g))))
    else:
        n1 = n2 = 0
        for (ds, sc), x in sm.groupby(["dataset", "scenario"]):
            r = x.set_index("variant").loc["Sg+D"]
            d = dsp[(dsp.dataset == ds) & (dsp.scenario == sc) & (dsp.variant == "Sg+D")].iloc[0]
            ok1, ok2 = in_band(r, g), bool(d.ratio_hi < 1)
            n1, n2 = n1 + ok1, n2 + ok2
            gates.append(dict(rule="1 no pooled harm", dataset=ds, scenario=sc, value=r.cov80, value2=r.cov95, passed=ok1))
            gates.append(dict(rule="2 less dispersion (ratio CI hi < 1)", dataset=ds, scenario=sc, value=d.ratio,
                              ci_low=d.ratio_lo, ci_high=d.ratio_hi, passed=ok2))
            v, lo, hi = nll_diff(pl, ds, sc, B, seed)
            gates.append(dict(rule="NLL Sg+D - S+D (nats/genus, descriptive)", dataset=ds, scenario=sc, value=v,
                              ci_low=lo, ci_high=hi, passed=np.nan))
        k = g["min_scenarios_pass"]
        gates.append(dict(rule="adopt Sg+D", value=n1, value2=n2, passed=bool(n1 >= k and n2 >= k)))
        pd.DataFrame(virus).to_csv(tab / "virus.csv", index=False)
    sm.to_csv(tab / "summary.csv", index=False)
    dsp.to_csv(tab / "dispersion.csv", index=False)
    pd.DataFrame(groups).to_csv(tab / "groups.csv", index=False)
    gt = pd.DataFrame(gates)
    gt.to_csv(tab / "gates.csv", index=False)
    pd.set_option("display.width", 250)
    cols = [c for c in ["dataset", "scenario", "variant", "cov80", "cov95", "nll_clr_per_genus", "delta", "share_out",
                        "delta_virus"] if c in sm]
    print(sm[cols].round(4).to_string(index=False)); print(); print(dsp.round(3).to_string(index=False))
    print(); print(gt.round(4).to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
