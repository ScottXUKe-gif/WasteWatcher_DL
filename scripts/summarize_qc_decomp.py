"""ADR-012 A summary: Spearman rho of the decomposition parts and factor scores with within-plant centred technical
covariates (plant-cluster bootstrap), the reading rule, and the flagged cells.

Usage: python scripts/summarize_qc_decomp.py experiments/qc_decomp_v1/config.yaml
Writes real/tables/{assoc,factor_assoc,reading,flags}.csv.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import rankdata

COV = ["log10_depth", "zero_frac", "virus_share", "euk_share"]
ABS = {"log10_depth", "virus_share", "euk_share"}  # ADR-012: |centred| for depth and the shares


def rho(a, b):
    return np.corrcoef(rankdata(a), rankdata(b))[0, 1]


def boot_rho(df, a, b, B, seed):
    plants = df.plant.unique()
    rows = {p: np.flatnonzero(df.plant.to_numpy() == p) for p in plants}
    rng = np.random.default_rng(seed)
    x, y = df[a].to_numpy(), df[b].to_numpy()
    bs = [rho(x[i], y[i]) for i in (np.concatenate([rows[p] for p in rng.choice(plants, len(plants))]) for _ in range(B))]
    return rho(x, y), *np.quantile(bs, [0.025, 0.975])


def main(cfg_path):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    tab = Path(cfg_path).parent / "real" / "tables"
    B, seed, nf = cfg["bootstrap"]["draws"], cfg["bootstrap"]["seed"], cfg["n_factors_reported"]
    assoc, fassoc = [], []
    for f in sorted(tab.glob("cells_*.csv")):
        df, fits = pd.read_csv(f, dtype={"dataset": str}), pd.read_csv(tab / f.name.replace("cells", "fits"))
        ds = df.dataset.iloc[0]
        for c in COV:
            df[f"x_{c}"] = df[f"c_{c}"].abs() if c in ABS else df[f"c_{c}"]
            for part in ("d_par", "d_perp"):
                r, lo, hi = boot_rho(df, part, f"x_{c}", B, seed)
                assoc.append(dict(dataset=ds, part=part, covariate=c, abs_used=c in ABS, rho=r, lo=lo, hi=hi))
            for j in range(1, nf + 1):
                matched = bool((fits[f"cos_f{j}"] >= cfg["min_cos_match"]).all())
                r, lo, hi = boot_rho(df, f"f{j}", f"c_{c}", B, seed) if matched else (np.nan,) * 3
                per = {f"rho_fold{k}": rho(x[f"f{j}"], x[f"c_{c}"]) for k, x in df.groupby("fold")}
                fassoc.append(dict(dataset=ds, factor=j, covariate=c, matched=matched, min_cos=fits[f"cos_f{j}"].min(),
                                   rho=r, lo=lo, hi=hi, **per))
    a = pd.DataFrame(assoc)
    reading = []
    m = cfg["reading"]["min_abs_rho"]
    for c, x in a.groupby("covariate"):
        par, perp = x[x.part == "d_par"].set_index("dataset"), x[x.part == "d_perp"].set_index("dataset")
        tech = bool(((par.rho.abs() >= m) & ((par.lo > 0) | (par.hi < 0))).all())
        spec = bool((par.rho.abs() > perp.rho.abs()).all())
        reading.append(dict(covariate=c, shared_factor_technical=tech, specific_to_factor=spec,
                            **{f"rho_par_{d}": par.rho[d] for d in par.index}, **{f"rho_perp_{d}": perp.rho[d] for d in perp.index}))
    flags = pd.concat([pd.read_csv(f, dtype={"dataset": str}) for f in sorted(tab.glob("cells_*.csv"))])
    flags = flags[flags.flag].sort_values("q_per_genus", ascending=False)
    keep = ["dataset", "plant", "week", "samples", "q_per_genus", "d_par", "d_perp"] + COV + [f"c_{c}" for c in COV]
    for name, d in [("assoc", a), ("factor_assoc", pd.DataFrame(fassoc)), ("reading", pd.DataFrame(reading)), ("flags", flags[keep])]:
        d.to_csv(tab / f"{name}.csv", index=False)
    pd.set_option("display.width", 220)
    print(a.round(3).to_string(index=False)); print(pd.DataFrame(reading).round(3).to_string(index=False))
    print(pd.DataFrame(fassoc)[["dataset", "factor", "covariate", "matched", "min_cos", "rho", "lo", "hi"]].round(3).to_string(index=False))
    print(len(flags), "flagged"); print(flags[keep].head(12).round(3).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1])
