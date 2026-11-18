"""baseline_v2 predictions -> tables (never refits a model).

Usage: python scripts/summarize_v2.py experiments/baseline_v2/config.yaml
Writes tables/{origin_mse, summary, decision, coverage, community, sse_<camp>_h<h>.npz}.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from wwdl.transform import inverse_clr

SUBSETS = ("all", "fm500")


def load(exp, camp, h):
    return dict(np.load(exp / "predictions" / f"{camp}_h{h}.npz"))


def sse_tables(d):
    """SSE[m, o, p] and N[o, p] per genus subset (only evaluated plant-weeks count)."""
    err = (d["pred"] - d["truth"][None]) ** 2  # (M, O, P, G)
    out = {}
    for s in SUBSETS:
        g = np.ones(err.shape[-1], bool) if s == "all" else d["fm_genera"]
        e = np.where(d["mask"][None, ..., None], err[..., g], 0.0)
        sse = e.sum(axis=-1)  # NaN if a model did not predict every genus of the subset
        out[s] = (sse, d["mask"] * g.sum())
    return out


def origin_mse(sse, n):
    return sse.sum(axis=2) / np.maximum(n.sum(axis=1), 1)  # (M, O)


def boot_skill(sse, n, m, ref, B, rng):
    """Block bootstrap over origins and plants of skill = 1 - mean_o MSE_m / mean_o MSE_ref."""
    O, P = n.shape
    wo = rng.multinomial(O, np.ones(O) / O, size=B)  # (B, O)
    wp = rng.multinomial(P, np.ones(P) / P, size=B)  # (B, P)
    num = lambda k: np.einsum("bp,op->bo", wp, sse[k]) / np.maximum(np.einsum("bp,op->bo", wp, n), 1)  # noqa: E731
    a, r = num(m), num(ref)
    return 1 - (wo * a).sum(1) / (wo * r).sum(1)


def community(d, mi):
    """Mean Aitchison and Bray-Curtis between truth and model mi over evaluated plant-weeks."""
    t, p = d["truth"][d["mask"]], d["pred"][mi][d["mask"]]
    t, p = t - t.mean(1, keepdims=True), p - p.mean(1, keepdims=True)
    ct, cp = inverse_clr(t), inverse_clr(p)
    return float(np.linalg.norm(t - p, axis=1).mean()), float((np.abs(ct - cp).sum(1) / (ct + cp).sum(1)).mean())


def coverage(d, mi, h, level=0.9):
    """Historical-innovation interval from this model's own past residuals (targets before the origin)."""
    resid = d["truth"] - d["pred"][mi]  # (O, P, G)
    hits, tot = 0, 0
    for k, o in enumerate(d["origins"]):
        past = [j for j, oj in enumerate(d["origins"]) if oj + h - 1 <= o - 1]
        if len(past) < 3:
            continue
        r = np.where(d["mask"][past][..., None], resid[past], np.nan)
        scale = np.maximum(np.nanstd(r, axis=0), 1e-3)  # (P, G)
        z = (r / scale).ravel(); z = z[np.isfinite(z)]
        lo, hi = np.quantile(z, [(1 - level) / 2, 1 - (1 - level) / 2])
        m = d["mask"][k]
        inside = (resid[k] >= lo * scale) & (resid[k] <= hi * scale)
        hits += np.nansum(inside[m]); tot += np.isfinite(resid[k][m]).sum()
    return hits / max(tot, 1)


def main(cfg_path):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    exp = Path(cfg_path).parent
    tab = exp / "tables"; tab.mkdir(exist_ok=True)
    dc, rng = cfg["decision"], np.random.default_rng(cfg["seed"])
    rows_o, rows_s, rows_c, rows_k = [], [], [], []
    for camp in cfg["campaigns"]:
        for h in cfg["horizons"]:
            d = load(exp, camp, h)
            models = list(d["models"])
            tables = sse_tables(d)
            np.savez_compressed(tab / f"sse_{camp}_h{h}.npz", models=d["models"], origins=d["origins"],
                                plants=d["plants"], **{f"sse_{s}": v[0] for s, v in tables.items()},
                                **{f"n_{s}": v[1] for s, v in tables.items()})
            for s, (sse, n) in tables.items():
                mse = origin_mse(sse, n)
                ref, rm4 = models.index(dc["reference"]), models.index("rolling_mean_4")
                for mi, m in enumerate(models):
                    rows_o += [dict(campaign=camp, h=h, subset=s, model=m, origin=int(o), mse=float(v))
                               for o, v in zip(d["origins"], mse[mi])]
                    bs = boot_skill(sse, n, mi, ref, dc["bootstrap"], rng)
                    rows_s.append(dict(campaign=camp, h=h, subset=s, model=m, rmse=float(np.sqrt(mse[mi].mean())),
                                       skill_vs_ewma=float(1 - mse[mi].mean() / mse[ref].mean()),
                                       ci_lo=float(np.quantile(bs, 0.025)), ci_hi=float(np.quantile(bs, 0.975)),
                                       win_vs_ewma=float(np.mean(mse[mi] < mse[ref])),
                                       skill_vs_rm4=float(1 - mse[mi].mean() / mse[rm4].mean()),
                                       n_origins=len(d["origins"])))
            for mi, m in enumerate(models):
                if not m.startswith("shuffle__") and np.isfinite(d["pred"][mi][d["mask"]]).all():
                    a, b = community(d, mi)
                    rows_k.append(dict(campaign=camp, h=h, model=m, aitchison=a, bray_curtis=b))
                if m in ("ewma", "shrunk_ewma", "pooled_ar2_genus", "cross_ar1"):
                    rows_c.append(dict(campaign=camp, h=h, model=m, coverage90=coverage(d, mi, h)))
    origin_tbl, summ = pd.DataFrame(rows_o), pd.DataFrame(rows_s)
    origin_tbl.to_csv(tab / "origin_mse.csv", index=False); summ.to_csv(tab / "summary.csv", index=False)
    pd.DataFrame(rows_c).to_csv(tab / "coverage.csv", index=False)
    pd.DataFrame(rows_k).to_csv(tab / "community.csv", index=False)
    decision(summ, origin_tbl, cfg).to_csv(tab / "decision.csv", index=False)
    print(pd.read_csv(tab / "decision.csv").round(3).to_string(index=False))


def decision(summ, origin_tbl, cfg):
    dc = cfg["decision"]
    groups = {m: "P" for m in ("shrunk_ewma", "pooled_ar2_genus", "pooled_ar2_global")}
    groups.update(cross_ar1="X", chronos_bolt="F", chronos2_cov="F")
    rows = []
    for camp in cfg["campaigns"]:
        for m, gname in groups.items():
            s = "fm500" if gname == "F" else "all"
            g = summ[(summ.campaign == camp) & (summ.h == dc["horizon"]) & (summ.subset == s)].set_index("model")
            if m not in g.index:
                continue
            tm, sh = g.loc["train_mean", "skill_vs_ewma"], g.loc[f"shuffle__{m}", "skill_vs_ewma"]
            a = g.loc[m, "skill_vs_ewma"] > dc["min_skill"] and g.loc[m, "ci_lo"] > 0
            b = g.loc[m, "win_vs_ewma"] >= dc["min_win_rate"]
            c = abs(sh - tm) <= dc["shuffle_tolerance"]
            rows.append(dict(campaign=camp, group=gname, model=m, subset=s, skill=g.loc[m, "skill_vs_ewma"],
                             ci_lo=g.loc[m, "ci_lo"], ci_hi=g.loc[m, "ci_hi"], win=g.loc[m, "win_vs_ewma"],
                             shuffle_skill=sh, train_mean_skill=tm, a=a, b=b, c=c, signal=bool(a and b and c)))
        o = origin_tbl[(origin_tbl.campaign == camp) & (origin_tbl.h == dc["horizon"]) & (origin_tbl.subset == "all")]
        piv = o.pivot(index="origin", columns="model", values="mse")
        gain = 1 - piv.cross_ar1.mean() / piv.pooled_ar2_genus.mean()
        rows.append(dict(campaign=camp, group="X-gain", model="cross_ar1 vs pooled_ar2_genus", subset="all",
                         skill=gain, win=float((piv.cross_ar1 < piv.pooled_ar2_genus).mean()),
                         signal=bool(gain > dc["cross_min_gain"] and (piv.cross_ar1 < piv.pooled_ar2_genus).mean() >= dc["min_win_rate"])))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    main(sys.argv[1])
