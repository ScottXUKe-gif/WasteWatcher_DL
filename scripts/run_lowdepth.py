"""ADR-009 probe A: low-depth reconstruction, one dataset per call (all folds, depths and MLP seeds).

Usage:
  python scripts/run_lowdepth.py experiments/lowdepth_v1/config.yaml toy <linear|nonlinear> <toy_seed>
  python scripts/run_lowdepth.py experiments/lowdepth_v1/config.yaml real
Writes <mode>/tables/{samples,tiers,decomp,fits[,virus]}_<name>.csv.
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from wwdl import lowdepth as L
from wwdl.lowdepth_mlp import Trainer
from wwdl.transform import clr_transform

ROOT = Path(__file__).resolve().parents[1]


def load(cfg, mode, args):
    if mode == "toy":
        from wwdl.lowdepth_toy import make_counts
        counts, plants, camp, _ = make_counts(args[0], int(args[1]), **cfg["toy"]["generator"])
        return counts, plants, camp, None, f"{args[0]}_{args[1]}"
    from wwdl.tx_data import attach_plants, load_tx
    s, X, tax = load_tx(ROOT)
    s = attach_plants(s, ROOT)
    camp = (s.campaign == "2024").to_numpy().astype(int)
    return X, s.plant.to_numpy(), camp, tax["genus"].astype(str).to_numpy(), "real"


def err_rows(meta, idx, plants, preds, y, extra=None):
    rows = []
    for m, p in preds.items():
        e2 = (p - y) ** 2
        for j, i in enumerate(idx):
            rows.append(dict(**meta, sample=int(i), plant=plants[i], model=m, sse=float(e2[j].sum()), n=e2.shape[1]))
    return rows


def main(cfg_path, mode, *args):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    c = cfg["model"]
    counts, plants, camp, names, name = load(cfg, mode, args)
    folds = L.plant_folds(plants, camp, cfg["folds"])
    out = Path(cfg_path).parent / mode / "tables"
    out.mkdir(parents=True, exist_ok=True)
    T = {k: [] for k in ("samples", "tiers", "decomp", "fits", "virus")}
    for f in range(cfg["folds"]):
        t0 = time.time()
        tr, te_all = np.flatnonzero(folds != f), np.flatnonzero(folds == f)
        keep = L.genus_set(counts[tr], cfg["min_prevalence"])
        y = clr_transform(counts[:, keep].astype(float))
        tier = pd.qcut(y[tr].mean(0), 5, labels=False)
        vir = np.flatnonzero(np.isin(names[keep], cfg["virus_genera"])) if names is not None else []
        trainers = [Trainer(counts, keep, y, camp, plants, {**c, "thin_seed": cfg["thin_seed"], "depths": cfg["depths"]}, cfg["seed"] + s).fit(tr)
                    for s in range(c["seeds"])]
        for s, tz in enumerate(trainers):
            T["fits"].append(dict(dataset=name, fold=f, seed=s, epochs=tz.epochs, best_val=tz.best_val,
                                  gate=float(tz.net.gate.item()), G=int(keep.sum())))
        for D in cfg["depths"]:
            te = te_all[L.eligible(counts[te_all], D)]
            th_tr = L.stored_thin(counts, tr, D, cfg["thin_seed"])[:, keep]
            th_te = L.stored_thin(counts, te, D, cfg["thin_seed"])[:, keep]
            preds = {"naive": clr_transform(th_te)}
            fits = {}
            for m, z in [("lin_ridge", False), ("lin_ridge_z", True)]:
                fits[m] = L.fit_linear(L.inputs(th_tr, camp[tr], z), y[tr], plants[tr], c["inner_folds"])
                preds[m] = fits[m]["full"].predict(L.inputs(th_te, camp[te], z))
            Xte = L.inputs(th_te, camp[te], True)
            preds["mlp"] = np.mean([tz.predict_from(Xte, preds["lin_ridge_z"], D) for tz in trainers], axis=0)
            meta = dict(dataset=name, fold=f, depth=D)
            T["samples"] += err_rows(meta, te, plants, preds, y[te])
            for q in range(5):
                T["tiers"] += [dict(r, tier=q) for r in err_rows(meta, te, plants, {m: p[:, tier == q] for m, p in preds.items()}, y[te][:, tier == q])]
            for g in vir:
                for m, p in preds.items():
                    T["virus"] += [dict(**meta, sample=int(i), plant=plants[i], model=m, genus=names[keep][g], err2=float((p[j, g] - y[i, g]) ** 2))
                                   for j, i in enumerate(te)]
            r_oof = y[tr] - fits["lin_ridge_z"]["oof"]
            for k in cfg["decomp_k"]:
                U = L.top_directions(r_oof, k)
                rl, rm = preds["lin_ridge_z"] - y[te], preds["mlp"] - y[te]
                T["decomp"].append(dict(**meta, k=k, gain_total=float((rl ** 2).sum() - (rm ** 2).sum()),
                                        gain_inside=float(((rl @ U) ** 2).sum() - ((rm @ U) ** 2).sum())))
            T["fits"].append(dict(dataset=name, fold=f, depth=D, lam_ridge=fits["lin_ridge"]["lam"], lam_ridge_z=fits["lin_ridge_z"]["lam"],
                                  offset_ridge=fits["lin_ridge"]["offset"], offset_ridge_z=fits["lin_ridge_z"]["offset"],
                                  n_test=len(te)))
        print(f"[{name} fold {f}] G={keep.sum()} gates={[round(float(tz.net.gate.item()), 3) for tz in trainers]} "
              f"epochs={[tz.epochs for tz in trainers]} {time.time() - t0:.0f}s", flush=True)
    for k, v in T.items():
        if v:
            pd.DataFrame(v).to_csv(out / f"{k}_{name}.csv", index=False)
    print("saved", name, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
