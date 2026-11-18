"""Run every ADR-002 model on every rolling origin of both TX campaigns.

Usage: python scripts/run_baseline_v2.py experiments/baseline_v2/config.yaml [--no-fm]
Writes experiments/baseline_v2/predictions/<campaign>_h<h>.npz with CLR-space predictions.
"""

from __future__ import annotations

import sys
import time
from functools import partial
from pathlib import Path

import numpy as np
import yaml

from wwdl import baselines as B
from wwdl import pooled as PL
from wwdl.tx_data import attach_plants, load_tx
from wwdl.tx_panel import build_panel, make_history, shuffled_history, target

ROOT = Path(__file__).resolve().parents[1]
PER_PLANT = {
    "persistence": B.persistence, "train_mean": B.train_mean,
    "rolling_mean_4": partial(B.rolling_mean, window=4), "rolling_mean_8": partial(B.rolling_mean, window=8),
    "ewma": B.ewma, "mean_revert_taxon": B.mean_revert_taxon,
    "ridge_ar1": partial(B.ridge_ar, p=1), "ridge_ar2": partial(B.ridge_ar, p=2),
}
PANEL = {
    "shrunk_ewma": lambda hs, h: PL.shrunk_ewma(hs.zf, h, hs.cities, hs.usable),
    "pooled_ar2_genus": lambda hs, h: PL.pooled_ar(hs.zf, h, hs.cities, hs.usable, 2, False, "genus"),
    "pooled_ar2_global": lambda hs, h: PL.pooled_ar(hs.zf, h, hs.cities, hs.usable, 2, False, "global"),
    "cross_ar1": lambda hs, h: PL.pooled_ar(hs.zf, h, hs.cities, hs.usable, 1, True, "genus"),
}


def z_models(hs, h, names):
    """Per-plant + panel models in z units -> dict name -> (P, G)."""
    out = {}
    for n in names:
        if n in PER_PLANT:
            out[n] = np.stack([PER_PLANT[n](hs.zf[p], h) if hs.usable[p] else np.zeros(hs.zf.shape[2])
                               for p in range(hs.zf.shape[0])])
        else:
            out[n] = PANEL[n](hs, h)
    return out


def fm_models(hs, panel, H, names):
    from wwdl import foundation as F

    out = {}
    if "chronos_bolt" in names:
        out["chronos_bolt"] = F.chronos_bolt(hs.clr_ff, hs.first, hs.usable, panel.fm_genera, H)
    if "chronos2_cov" in names:
        out["chronos2_cov"] = F.chronos2_multi(hs.clr_ff, hs.usable, panel.fm_genera, H)
    return out  # CLR units, (H, P, G)


def run_campaign(panel, cfg, min_train, use_fm, rng):
    hs_list = cfg["horizons"]
    names = cfg["per_plant_models"] + cfg["panel_models"] + (cfg["fm_models"] if use_fm else [])
    sh_names = [m for m in cfg["shuffle_models"] if use_fm or m not in cfg["fm_models"]]
    all_names = names + [f"shuffle__{m}" for m in sh_names]
    P, W, G = panel.clr.shape
    res = {h: dict(pred=[], truth=[], last=[], mask=[], origins=[]) for h in hs_list}
    for origin in range(min_train, W):
        t0 = time.time()
        hist, hsh = make_history(panel, origin), None
        hsh = shuffled_history(hist, rng)
        fm = fm_models(hist, panel, max(hs_list), [m for m in names if m in cfg["fm_models"]]) if use_fm else {}
        fm_sh = fm_models(hsh, panel, max(hs_list), [m for m in sh_names if m in cfg["fm_models"]]) if use_fm else {}
        for h in hs_list:
            if origin + h - 1 >= W:
                continue
            truth, mask = target(panel, hist, origin, h)
            z = z_models(hist, h, [m for m in names if m not in cfg["fm_models"]])
            zs = z_models(hsh, h, [m for m in sh_names if m not in cfg["fm_models"]])
            to_clr = lambda a: a * hist.std + hist.mean  # noqa: E731
            stack = []
            for n in all_names:
                base = n.split("__")[-1]
                if base in cfg["fm_models"]:
                    stack.append((fm_sh if n.startswith("shuffle__") else fm)[base][h - 1])
                else:
                    stack.append(to_clr((zs if n.startswith("shuffle__") else z)[base]))
            r = res[h]
            r["pred"].append(np.stack(stack)); r["truth"].append(truth); r["mask"].append(mask)
            r["last"].append(hist.clr_ff[:, -1]); r["origins"].append(origin)
        print(f"origin {origin}/{W - 1} {time.time() - t0:.1f}s", flush=True)
    return res, all_names


def main(config_path: str, use_fm: bool) -> None:
    cfg = yaml.safe_load(Path(config_path).read_text())
    exp = Path(config_path).parent
    (exp / "predictions").mkdir(exist_ok=True)
    samples, counts, taxonomy = load_tx(ROOT)
    samples = attach_plants(samples, ROOT)
    rng = np.random.default_rng(cfg["seed"])
    for camp, cc in cfg["campaigns"].items():
        panel = build_panel(samples, counts, taxonomy.index.to_numpy(), camp, cfg["min_weeks"],
                            cc["min_train"], cfg["min_prevalence"], cfg["n_fm_genera"])
        print(f"== {camp}: {len(panel.plants)} plants, {len(panel.weeks)} weeks, {panel.clr.shape[2]} genera", flush=True)
        res, names = run_campaign(panel, cfg, cc["min_train"], use_fm, rng)
        for h, r in res.items():
            np.savez_compressed(exp / "predictions" / f"{camp}_h{h}.npz",
                                pred=np.stack(r["pred"], axis=1).astype("float32"),  # (M, O, P, G)
                                truth=np.stack(r["truth"]).astype("float32"), last=np.stack(r["last"]).astype("float32"),
                                mask=np.stack(r["mask"]), origins=np.array(r["origins"]), models=np.array(names),
                                plants=panel.plants.astype("U16"), cities=panel.cities.astype("U16"),
                                genera=panel.genera.astype("U16"), fm_genera=panel.fm_genera,
                                weeks=panel.weeks.strftime("%Y-%m-%d").to_numpy().astype("U10"))
            print(f"saved {camp} h={h}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], use_fm="--no-fm" not in sys.argv)
