"""ADR-004 toy gate: one (setting, toy seed) per call.

Usage: python scripts/run_gt_toy.py experiments/gt_v1/toy/config.yaml <setting> <toy_seed>
Writes experiments/gt_v1/toy/predictions/<setting>_<seed>.npz
"""

import sys
from pathlib import Path

import numpy as np
import torch
import yaml

from wwdl.gt_data import graph_static
from wwdl.gt_run import run_panel
from wwdl.toy_panel import make_toy, oracle


def main(cfg_path, setting, seed):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    out = Path(cfg_path).parent / "predictions"; out.mkdir(exist_ok=True)
    sh = cfg["shape"]
    panel, truth = make_toy(setting, seed, P_cities=tuple(sh["P_cities"]), W=sh["W"], G=sh["G"], miss=sh["miss"])
    P, G = len(panel.plants), sh["G"]
    rng = np.random.default_rng(100 + seed)
    coords = np.c_[29 + rng.random(P), -97 + rng.random(P)]  # random coordinates, cities carry the structure
    same, dist = graph_static(panel.cities, coords)
    tax = np.stack([rng.integers(1, 11, G), rng.integers(1, 41, G), np.arange(1, G + 1)], axis=1)
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    res, names, gt_names, filt = run_panel(panel, cfg["min_train"], cfg["horizons"], cfg["variants"], cfg["model_seeds"],
                                           same, dist, tax_ids=tax, origins=cfg["origins"], refs=tuple(cfg["refs"]),
                                           oracle_fn=lambda o, h: oracle(truth, o, h), device=dev,
                                           log=lambda m: print(f"[{setting} {seed}] {m}", flush=True))
    arrays = {f"h{h}_{k}": v for h, r in res.items() for k, v in r.items()}
    arrays.update({f"filter_{n}": v for n, v in filt.items()})
    np.savez_compressed(out / f"{setting}_{seed}.npz", models=np.array(names), gt_models=np.array(gt_names),
                        horizons=np.array(cfg["horizons"]), **arrays)
    print("saved", setting, seed, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]))
