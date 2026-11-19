"""ADR-006 imputation / nowcast experiment, one dataset per call.

Usage:
  python scripts/run_impute.py experiments/impute_v1/config.yaml toy <setting> <toy_seed>
  python scripts/run_impute.py experiments/impute_v1/config.yaml real <campaign>
Writes experiments/impute_v1/<toy|real>/predictions/<name>.npz.
"""

import sys
import time
from pathlib import Path

import numpy as np
import torch
import yaml

from wwdl.gt_data import graph_static, plant_coords
from wwdl.impute_data import assign_folds, holdout_cells, make_fold
from wwdl.impute_run import run_fold

ROOT = Path(__file__).resolve().parents[1]


def load_panel(cfg, mode, args):
    if mode == "toy":
        from wwdl.toy_panel import make_toy
        sh = cfg["toy"]["shape"]
        panel, _ = make_toy(args[0], int(args[1]), P_cities=tuple(sh["P_cities"]), W=sh["W"], G=sh["G"], miss=sh["miss"])
        rng = np.random.default_rng(100 + int(args[1]))
        coords = np.c_[29 + rng.random(len(panel.plants)), -97 + rng.random(len(panel.plants))]
        return panel, coords, f"{args[0]}_{args[1]}"
    from wwdl.tx_data import attach_plants, load_tx
    from wwdl.tx_panel import build_panel
    camp = args[0]
    s, X, tax = load_tx(ROOT)
    s = attach_plants(s, ROOT)
    panel = build_panel(s, X, tax.index.to_numpy(), camp, cfg["real"]["min_weeks"], cfg["real"]["min_train"][camp],
                        cfg["real"]["min_prevalence"], cfg["real"]["n_fm_genera"])
    return panel, plant_coords(ROOT, panel.plants), camp


def main(cfg_path, mode, *args):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    out = Path(cfg_path).parent / mode / "predictions"
    out.mkdir(parents=True, exist_ok=True)
    panel, coords, name = load_panel(cfg, mode, args)
    same, dist = graph_static(panel.cities, coords)
    cells = holdout_cells(panel.obs)
    fold_id = assign_folds(cells, cfg["folds"], cfg["fold_seed"])
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    save = {}
    for task in cfg["tasks"]:
        for k in range(cfg["folds"]):
            t0 = time.time()
            fold = make_fold(panel.clr, panel.obs, cells, fold_id, k)
            preds, y, test, beta = run_fold(fold, panel.cities, same, dist, task, cfg["model_seeds"], dev)
            save[f"{task}_{k}_truth"] = y.astype("float32")
            save[f"{task}_{k}_cells"] = test
            save[f"{task}_{k}_beta"] = beta
            for m, p in preds.items():
                save[f"{task}_{k}_pred__{m}"] = p.astype("float32")
            print(f"[{name}] task {task} fold {k}: {len(test)} cells, {time.time() - t0:.0f}s", flush=True)
    np.savez_compressed(out / f"{name}.npz", plants=panel.plants.astype("U16"), cities=panel.cities.astype("U16"),
                        genera=np.asarray(panel.genera).astype("U16"), **save)
    print("saved", name, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
