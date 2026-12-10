"""ADR-019: run one (cohort, perturbation, strength) cell over all seeds.

Usage: python scripts/run_qc_injection.py experiments/qc_injection_v1/config.yaml <task_index>
       python scripts/run_qc_injection.py experiments/qc_injection_v1/config.yaml --list
Writes tables/runs/<cohort>_<type>_<strength>.csv and tables/unperturbed_<cohort>.csv.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from sklearn.metrics import average_precision_score, roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from wwdl.qc_injection import as_frames, cell_table, inject  # noqa: E402
from wwdl.qc_injection_scores import score_panel  # noqa: E402

SCORES = ["wwdl_qc", "ridge_diag", "clr_pca_euclid", "depth_only", "zero_frac_only"]


def tasks(cfg):
    return [(c, k, float(v)) for c in cfg["cohorts"] for k, vals in cfg["strengths"].items() for v in vals]


def load_cohort(name, ccfg):
    """Cell counts, cell meta, taxa and Eukaryota mask for one cohort."""
    if name == "tx2024":
        from wwdl.tx_data import attach_plants, load_tx
        s, X, tax = load_tx(ROOT)
        s = attach_plants(s, ROOT)
        m = (s.campaign == ccfg["campaign"]).to_numpy()
        s, X = s[m].reset_index(drop=True), X[m]
        nw = s.date.dt.to_period("W-SUN").dt.start_time.groupby(s.plant).nunique()
        m = s.plant.isin(nw[nw >= ccfg["min_weeks"]].index).to_numpy()
        s, X = s[m].reset_index(drop=True), X[m]
        C, meta = cell_table(s, X, plant="plant", city="city", freq=ccfg["freq"])
    else:
        from wwdl.wwscan_data import load_wwscan
        s, X, tax = load_wwscan(ROOT)
        C, meta = cell_table(s, X, plant="plant", city="state", freq=ccfg["freq"])
    euk = (tax["domain"].astype(str) == "Eukaryota").to_numpy()
    return C, meta, tax.index.to_numpy().astype(str), euk


def metrics(sc: pd.DataFrame, y: np.ndarray, real_flag: np.ndarray, fpr: float):
    out = {}
    for s in SCORES:
        v = sc[s].to_numpy()
        thr = np.quantile(v[~y], 1 - fpr)
        keep = ~(real_flag & ~y)
        out |= {f"{s}_prauc": average_precision_score(y, v), f"{s}_auroc": roc_auc_score(y, v),
                f"{s}_recall_fpr": float((v[y] > thr).mean()),
                f"{s}_prauc_excl": average_precision_score(y[keep], v[keep])}
    fl = sc["flag"].to_numpy()
    out |= {"flag_precision": float(y[fl].mean()) if fl.any() else np.nan, "flag_recall": float(fl[y].mean()),
            "q2_med_log_par_perp": float(np.median(np.log(sc.d_par[y] + 1e-12) - np.log(sc.d_perp[y] + 1e-12)))}
    return out


def main():
    cfg = yaml.safe_load(Path(sys.argv[1]).read_text())
    out = ROOT / "experiments/qc_injection_v1/tables"
    if sys.argv[2] == "--list":
        for i, t in enumerate(tasks(cfg)):
            print(i, *t)
        return
    cohort, kind, strength = tasks(cfg)[int(sys.argv[2])]
    q = cfg["qc"]
    kw = dict(freq=cfg["cohorts"][cohort]["freq"], min_prevalence=q["min_prevalence"], folds=q["folds"],
              flag_quantile=q["flag_quantile"], seed=q["fold_seed"])
    C, meta, taxa, euk = load_cohort(cohort, cfg["cohorts"][cohort])
    base = score_panel(*as_frames(C, meta, taxa), **kw)
    if (kind, strength) == ("T1", float(cfg["strengths"]["T1"][0])):  # one writer per cohort
        base.to_csv(out / f"unperturbed_{cohort}.csv", index=False)
    pos = pd.Index(meta["sample"])
    real_flag_ids = set(base.loc[base.flag, "sample"])
    eligible = pos.get_indexer(base.loc[~base.flag, "sample"])
    rows = []
    for s in range(cfg["seeds"]):
        X, lab = inject(C, meta, eligible, kind, strength, euk, cfg["seed_base"] + s, cfg["inject_frac"])
        sc = score_panel(*as_frames(X, meta, taxa), **kw)
        y = lab[pos.get_indexer(sc["sample"])]
        rf = sc["sample"].isin(real_flag_ids).to_numpy()
        rows.append(dict(cohort=cohort, type=kind, strength=strength, seed=s, n_pos=int(y.sum()), n_scored=len(sc),
                         **metrics(sc, y, rf, cfg["fpr"])))
        print(cohort, kind, strength, s, f"wwdl {rows[-1]['wwdl_qc_prauc']:.3f} diag {rows[-1]['ridge_diag_prauc']:.3f}",
              flush=True)
    pd.DataFrame(rows).to_csv(out / f"runs/{cohort}_{kind}_{strength:g}.csv", index=False)


if __name__ == "__main__":
    main()
