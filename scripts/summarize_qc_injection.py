"""ADR-019: gates (Q1), detection-limit curves, Q2 sanity, sensitivity and consistency tables.

Usage: python scripts/summarize_qc_injection.py experiments/qc_injection_v1/config.yaml
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import spearmanr, wilcoxon

ROOT = Path(__file__).resolve().parents[1]
SCORES = ["wwdl_qc", "ridge_diag", "clr_pca_euclid", "depth_only", "zero_frac_only"]


def vs(d: pd.DataFrame, other: str, suffix: str = "prauc"):
    delta = d[f"wwdl_qc_{suffix}"] - d[f"{other}_{suffix}"]
    return float(delta.mean()), int((delta > 0).sum())


def main():
    cfg = yaml.safe_load(Path(sys.argv[1]).read_text())
    tab = ROOT / "experiments/qc_injection_v1/tables"
    runs = pd.concat([pd.read_csv(f) for f in sorted((tab / "runs").glob("*.csv"))], ignore_index=True)
    runs.to_csv(tab / "per_seed.csv", index=False)

    g, rows = cfg["gates"], []
    for cohort, kind, st in g["cells"]:
        d = runs[(runs.cohort == cohort) & (runs.type == kind) & np.isclose(runs.strength, st)]
        assert len(d) == cfg["seeds"], (cohort, kind, st, len(d))
        conds = [("ridge_diag", g["vs_ridge_diag"])] + [(s, g["vs_naive"]) for s in g["vs_naive"]["scores"]]
        res = []
        for other, rule in conds:
            m, w = vs(d, other)
            ok = m > rule["min_mean_delta"] and w >= rule["min_wins"]
            res.append(ok)
            rows.append(dict(gate=f"Q1 {cohort} {kind} {st:g}", vs=other, mean_delta_prauc=m, wins=w,
                             n_seeds=len(d), passed=ok))
        rows.append(dict(gate=f"Q1 {cohort} {kind} {st:g}", vs="ALL", passed=all(res)))
    pd.DataFrame(rows).to_csv(tab / "gates.csv", index=False)

    agg = runs.groupby(["cohort", "type", "strength"])
    curves = []
    for (c, k, st), d in agg:
        for s in SCORES:
            curves.append(dict(cohort=c, type=k, strength=st, score=s, prauc_mean=d[f"{s}_prauc"].mean(),
                               prauc_sd=d[f"{s}_prauc"].std(), auroc_mean=d[f"{s}_auroc"].mean(),
                               recall_fpr5_mean=d[f"{s}_recall_fpr"].mean(),
                               prauc_excl_mean=d[f"{s}_prauc_excl"].mean(), base_rate=(d.n_pos / d.n_scored).mean()))
    curves = pd.DataFrame(curves)
    curves.to_csv(tab / "curves.csv", index=False)
    flagrows = agg[["flag_precision", "flag_recall"]].mean().reset_index()
    flagrows.to_csv(tab / "flag_threshold.csv", index=False)

    sens = []
    for (c, k, st), d in agg:
        for other in SCORES[1:]:
            m, w = vs(d, other)
            me, we = vs(d, other, "prauc_excl")
            sens.append(dict(cohort=c, type=k, strength=st, vs=other, mean_delta=m, wins=w,
                             mean_delta_excl=me, wins_excl=we))
    pd.DataFrame(sens).to_csv(tab / "sensitivity.csv", index=False)

    q2 = []
    for c in cfg["cohorts"]:
        a = runs[(runs.cohort == c) & (runs.type == "T1") & np.isclose(runs.strength, cfg["q2"]["t1"])]
        b = runs[(runs.cohort == c) & (runs.type == "T3") & np.isclose(runs.strength, cfg["q2"]["t3"])]
        a, b = a.sort_values("seed").q2_med_log_par_perp.to_numpy(), b.sort_values("seed").q2_med_log_par_perp.to_numpy()
        w = int((a > b).sum())
        q2.append(dict(cohort=c, t1_median=float(np.median(a)), t3_median=float(np.median(b)), wins=w,
                       wilcoxon_p=float(wilcoxon(a, b).pvalue), expected_met=w >= cfg["q2"]["min_wins"]))
    pd.DataFrame(q2).to_csv(tab / "q2_sanity.csv", index=False)

    cons = []
    tx = pd.read_csv(tab / "unperturbed_tx2024.csv")
    ref = pd.read_csv(ROOT / "experiments/qc_decomp_v1/real/tables/cells_2024.csv")
    ref["sample"] = ref.plant + "|" + pd.to_datetime(ref.week).dt.strftime("%Y-%m-%d")
    ww = pd.read_csv(tab / "unperturbed_wwscan.csv")
    refw = pd.read_csv(ROOT / "experiments/wwscan_val_v1/tables/b4_qc_cells.csv")
    refw["sample"] = refw.plant + "|" + pd.to_datetime(refw.slot).dt.strftime("%Y-%m-%d")
    for name, a, b in [("tx2024 vs qc_decomp_v1", tx, ref), ("wwscan vs B4", ww, refw)]:
        j = a.merge(b[["sample", "q_per_genus", "flag"]], on="sample", suffixes=("", "_ref"))
        cons.append(dict(comparison=name, n_tool=len(a), n_ref=len(b), n_matched=len(j),
                         spearman_q=float(spearmanr(j.wwdl_qc, j.q_per_genus).statistic),
                         flags_tool=int(a.flag.sum()), flags_ref=int(b.flag.sum()),
                         flags_both=int((j.flag & j.flag_ref).sum())))
    pd.DataFrame(cons).to_csv(tab / "consistency.csv", index=False)
    print(pd.DataFrame(rows).round(4).to_string(index=False))
    print(pd.DataFrame(q2).round(4).to_string(index=False))
    print(pd.DataFrame(cons).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
