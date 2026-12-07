"""ADR-018 runner: preregistered operational viral surveillance fidelity on WastewaterSCAN (C50, Task B).

Usage:
    python scripts/run_wwscan_decision.py experiments/wwscan_decision_v1/config.yaml
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from wwdl import decision_metrics as DM
from wwdl import sentinel_masks as S
from wwdl import sentinel_run as R
from wwdl.wwscan_data import build_wwscan_panel, load_wwscan

ROOT = Path(__file__).resolve().parents[1]


def choose_warm_end(obs: np.ndarray, warm_end: int, cal_end: int, min_weeks: int = 3) -> int:
    """Deterministic occupancy-only warm_end fallback per ADR-018 §2 (zero look at abundances)."""
    for w in range(warm_end, cal_end):
        if int(obs[:, :w].sum(axis=1).min()) >= min_weeks:
            return w
    raise ValueError(f"No warm_end in [{warm_end}, {cal_end}) achieves >= {min_weeks} observed slots per site")


def count_positive_sites(truth_z: np.ndarray, is_target: np.ndarray, cal_end: int, threshold: float) -> int:
    """Count distinct sites with at least one positive exceedance on hidden eval cells."""
    tz = truth_z[:, cal_end:]
    mask = np.isfinite(tz) & is_target[:, cal_end:, None]
    pos = (tz > threshold) & mask
    return int(pos.any(axis=(1, 2)).sum())


def evaluate_adr018_gates(
    met_r: dict[str, float],
    met_l: dict[str, float],
    ci: dict[str, float],
    n_pos_sites: int,
    gcfg: dict,
) -> pd.DataFrame:
    """Evaluate ADR-018 preregistered D1 (primary trend) and D2 (secondary surge AUROC with event guard)."""
    d_trend = float(met_r["trend_acc"] - met_l["trend_acc"])
    if int(met_r["n_trend"]) < int(gcfg["d1_min_eval"]):
        d1_status = "underpowered"
    elif d_trend > 0.0 and float(ci["d_trend_lo"]) > 0.0:
        d1_status = "pass"
    else:
        d1_status = "fail"

    n_eval = int(met_r["n_surge_eval"])
    n_pos = int(met_r["n_surge_pos"])
    n_neg = n_eval - n_pos
    d_auroc = float(met_r["surge_auroc"] - met_l["surge_auroc"])
    underpowered_d2 = (
        n_pos < int(gcfg["d2_min_pos"])
        or n_neg < int(gcfg["d2_min_neg"])
        or int(n_pos_sites) < int(gcfg["d2_min_pos_sites"])
        or not np.isfinite(d_auroc)
    )
    if underpowered_d2:
        d2_status = "underpowered_descriptive_only"
    elif d_auroc > 0.0 and float(ci["d_auroc_lo"]) > 0.0:
        d2_status = "pass"
    else:
        d2_status = "fail"

    return pd.DataFrame([
        dict(
            gate="D1", role="primary", metric="nowcast_only_trend_acc_diff",
            ridge_val=float(met_r["trend_acc"]), local_val=float(met_l["trend_acc"]),
            diff=d_trend, ci_lo=float(ci["d_trend_lo"]), ci_hi=float(ci["d_trend_hi"]),
            n_eval=int(met_r["n_trend"]), n_pos=np.nan, n_pos_sites=np.nan,
            status=d1_status, passed=(d1_status == "pass"),
        ),
        dict(
            gate="D2", role="secondary", metric="nowcast_only_surge_auroc_diff",
            ridge_val=float(met_r["surge_auroc"]), local_val=float(met_l["surge_auroc"]),
            diff=d_auroc, ci_lo=float(ci["d_auroc_lo"]), ci_hi=float(ci["d_auroc_hi"]),
            n_eval=n_eval, n_pos=n_pos, n_pos_sites=int(n_pos_sites),
            status=d2_status, passed=(d2_status == "pass"),
        ),
    ])


def main(cfg_path: str) -> None:
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    wcfg = yaml.safe_load((ROOT / cfg["wwscan_config"]).read_text())
    scfg = yaml.safe_load((ROOT / cfg["sentinel_config"]).read_text())
    out_dir = Path(cfg_path).parent
    tdir = out_dir / "tables"
    tdir.mkdir(parents=True, exist_ok=True)

    samples, counts, tax = load_wwscan(ROOT)
    panel, _, _, _ = build_wwscan_panel(
        samples, counts, tax.index.to_numpy(),
        min_train=int(wcfg["min_train"]), min_prevalence=float(wcfg["min_prevalence"]),
    )
    cal_end = int(cfg["cal_end"])
    warm_end = choose_warm_end(panel.obs, int(cfg["warm_end"]), cal_end, int(cfg["min_norm_weeks"]))
    sc, task = str(cfg["scenario"]), str(cfg["task"])
    n0 = int(scfg["sd_shrink_n0"])

    names = tax.loc[panel.genera, "genus"].astype(str).to_numpy()
    v_idx = np.flatnonzero(np.isin(names, wcfg["virus_genera"]))
    v_names = names[v_idx]

    _, _, z_true = R.normalise(panel.clr, panel.obs, cal_end, n0)
    masks = dict(groups=S.cadence_groups(panel.plants, panel.cities, S.CADENCE[sc]))
    model = R.fit(panel.clr, panel.obs, panel.cities, sc, task, warm_end, cal_end, masks, scfg["joint"], int(scfg["seed"]), n0)
    out = R.deploy(panel.clr, panel.obs, panel.cities, sc, task, cal_end, masks, model, n0)

    # Context: overall 1,745-genus C50 deployment MSE skill
    mse_r = float(np.mean((out["pred"]["ridge_combo"] - out["y"]) ** 2))
    mse_l = float(np.mean((out["pred"]["local_level"] - out["y"]) ** 2))
    skill = 1.0 - mse_r / mse_l
    pd.DataFrame([dict(
        n_sites=len(panel.plants), n_slots=len(panel.weeks), warm_end=warm_end, cal_end=cal_end,
        n_eval_slots=len(panel.weeks) - cal_end, n_genera=len(panel.genera), n_viruses=len(v_idx),
        n_hidden_cells=len(out["cells"]), mse_ridge=mse_r, mse_local=mse_l, c50_mse_skill=skill,
    )]).to_csv(tdir / "deploy_summary.csv", index=False)

    win = int(cfg["trend_window"])
    th_p, th_n = float(cfg["plant_surge_z"]), float(cfg["network_surge_z"])
    B, seed = int(cfg["bootstrap"]["draws"]), int(cfg["bootstrap"]["seed"])

    ops = {}
    for m in ("ridge_combo", "local_level", "carry"):
        truth_z, op_z, is_tgt = DM.build_operational_series(z_true, panel.obs, out["cells"], out["pred"][m], v_idx)
        ops[m] = op_z

    plant_rows, net_rows, virus_rows = [], [], []
    nowcast_mets, nowcast_ci = {}, None
    for view in ("nowcast_only", "all_eval"):
        ci = DM.plant_cluster_ci(truth_z, ops["ridge_combo"], ops["local_level"], is_tgt, cal_end,
                                 view=view, window=win, threshold=th_p, B=B, seed=seed)
        if view == "nowcast_only":
            nowcast_ci = ci
        for m in ("ridge_combo", "local_level", "carry"):
            met = DM.eval_plant_level(truth_z, ops[m], is_tgt, cal_end, view=view, window=win, threshold=th_p)
            if view == "nowcast_only":
                nowcast_mets[m] = met
            lag = DM.surge_onset_lags(truth_z, ops[m], cal_end, threshold=th_p) if view == "all_eval" else {}
            row = dict(dataset="wwscan_2026", scenario=sc, view=view, model=m, **met, **lag)
            if m == "ridge_combo":
                row |= ci
            plant_rows.append(row)

    for m in ("ridge_combo", "local_level", "carry"):
        net = DM.eval_network_level(truth_z, ops[m], cal_end, window=win, threshold=th_n)
        net_rows.append(dict(dataset="wwscan_2026", scenario=sc, model=m, **net))

    for vi, gname in enumerate(v_names):
        for view in ("nowcast_only", "all_eval"):
            for m in ("ridge_combo", "local_level"):
                met = DM.eval_plant_level(truth_z[:, :, vi : vi + 1], ops[m][:, :, vi : vi + 1], is_tgt, cal_end,
                                          view=view, window=win, threshold=th_p)
                virus_rows.append(dict(dataset="wwscan_2026", scenario=sc, view=view, model=m, genus=gname, **met))

    n_pos_sites = count_positive_sites(truth_z, is_tgt, cal_end, th_p)
    gates = evaluate_adr018_gates(nowcast_mets["ridge_combo"], nowcast_mets["local_level"], nowcast_ci, n_pos_sites, cfg["gates"])

    gates.to_csv(tdir / "gates.csv", index=False)
    pd.DataFrame(plant_rows).to_csv(tdir / "plant_decision_metrics.csv", index=False)
    pd.DataFrame(net_rows).to_csv(tdir / "network_decision_metrics.csv", index=False)
    pd.DataFrame(virus_rows).to_csv(tdir / "per_virus_decision_metrics.csv", index=False)

    print("=== ADR-018 Preregistered Gates (WWSCAN C50 nowcast_only) ===")
    print(gates.to_string(index=False))
    print(f"\nC50 overall 1,745-genus MSE skill: {skill:+.4f} (warm_end={warm_end}, hidden_cells={len(out['cells'])})")
    print("\n=== Plant-slot metrics (ridge_combo vs local_level) ===")
    pf = pd.DataFrame(plant_rows)
    print(pf[pf.model != "carry"][["view", "model", "n_trend", "trend_acc", "n_surge_pos", "surge_auroc", "surge_sens", "d_trend_lo", "d_auroc_lo"]].round(4).to_string(index=False))
    print("\n=== Network-mean metrics (descriptive reduced-budget fidelity) ===")
    nf = pd.DataFrame(net_rows)
    print(nf[nf.model != "carry"][["model", "trend_acc", "n_surge_pos", "surge_auroc", "surge_sens", "surge_f1"]].round(4).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1])
