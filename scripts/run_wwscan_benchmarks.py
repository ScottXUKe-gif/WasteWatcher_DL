"""ADR-017 Step 2: run the 4 core external validation benchmarks on WastewaterSCAN (PRJNA1438722).

Usage:
    python scripts/run_wwscan_benchmarks.py experiments/wwscan_val_v1/config.yaml
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_headroom_v3 import fold_task  # noqa: E402
from wwdl import cond_joint as CJ  # noqa: E402
from wwdl import qc_decomp as Q  # noqa: E402
from wwdl import synchrony as Y  # noqa: E402
from wwdl.impute_baselines import fit_ridge  # noqa: E402
from wwdl.impute_data import assign_folds, holdout_cells, make_fold, nowcast_ok  # noqa: E402
from wwdl.impute_run import _cell_set  # noqa: E402
from wwdl.single_site import (  # noqa: E402
    cluster_indices, cluster_reduction, default_config, forecast_benchmarks, forecast_ensemble,
    holm, prepare_series, run_backtest, run_pln_backtest,
)
from wwdl.synchrony_boot import bootstrap_borrowing_diffs  # noqa: E402
from wwdl.wwscan_data import build_wwscan_panel, load_wwscan, wwscan_site_series  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
COV = ["log10_depth", "zero_frac", "virus_share", "euk_share"]


def _bench1_single_site(samples, counts, genera, cfg, out: Path) -> pd.DataFrame:
    ss_cfg = default_config()
    fc, dc, ec = ss_cfg.forecast, ss_cfg.dataset, ss_cfg.evaluation
    series = wwscan_site_series(samples, counts, genera, min_dates=fc.first_outer_origin + 2)
    err, meta, tier_rows = [], [], []
    for s in series:
        d = prepare_series(s.counts, s.genera, dc, ec)
        bt_cl = run_backtest(d["z"], s.dates, lambda h, t: forecast_ensemble(h, t, fc).predictions | forecast_benchmarks(h, t, fc), fc.first_outer_origin)
        bt_pln, _ = run_pln_backtest(d["counts"], d["depth"], d["z"], s.dates, d["eps"], fc.first_outer_origin)
        bt = bt_cl.merge(bt_pln)
        meta.append(dict(series=s.name, plant=s.plant, state=s.city, dates=len(s.dates), targets=len(bt.origins), reference_units=d["z"].shape[1], pseudocount=d["eps"]))
        for m, p in bt.predictions.items():
            e = p - bt.observed
            err.append(dict(series=s.name, model=m, mse=float(np.mean(e ** 2)), mae=float(np.mean(np.abs(e)))))
            for lab in ec.abundance_tier_labels:
                sel = d["tiers"] == lab
                if sel.any():
                    tier_rows.append(dict(series=s.name, tier=lab, model=m, mse=float(np.mean(e[:, sel] ** 2))))
    per = pd.DataFrame(err)
    per.to_csv(out / "b1_per_series_errors.csv", index=False)
    pd.DataFrame(meta).to_csv(out / "b1_series.csv", index=False)
    mse, mae = (per.pivot(index="series", columns="model", values=v) for v in ("mse", "mae"))
    idx = cluster_indices(np.random.default_rng(cfg["seed"]), len(mse), cfg["bootstrap_draws"])
    rows = []
    for focal in ("PLN local level", "v1 (4-way)"):
        for comp in [m for m in mse.columns if m != focal]:
            r = cluster_reduction(mse[focal], mse[comp], idx)
            r_mae = cluster_reduction(mae[focal], mae[comp], idx)["reduction"]
            rows.append(dict(focal=focal, comparator=comp, **r, mae_reduction=r_mae))
    comp_df = pd.DataFrame(rows)
    for focal in ("PLN local level", "v1 (4-way)"):
        sel = (comp_df.focal == focal) & comp_df.comparator.isin(cfg["b1_primary"])
        comp_df.loc[sel, "p_holm"] = holm(comp_df.loc[sel, "p_one_sided"].to_numpy())
    comp_df.to_csv(out / "b1_single_site_comparisons.csv", index=False)
    tm = pd.DataFrame(tier_rows).groupby(["tier", "model"]).mse.mean().unstack()
    pd.DataFrame({c: 1.0 - tm["PLN local level"] / tm[c] for c in ["SES", "v1 (4-way)", "Projected Taxon AR", "Last value"]}).reindex(list(ec.abundance_tier_labels)).to_csv(out / "b1_tier_reduction_pln.csv")
    return comp_df


def _bench2_3_4_multisite(panel, raw, ids, panel_cols, tax, cfg, hcfg, out: Path) -> dict:
    cells = holdout_cells(panel.obs)
    fid = assign_folds(cells, cfg["folds"], cfg["fold_seed"])
    b_cells, se_ridge, se_ll, per_plant = [], [], [], []
    headroom_rows, qc_rows, qc_fits, W0 = [], [], [], None

    for k in range(cfg["folds"]):
        fold = make_fold(panel.clr, panel.obs, cells, fid, k)
        # Task B: point reconstruction + headroom ladder
        DB = fold_task(fold, panel.cities, "B")
        pseudo = holdout_cells(fold.visible)
        Xtr, _, ytr, _ = _cell_set(fold, panel.cities, pseudo, "B", loo=True)
        beta = fit_ridge(Xtr[np.isfinite(ytr)], ytr[np.isfinite(ytr)])
        test_b = DB["test"]
        Xte, ete, yte, _ = _cell_set(fold, panel.cities, test_b, "B")
        ok = np.isfinite(yte)
        pr_r, pr_l = Xte @ beta, ete["local_level"]
        b_cells.append(test_b)
        se_ridge.append(np.where(ok, (pr_r - np.nan_to_num(yte)) ** 2, 0.0))
        se_ll.append(np.where(ok, (pr_l - np.nan_to_num(yte)) ** 2, 0.0))
        for ci, (p, t) in enumerate(test_b):
            per_plant.append(dict(fold=k, p=int(p), plant=panel.plants[p], slot=int(t),
                                  mse_ridge=float(se_ridge[-1][ci].mean()), mse_ll=float(se_ll[-1][ci].mean())))

        MB = CJ.fit_models(DB["r_tr"], DB["F_tr"], hcfg, hcfg["seed"] + k)
        e_b = np.nan_to_num(DB["r_te"])
        for mname, pr in CJ.predictive(MB, DB["F_te"]).items():
            nll = CJ.nll(e_b, *pr) / e_b.shape[1]
            for ci, (p, t) in enumerate(test_b):
                headroom_rows.append(dict(fold=k, p=int(p), slot=int(t), model=mname, nll=float(nll[ci])))

        # Task A: orthogonal Mahalanobis QC decomposition
        DA = fold_task(fold, panel.cities, "A")
        MA = CJ.fit_models(DA["r_tr"], DA["F_tr"], hcfg, hcfg["seed"] + 100 + k)
        e_a = np.nan_to_num(DA["r_te"])
        W, d, nu = MA["W"], MA["d"], MA["nu"]
        f, par, perp, ep, eq = Q.decompose(e_a, W, d)
        W0 = W if W0 is None else W0
        sgn, cos = Q.align_signs(W, W0)
        thr = Q.flag_threshold(e_a.shape[1], nu, 0.99)
        qc_fits.append(dict(fold=k, K=MA["K"], alpha=MA["alpha"], nu=nu, e_par=ep, e_perp=eq, flag_thr=thr, cos_f1=float(cos[0])))
        q = par + perp
        for ci, (p, t) in enumerate(DA["test"]):
            qc_rows.append(dict(
                fold=k, p=int(p), t=int(t), plant=panel.plants[p], slot=str(panel.weeks[t].date()),
                samples=";".join(ids.get((int(p), int(t)), [])), q_per_genus=float(q[ci] / e_a.shape[1]),
                d_par=float(par[ci] / ep), d_perp=float(perp[ci] / eq), flag=bool(q[ci] / e_a.shape[1] > thr),
                f1=float(f[ci, 0] * sgn[0]),
            ))

    # B2 summaries: skill + per-plant wins + headroom ladder
    pp = pd.DataFrame(per_plant).groupby("plant", as_index=False)[["mse_ridge", "mse_ll"]].mean()
    pp["skill"] = 1.0 - pp.mse_ridge / pp.mse_ll
    pp.to_csv(out / "b2_per_plant_mse.csv", index=False)
    idx_p = cluster_indices(np.random.default_rng(cfg["seed"] + 1), len(pp), cfg["bootstrap_draws"])
    sk = cluster_reduction(pp.mse_ridge, pp.mse_ll, idx_p)
    hr = pd.DataFrame(headroom_rows).groupby("model", as_index=False)["nll"].mean()
    hr["gain_vs_indep"] = float(hr.loc[hr.model == "indep", "nll"].iloc[0]) - hr["nll"]
    hr.to_csv(out / "b2_headroom_ladder.csv", index=False)

    # B3: borrowing spectrum + 4 bootstraps (ADR-017a: single primary All virus test + secondary subgroups)
    all_c, all_r, all_l = np.concatenate(b_cells), np.concatenate(se_ridge), np.concatenate(se_ll)
    t_sub = tax.loc[panel.genera]
    groups = Y.taxon_group(t_sub, cfg["virus_genera"]).to_numpy()
    tiers = np.asarray(pd.qcut(np.nanmean(panel.clr, axis=(0, 1)), 5, labels=False), dtype=int)
    groups_pooled = np.where(t_sub.domain.astype(str).to_numpy() == "Viruses", "All virus", groups)
    b3_prim = bootstrap_borrowing_diffs(all_c, all_r, all_l, tiers, groups_pooled, ["All virus"], block=2, B=cfg["bootstrap_draws"], seed=cfg["seed"] + 2)
    b3_sec = bootstrap_borrowing_diffs(all_c, all_r, all_l, tiers, groups, cfg["compare_groups"], block=2, B=cfg["bootstrap_draws"], seed=cfg["seed"] + 20)
    b3 = pd.concat([b3_prim.assign(role="primary"), b3_sec.assign(role="secondary")], ignore_index=True)
    b3.to_csv(out / "b3_borrowing_boot.csv", index=False)
    b_obs = 1.0 - all_r.sum(0) / np.maximum(all_l.sum(0), 1e-30)
    pd.DataFrame(dict(taxon_id=panel.genera, genus=t_sub.genus.astype(str).to_numpy(), domain=t_sub.domain.astype(str).to_numpy(), group=groups, tier=tiers, b=b_obs)).to_csv(out / "b3_genus.csv", index=False)

    # B4: QC associations (plant-cluster bootstrap)
    qdf = pd.DataFrame(qc_rows)
    cv = Q.covariates(raw[qdf.p, qdf.t], panel_cols, tax.domain.to_numpy())
    qdf = pd.concat([qdf, cv, Q.centre_within(pd.concat([qdf[["plant"]], cv], axis=1), COV, "plant").add_prefix("c_")], axis=1)
    qdf.to_csv(out / "b4_qc_cells.csv", index=False)
    pd.DataFrame(qc_fits).to_csv(out / "b4_qc_fits.csv", index=False)
    assoc, plants_u = [], qdf.plant.unique()
    p_draws = np.random.default_rng(cfg["seed"] + 3).integers(0, len(plants_u), size=(500, len(plants_u)))
    by_p = {p: g for p, g in qdf.groupby("plant")}
    for col, use_abs in [("c_log10_depth", True), ("c_zero_frac", False), ("c_virus_share", True), ("c_euk_share", True)]:
        for sc in ("d_par", "d_perp"):
            xfull = np.abs(qdf[col]) if use_abs else qdf[col]
            rho = float(spearmanr(qdf[sc], xfull).statistic)
            bs = [spearmanr(pd.concat([by_p[plants_u[j]][sc] for j in dr]),
                            (lambda s: np.abs(s) if use_abs else s)(pd.concat([by_p[plants_u[j]][col] for j in dr]))).statistic for dr in p_draws]
            lo, hi = np.nanquantile(bs, [0.025, 0.975])
            assoc.append(dict(covariate=f"|{col[2:]}|" if use_abs else col[2:], score=sc, rho=rho, lo=float(lo), hi=float(hi)))
    adf = pd.DataFrame(assoc)
    adf.to_csv(out / "b4_qc_assoc.csv", index=False)

    # Preregistered Gates B2 and single primary B3 (ADR-017a; B4 is descriptive, not gated)
    t_lr_gain = float(hr.loc[hr.model == "t_lr", "gain_vs_indep"].iloc[0])
    cond_gain = float(hr.loc[hr.model == "t_lr", "nll"].iloc[0] - hr.loc[hr.model.isin(["t_lr_cmean", "t_lr_cscale"]), "nll"].min())
    b3_prim_pl = b3[(b3.role == "primary") & (b3.scheme == "plant") & (b3.group == "All virus")].iloc[0]
    gates = pd.DataFrame([
        dict(gate="B2a_ridge_skill_gt_0.03", value=sk["reduction"], ci_low=sk["ci_low"], sites_won=sk["clusters_won"], passed=bool(sk["reduction"] > 0.03 and sk["ci_low"] > 0 and sk["clusters_won"] >= 11)),
        dict(gate="B2b_t_lr_gain_gt_0.05", value=t_lr_gain, ci_low=np.nan, sites_won=np.nan, passed=bool(t_lr_gain > 0.05)),
        dict(gate="B2c_cond_gain_lt_0.01", value=cond_gain, ci_low=np.nan, sites_won=np.nan, passed=bool(cond_gain < 0.01)),
        dict(gate="B3_all_virus_plant_ci_gt_0", value=float(b3_prim_pl["diff_vs_bacteria"]), ci_low=float(b3_prim_pl["lo"]), sites_won=np.nan, passed=bool(b3_prim_pl["lo"] > 0)),
    ])
    gates.to_csv(out / "gates.csv", index=False)
    return dict(skill=sk, headroom=hr, b3=b3, assoc=adf, flags=int(qdf["flag"].sum()), gates=gates)


def main(cfg_path: str) -> None:
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    hcfg = yaml.safe_load((ROOT / cfg["headroom_config"]).read_text())
    out = Path(cfg_path).parent / "tables"
    out.mkdir(parents=True, exist_ok=True)
    samples, counts, tax = load_wwscan(ROOT, rebuild=True)
    panel, raw, ids, panel_cols = build_wwscan_panel(samples, counts, tax.index.to_numpy(), min_train=cfg["min_train"], min_prevalence=cfg["min_prevalence"])
    pd.DataFrame([dict(sites=len(panel.plants), states=len(np.unique(panel.cities)), slots=len(panel.weeks),
                       obs_cells=int(panel.obs.sum()), total_cells=int(panel.obs.size), panel_genera=len(panel.genera),
                       total_samples=len(samples), all_genera=counts.shape[1])]).to_csv(out / "panel_facts.csv", index=False)
    b1 = _bench1_single_site(samples, counts, tax.index.to_numpy(), cfg, out)
    res = _bench2_3_4_multisite(panel, raw, ids, panel_cols, tax, cfg, hcfg, out)
    print("=== Panel ===", len(panel.plants), "sites x", len(panel.weeks), "slots,", len(panel.genera), "genera")
    print(b1[(b1.focal == "PLN local level") & (b1.comparator.isin(["SES", "v1 (4-way)", "Projected Taxon AR", "Last value"]))][["comparator", "reduction", "ci_low", "ci_high", "clusters_won", "mae_reduction"]].round(4).to_string(index=False))
    print(res["gates"].round(4).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1])
