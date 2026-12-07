"""Native single-site forecasting runner for wwdl (New Haven and Texas panels).

Usage:
    python scripts/run_single_site.py --config experiments/single_site_v1/config.yaml [--only nh|tx|all]

Writes committed tables to <out_dir>/tables/{new_haven,texas}/ and gitignored
predictions to <out_dir>/predictions/{new_haven,texas}/.
"""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from wwdl.single_site import (
    SingleSiteConfig, abundance_tiers, build_site_series, cluster_indices, cluster_reduction,
    forecast_benchmarks, forecast_ensemble, holm, load_config, paired_comparison, prepare_series,
    read_h5ad_counts, run_backtest, run_pln_backtest, score_table, standard_subsets, tx_plant_series,
)
from wwdl.tx_data import attach_plants, load_tx

log = logging.getLogger("run_single_site")
ROOT = Path(__file__).resolve().parents[1]
FOCAL = "v1 (4-way)"


def _resolve(p: str) -> Path:
    path = Path(p)
    return path if path.is_absolute() else ROOT / path


def run_new_haven(raw_cfg: dict, cfg: SingleSiteConfig, out_dir: Path) -> None:
    """Build New Haven series, run classical + LocalLevelPLN backtests, and write tables."""
    nh_cfg = raw_cfg["new_haven"]
    raw = read_h5ad_counts(_resolve(nh_cfg["raw_h5ad"]))
    series = build_site_series(raw, cfg.dataset)
    pred_dir = out_dir / "predictions" / "new_haven"
    series.save(pred_dir / "dataset")
    summary = {
        "raw_taxa_deduplicated": int(raw.counts.shape[0]),
        "samples_total": int(raw.counts.shape[1]),
        "site_samples": len(series.dates),
        "reference_units": int(series.z.shape[1]),
        "pseudocount": series.pseudocount,
        "first_date": str(series.dates[0].date()),
        "last_date": str(series.dates[-1].date()),
        "zero_fraction": float((series.counts == 0).mean()),
        "rank_counts": series.taxa["deepest_rank"].value_counts().to_dict(),
    }
    (pred_dir / "dataset" / "summary.json").write_text(json.dumps(summary, indent=2))

    def forecast(history, days):
        return forecast_ensemble(history, days, cfg.forecast).predictions | forecast_benchmarks(
            history, days, cfg.forecast
        )

    bt_cl = run_backtest(series.z, series.dates, forecast, cfg.forecast.first_outer_origin)
    bt_cl.save(pred_dir / "classical.npz")
    bt_pln, pln_params = run_pln_backtest(
        series.counts, series.depth, series.z, series.dates, series.pseudocount, cfg.forecast.first_outer_origin
    )
    bt_pln.save(pred_dir / "count_model.npz")
    (pred_dir / "count_model_params.json").write_text(json.dumps(pln_params, indent=1))

    bt = bt_cl.merge(bt_pln)
    ev = cfg.evaluation
    tiers = abundance_tiers(series.taxa["initial_rel_abundance"], ev.abundance_tiers, ev.abundance_tier_labels)
    subsets = standard_subsets(series.taxa, tiers)
    comparators = [m for m in bt.models if m != FOCAL]
    scores, pairs = [], []
    for name, mask in subsets.items():
        modes = (False,) if name.startswith("Tier") or name == "All units" else (False, True)
        for recenter in modes:
            tag = {"subset": name, "centering": "subset CLR" if recenter else "full reference", "n_units": int(mask.sum())}
            scores.append(score_table(bt, mask, recenter).reset_index().assign(**tag))
            pairs.append(
                paired_comparison(
                    bt, FOCAL, comparators, mask=mask, recenter=recenter,
                    block=ev.bootstrap_block, draws=ev.bootstrap_draws, seed=ev.seed,
                ).reset_index().assign(**tag)
            )
    tab_dir = out_dir / "tables" / "new_haven"
    tab_dir.mkdir(parents=True, exist_ok=True)
    pd.concat(scores).to_csv(tab_dir / "scores.csv", index=False)
    pd.concat(pairs).to_csv(tab_dir / "paired_vs_v1.csv", index=False)
    tiers.rename("tier").to_frame().to_csv(tab_dir / "unit_tiers.csv")
    log.info("New Haven done: %d units, %d targets, %d models", series.z.shape[1], len(bt.origins), len(bt.models))


def _compare_panel(mse: pd.DataFrame, mae: pd.DataFrame, camp: pd.Series, inf: dict) -> pd.DataFrame:
    rows = []
    scopes = [
        ("all series", np.ones(len(mse), bool)),
        ("2022-23", (camp == "2022-23").to_numpy()),
        ("2024", (camp == "2024").to_numpy()),
    ]
    for k, (scope, sel) in enumerate(scopes):
        idx = cluster_indices(np.random.default_rng(inf["seed"] + k), int(sel.sum()), inf["draws"])
        for comp in [m for m in mse.columns if m != FOCAL]:
            r = cluster_reduction(mse[FOCAL][sel], mse[comp][sel], idx)
            r_mae = cluster_reduction(mae[FOCAL][sel], mae[comp][sel], idx)["reduction"]
            rows.append(dict(comparator=comp, scope=scope, **r, mae_reduction=r_mae, primary=comp in inf["primary"]))
    res = pd.DataFrame(rows)
    fam = (res.scope == "all series") & res.primary
    res.loc[fam, "p_holm"] = holm(res.loc[fam, "p_one_sided"].to_numpy())
    return res


def run_texas(raw_cfg: dict, cfg: SingleSiteConfig, out_dir: Path) -> None:
    """Run native single-site benchmarks across all Texas plant series."""
    tx_cfg = raw_cfg["texas"]
    fc, dc, ec, inf = cfg.forecast, cfg.dataset, cfg.evaluation, tx_cfg["inference"]
    samples, counts, taxonomy = load_tx(ROOT)
    samples = attach_plants(samples, ROOT)
    genera = taxonomy.index.to_numpy(str)
    series = tx_plant_series(samples, counts, genera, min_dates=fc.first_outer_origin + 2)
    log.info("Texas: %d series, %d samples, %d genera", len(series), len(samples), len(genera))

    pred_dir = out_dir / "predictions" / "texas" / "series"
    pred_dir.mkdir(parents=True, exist_ok=True)
    err, meta, tier_rows = [], [], []
    for s in series:
        d = prepare_series(s.counts, s.genera, dc, ec)

        def forecast(h, t):
            return forecast_ensemble(h, t, fc).predictions | forecast_benchmarks(h, t, fc)

        bt_cl = run_backtest(d["z"], s.dates, forecast, fc.first_outer_origin)
        bt_pln, _ = run_pln_backtest(d["counts"], d["depth"], d["z"], s.dates, d["eps"], fc.first_outer_origin)
        bt = bt_cl.merge(bt_pln)
        np.savez_compressed(
            pred_dir / f"{s.name.replace(' ', '_')}.npz",
            z=d["z"], genera=d["genera"].astype("U16"), dates=s.dates.values.astype("datetime64[D]"),
            tiers=d["tiers"], origins=bt.origins, observed=bt.observed,
            model_order=np.array(bt.models), predictions=np.stack([bt.predictions[m] for m in bt.models]),
        )
        meta.append(dict(
            series=s.name, plant=s.plant, campaign=s.campaign, city=s.city,
            dates=len(s.dates), targets=len(bt.origins), reference_units=d["z"].shape[1], pseudocount=d["eps"],
        ))
        for m, p in bt.predictions.items():
            e = p - bt.observed
            err.append(dict(series=s.name, campaign=s.campaign, model=m, mse=float(np.mean(e ** 2)), mae=float(np.mean(np.abs(e)))))
            for lab in ec.abundance_tier_labels:
                sel = d["tiers"] == lab
                if sel.any():
                    tier_rows.append(dict(series=s.name, tier=lab, model=m, mse=float(np.mean(e[:, sel] ** 2))))

    tab_dir = out_dir / "tables" / "texas"
    tab_dir.mkdir(parents=True, exist_ok=True)
    per = pd.DataFrame(err)
    per.to_csv(tab_dir / "per_series_errors.csv", index=False)
    pd.DataFrame(meta).to_csv(tab_dir / "series.csv", index=False)
    mse, mae = (per.pivot(index="series", columns="model", values=v) for v in ("mse", "mae"))
    camp = per.drop_duplicates("series").set_index("series").campaign.reindex(mse.index)
    res = _compare_panel(mse, mae, camp, inf)
    res.to_csv(tab_dir / "v1_vs_comparators.csv", index=False)
    tm = pd.DataFrame(tier_rows).groupby(["tier", "model"]).mse.mean().unstack()
    pd.DataFrame({c: 1.0 - tm[FOCAL] / tm[c] for c in inf["primary"]}).reindex(list(ec.abundance_tier_labels)).to_csv(
        tab_dir / "tier_reduction.csv"
    )
    req = res[(res.scope == "all series") & res.comparator.isin(inf["required"])]
    validated = bool(((req.reduction > 0) & (req.p_holm < inf["alpha"])).all())
    (tab_dir / "decision.json").write_text(
        json.dumps({"validated": validated, "required": inf["required"], "alpha": inf["alpha"],
                    "series": len(series), "targets": int(sum(m["targets"] for m in meta))}, indent=1)
    )
    log.info("Texas done: validated=%s (%d series, %d targets)", validated, len(series), sum(m["targets"] for m in meta))


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(message)s")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default="experiments/single_site_v1/config.yaml")
    ap.add_argument("--only", choices=("all", "nh", "tx"), default="all")
    args = ap.parse_args()
    cfg_path = _resolve(args.config)
    raw_cfg = yaml.safe_load(cfg_path.read_text())
    cfg = load_config(cfg_path)
    out_dir = _resolve(raw_cfg.get("output_dir", str(cfg_path.parent)))
    if args.only in ("all", "nh"):
        run_new_haven(raw_cfg, cfg, out_dir)
    if args.only in ("all", "tx"):
        run_texas(raw_cfg, cfg, out_dir)


if __name__ == "__main__":
    main()
