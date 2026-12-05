"""Stage 12: external validation of the frozen v1 on Texas plants (outputs/external_validation_tx/).

Texas Bracken genus counts (configs/texas.yaml) -> one series per plant and campaign -> the frozen dataset
recipe (configs/default.yaml `dataset`) per series -> rolling one-step backtests of v1, its comparators and the
PLN count model exactly as in stages 02-03 -> per-series losses, cluster-bootstrap comparisons vs v1 (Holm over
the preregistered family), abundance tiers. Preregistration: WasteWatcher_DL ADR-005.
Writes series/<name>.npz, genera.csv (taxon ID -> genus), series.csv, per_series_errors.csv,
v1_vs_comparators.csv, tier_reduction.csv, decision.json.
"""

import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from microbe_quant.cli import parse
from microbe_quant.config import PROJECT_ROOT
from microbe_quant.data.dataset import calibration_pseudocount, clr_transform, reference_mask
from microbe_quant.data.texas import attach_plants, long_to_wide, plant_series
from microbe_quant.evaluation.inference import holm
from microbe_quant.evaluation.metrics import cluster_indices, cluster_reduction
from microbe_quant.evaluation.rolling import run_backtest
from microbe_quant.evaluation.strata import abundance_tiers
from microbe_quant.models.benchmarks import forecast_benchmarks
from microbe_quant.models.count_state_space import LocalLevelPLN
from microbe_quant.models.ensemble import forecast_next

log = logging.getLogger("external_validation_tx")
FOCAL = "v1 (4-way)"


def prepare(s, dc, ec) -> dict:
    """Frozen dataset recipe for one series -> reference counts, depth, CLR z, pseudocount, tiers."""
    c = s.counts.T
    ref = reference_mask(c, dc.calibration_samples, dc.min_initial_prevalence)
    eps = calibration_pseudocount(c, ref, dc.calibration_samples, dc.pseudocount_quantile, dc.pseudocount_factor)
    depth = c.sum(axis=0)
    rc = c[ref].T
    rel = (rc[:dc.calibration_samples] / depth[:dc.calibration_samples, None]).mean(axis=0)
    tiers = abundance_tiers(pd.Series(rel), ec.abundance_tiers, ec.abundance_tier_labels)
    tiers = tiers.astype(str).to_numpy()
    return dict(counts=rc, depth=depth, eps=eps, z=clr_transform(rc, depth, eps), genera=s.genera[ref],
                tiers=tiers)


def backtest(s, d, fc) -> tuple[np.ndarray, np.ndarray, dict]:
    """Stages 02 + 03 for one series: origins, observed targets, predictions per model (incl. PLN)."""
    def forecast(h, t):
        return forecast_next(h, t, fc).predictions | forecast_benchmarks(h, t, fc)

    bt = run_backtest(d["z"], s.dates, forecast, fc.first_outer_origin)
    gaps = np.diff(s.dates.values).astype("timedelta64[D]").astype(float) / 7.0
    pln = LocalLevelPLN(eps=d["eps"])
    preds = dict(bt.predictions)
    preds["PLN local level"] = np.stack([
        pln.forecast(d["counts"][:t + 1], d["depth"][:t + 1], gaps[:t], gaps[t])[0] for t in bt.origins])
    return bt.origins, bt.observed, preds


def compare(mse: pd.DataFrame, mae: pd.DataFrame, camp: pd.Series, inf: dict) -> pd.DataFrame:
    rows = []
    scopes = [("all series", np.ones(len(mse), bool)), ("2022-23", (camp == "2022-23").to_numpy()),
              ("2024", (camp == "2024").to_numpy())]
    for k, (scope, sel) in enumerate(scopes):
        idx = cluster_indices(np.random.default_rng(inf["seed"] + k), int(sel.sum()), inf["draws"])
        for comp in [m for m in mse.columns if m != FOCAL]:
            r = cluster_reduction(mse[FOCAL][sel], mse[comp][sel], idx)
            r_mae = cluster_reduction(mae[FOCAL][sel], mae[comp][sel], idx)["reduction"]
            rows.append(dict(comparator=comp, scope=scope, **r, mae_reduction=r_mae,
                             primary=comp in inf["primary"]))
    res = pd.DataFrame(rows)
    fam = (res.scope == "all series") & res.primary
    res.loc[fam, "p_holm"] = holm(res.loc[fam, "p_one_sided"].to_numpy())
    return res


def main() -> None:
    ns, cfg = parse(__doc__, [(("--texas",), dict(default=str(PROJECT_ROOT / "configs/texas.yaml")))])
    tx = yaml.safe_load(Path(ns.texas).read_text())
    fc, dc, ec, inf = cfg.forecast, cfg.dataset, cfg.evaluation, tx["inference"]
    out = cfg.paths.outputs / "external_validation_tx"
    (out / "series").mkdir(parents=True, exist_ok=True)
    cols = ["OTU", "Sample", "Abundance", "Collection_Date", "geo_loc_name", "genus"]
    long = pd.read_csv(tx["paths"]["counts_csv"], usecols=cols, escapechar="\\", dtype={"OTU": str, "Sample": str})
    samples, counts, genera = long_to_wide(long)
    long.drop_duplicates("OTU").set_index("OTU").genus.rename_axis("taxon_id").to_csv(out / "genera.csv")
    runs = pd.read_csv(tx["paths"]["run_metadata"], sep="\t", dtype=str)
    samples = attach_plants(samples, runs, tx["series"]["campaign_split"])
    series = plant_series(samples, counts, genera, fc.first_outer_origin + 2)
    log.info("%d series, %d samples, %d genera", len(series), len(samples), len(genera))

    err, meta, tier_rows = [], [], []
    for s in series:
        d = prepare(s, dc, ec)
        origins, obs, preds = backtest(s, d, fc)
        np.savez_compressed(out / "series" / f"{s.name.replace(' ', '_')}.npz", z=d["z"],
                            genera=d["genera"].astype("U16"), dates=s.dates.values.astype("datetime64[D]"),
                            tiers=d["tiers"], origins=origins, observed=obs, model_order=np.array(list(preds)),
                            predictions=np.stack(list(preds.values())))
        meta.append(dict(series=s.name, plant=s.plant, campaign=s.campaign, city=s.city, dates=len(s.dates),
                         targets=len(origins), reference_units=d["z"].shape[1], pseudocount=d["eps"]))
        for m, p in preds.items():
            e = p - obs
            err.append(dict(series=s.name, campaign=s.campaign, model=m, mse=float(np.mean(e ** 2)),
                            mae=float(np.mean(np.abs(e)))))
            for lab in ec.abundance_tier_labels:
                sel = d["tiers"] == lab
                if sel.any():
                    tier_rows.append(dict(series=s.name, tier=lab, model=m, mse=float(np.mean(e[:, sel] ** 2))))
        log.info("%s: %d targets, %d units", s.name, len(origins), d["z"].shape[1])

    per = pd.DataFrame(err)
    per.to_csv(out / "per_series_errors.csv", index=False)
    pd.DataFrame(meta).to_csv(out / "series.csv", index=False)
    mse, mae = (per.pivot(index="series", columns="model", values=v) for v in ("mse", "mae"))
    camp = per.drop_duplicates("series").set_index("series").campaign.reindex(mse.index)
    res = compare(mse, mae, camp, inf)
    res.to_csv(out / "v1_vs_comparators.csv", index=False)
    tm = pd.DataFrame(tier_rows).groupby(["tier", "model"]).mse.mean().unstack()
    pd.DataFrame({c: 1 - tm[FOCAL] / tm[c] for c in inf["primary"]}).reindex(list(ec.abundance_tier_labels)) \
        .to_csv(out / "tier_reduction.csv")
    req = res[(res.scope == "all series") & res.comparator.isin(inf["required"])]
    validated = bool(((req.reduction > 0) & (req.p_holm < inf["alpha"])).all())
    (out / "decision.json").write_text(json.dumps({"validated": validated, "required": inf["required"],
                                                   "alpha": inf["alpha"], "series": len(series),
                                                   "targets": int(sum(m["targets"] for m in meta))}, indent=1))
    log.info("v1 externally validated: %s", validated)


if __name__ == "__main__":
    main()
