"""Command-line interface for WasteWatcher (wwdl): sample QC decomposition and single-site forecasting.

Usage:
    wwdl qc --counts counts.csv --meta meta.csv --out qc_out/
    wwdl forecast --counts site_counts.csv --out fc_out/ [--model pln|v1|ses]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .qc_tool import plot_qc_summary, run_panel_qc
from .single_site import (
    LocalLevelPLN,
    calibration_pseudocount,
    clr_transform,
    default_config,
    forecast_benchmarks,
    forecast_ensemble,
    reference_mask,
)


def _cmd_qc(args: argparse.Namespace) -> None:
    counts = pd.read_csv(args.counts, index_col=0)
    meta = pd.read_csv(args.meta)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    scores, flags = run_panel_qc(
        counts, meta, freq=args.freq, min_prevalence=args.min_prevalence,
        folds=args.folds, flag_quantile=args.quantile, seed=args.seed,
    )
    scores.to_csv(out / "qc_scores.csv", index=False)
    flags.to_csv(out / "qc_flags.csv", index=False)
    if not args.no_plot:
        plot_qc_summary(scores, out / "qc_summary.png")
    print(f"wwdl qc complete: {len(scores)} site-slots scored, {len(flags)} flagged -> {out}")


def _cmd_forecast(args: argparse.Namespace) -> None:
    df = pd.read_csv(args.counts, index_col=0)
    dates = pd.DatetimeIndex(pd.to_datetime(df.index))
    order = np.argsort(dates.values, kind="stable")
    dates = dates[order]
    counts = df.to_numpy(dtype=float)[order]
    taxa = df.columns.to_numpy(dtype=str)
    zero = counts.sum(axis=1) <= 0
    if zero.any():
        bad = ", ".join(str(d.date()) for d in dates[zero])
        raise ValueError(f"Samples with zero total counts cannot be forecast; drop them first: {bad}")

    n_cal = min(args.calibration_samples, len(dates))
    ref = reference_mask(counts.T, n_cal, args.min_prevalence)
    eps = calibration_pseudocount(counts.T, ref, n_cal, 0.01, 0.1)
    depth = counts.sum(axis=1)
    rc = counts[:, ref]
    z = clr_transform(rc, depth, eps)
    taxa_ref = taxa[ref]

    days = (dates.values - dates.values[0]).astype("timedelta64[D]").astype(float)
    gaps_wk = np.diff(days) / 7.0

    if args.model == "pln":
        horizon_days = 7.0 if args.horizon_days is None else float(args.horizon_days)
        if horizon_days <= 0:
            raise ValueError("--horizon-days must be positive")
        model = LocalLevelPLN(eps=eps)
        pred, fitted = model.forecast(rc, depth, gaps_wk, horizon_days / 7.0)
        horizon_meta = {"horizon_days": horizon_days}
    else:
        if args.horizon_days is not None:
            raise ValueError(
                f"--horizon-days is only supported for --model pln; --model {args.model} always forecasts the next observation step."
            )
        fc = default_config().forecast
        preds = forecast_ensemble(z, days, fc).predictions | forecast_benchmarks(z, days, fc)
        key = "v1 (4-way)" if args.model == "v1" else "SES"
        pred, fitted = preds[key], {"model_key": key}
        horizon_meta = {"horizon_step": "next_observation"}

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    res = pd.DataFrame({
        "taxon": taxa_ref,
        "clr_forecast": pred,
        "last_observed_clr": z[-1],
        "delta_clr": pred - z[-1],
    }).sort_values("delta_clr", ascending=False)
    res.to_csv(out / "next_step_forecast.csv", index=False)
    meta = dict(
        model=args.model, n_dates=int(len(dates)), last_date=str(dates[-1].date()),
        n_taxa=int(len(taxa_ref)), pseudocount=float(eps), **horizon_meta, **fitted,
    )
    (out / "fit_params.json").write_text(json.dumps(meta, indent=2))
    print(f"wwdl forecast ({args.model}) complete: {len(taxa_ref)} taxa -> {out}")


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="wwdl", description="WasteWatcher wastewater metagenome QC & forecasting CLI.")
    sub = ap.add_subparsers(dest="command", required=True)

    p_qc = sub.add_parser("qc", help="Run orthogonal Mahalanobis sample QC on a multi-site count table.")
    p_qc.add_argument("--counts", required=True, help="CSV (rows=sample IDs, cols=taxa raw counts).")
    p_qc.add_argument("--meta", required=True, help="CSV with columns: sample, plant, date[, city].")
    p_qc.add_argument("--out", required=True, help="Output directory for qc_scores.csv, qc_flags.csv, qc_summary.png.")
    p_qc.add_argument("--freq", choices=("W", "halfwk"), default="W", help="Time-slot aggregation (default: W).")
    p_qc.add_argument("--min-prevalence", type=float, default=0.5)
    p_qc.add_argument("--folds", type=int, default=5)
    p_qc.add_argument("--quantile", type=float, default=0.99)
    p_qc.add_argument("--seed", type=int, default=0)
    p_qc.add_argument("--no-plot", action="store_true")
    p_qc.set_defaults(func=_cmd_qc)

    p_fc = sub.add_parser("forecast", help="Run single-site one-step CLR forecasting (LocalLevelPLN / v1 / SES).")
    p_fc.add_argument("--counts", required=True, help="CSV (rows=ISO dates, cols=taxa raw counts).")
    p_fc.add_argument("--out", required=True, help="Output directory for next_step_forecast.csv and fit_params.json.")
    p_fc.add_argument("--model", choices=("pln", "v1", "ses"), default="pln")
    p_fc.add_argument("--horizon-days", type=float, default=None,
                      help="Forecast gap in days (supported for --model pln only; default 7.0).")
    p_fc.add_argument("--calibration-samples", type=int, default=12)
    p_fc.add_argument("--min-prevalence", type=float, default=0.2)
    p_fc.set_defaults(func=_cmd_forecast)
    return ap


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
