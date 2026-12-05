"""Stage 2: rolling-origin backtest of v1, its components and classical comparators (outputs/backtest/).

Hyperparameters are not set by hand. The candidate grids live in configs/default.yaml (`forecast:`
mean_windows, centered_ar_k, local_level_q, ses_alpha, ridge_var_gamma); at every origin t each v1 component
picks its value by inner one-step MSE on targets 13..t only. This stage records those choices:
  classical.npz                       predictions (models x 25 targets x units)
  selected_hyperparameters.csv        per origin: chosen window / k / q, fixed parameters
  inner_scores.csv                    per origin and candidate: inner MSE that drove the choice
"""

import json
import logging

import pandas as pd

from microbe_quant.cli import parse
from microbe_quant.data.dataset import SiteSeries
from microbe_quant.evaluation.rolling import run_backtest
from microbe_quant.models.benchmarks import forecast_benchmarks
from microbe_quant.models.ensemble import forecast_next

log = logging.getLogger("backtest_classical")


def main() -> None:
    _, cfg = parse(__doc__)
    series = SiteSeries.load(cfg.paths.outputs / "dataset")
    diagnostics, inner = [], []

    def forecast(history, days):
        result = forecast_next(history, days, cfg.forecast)
        d = dict(result.diagnostics)
        origin = len(history) - 1
        for component, scores in d.pop("inner_scores").items():
            inner.extend({"origin": origin, "component": component, "candidate": c, "inner_mse": v}
                         for c, v in scores.items())
        diagnostics.append({"origin": origin, **d})
        return result.predictions | forecast_benchmarks(history, days, cfg.forecast)

    bt = run_backtest(series.z, series.dates, forecast, cfg.forecast.first_outer_origin, log=log.info)
    out = cfg.paths.outputs / "backtest"
    bt.save(out / "classical.npz")
    (out / "classical_diagnostics.json").write_text(json.dumps(diagnostics, indent=1))
    chosen = pd.json_normalize(diagnostics)
    chosen.insert(1, "target_date", bt.target_dates.date)
    chosen.to_csv(out / "selected_hyperparameters.csv", index=False)
    pd.DataFrame(inner).to_csv(out / "inner_scores.csv", index=False)
    log.info("saved %d models x %d targets", len(bt.models), len(bt.origins))


if __name__ == "__main__":
    main()
