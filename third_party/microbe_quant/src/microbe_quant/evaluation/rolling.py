"""Rolling-origin backtest: refit at every outer origin from history only."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

ForecastFn = Callable[[np.ndarray, np.ndarray], dict[str, np.ndarray]]


@dataclass
class Backtest:
    """predictions[model]: (n_targets, p); observed: (n_targets, p); origins index the history."""

    origins: np.ndarray
    target_dates: pd.DatetimeIndex
    observed: np.ndarray
    predictions: dict[str, np.ndarray]

    @property
    def models(self) -> list[str]:
        return list(self.predictions)

    def save(self, path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        names = self.models
        np.savez_compressed(path, origins=self.origins, observed=self.observed,
                            target_dates=self.target_dates.values.astype("datetime64[D]"),
                            model_order=np.array(names),
                            predictions=np.stack([self.predictions[m] for m in names]))

    @classmethod
    def load(cls, path: Path) -> Backtest:
        a = np.load(path)
        preds = {str(m): a["predictions"][i] for i, m in enumerate(a["model_order"])}
        return cls(a["origins"], pd.DatetimeIndex(a["target_dates"]), a["observed"], preds)

    def merge(self, other: Backtest) -> Backtest:
        """Add another backtest's models; origins and observed targets must agree."""
        if not (np.array_equal(self.origins, other.origins) and np.allclose(self.observed, other.observed)):
            raise ValueError("Backtests do not share origins and targets")
        return Backtest(self.origins, self.target_dates, self.observed, {**self.predictions, **other.predictions})


def run_backtest(z: np.ndarray, dates: pd.DatetimeIndex, forecast: ForecastFn, first_origin: int,
                 log: Callable[[str], None] | None = None) -> Backtest:
    """Call forecast(z[:t+1], days[:t+1]) at origins first_origin..T-2 and collect predictions."""
    days = (dates.values - dates.values[0]).astype("timedelta64[D]").astype(float)
    origins = np.arange(first_origin, len(z) - 1)
    collected: dict[str, list[np.ndarray]] = {}
    for t in origins:
        for name, pred in forecast(z[:t + 1], days[:t + 1]).items():
            collected.setdefault(name, []).append(pred)
        if log:
            log(f"origin {t} -> target {dates[t + 1].date()}")
    preds = {k: np.stack(v) for k, v in collected.items()}
    return Backtest(origins, dates[origins + 1], z[origins + 1], preds)
