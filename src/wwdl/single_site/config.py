"""Configuration dataclasses for single-site wastewater time-series forecasting."""

from __future__ import annotations

from dataclasses import dataclass, fields
from pathlib import Path
from typing import Any

import yaml


@dataclass(frozen=True)
class DatasetConfig:
    calibration_samples: int = 12
    min_initial_prevalence: float = 0.2
    pseudocount_quantile: float = 0.01
    pseudocount_factor: float = 0.1
    site: str = "New Haven"
    sample_type: str = "wastewater"


@dataclass(frozen=True)
class ForecastConfig:
    first_inner_origin: int = 12
    first_outer_origin: int = 16
    min_history: int = 17
    ar_first_transition: int = 4
    mean_windows: tuple[str | int, ...] = ("all", 16, 8, 5)
    centered_ar_k: tuple[int, ...] = (100, 20, 5)
    historical_ar_k: int = 5
    local_level_q: tuple[float, ...] = (0.0, 0.003, 0.01, 0.03, 0.1, 0.3)
    ar_clip: float = 0.98
    ridge_lambda: float = 20.0
    ses_alpha: tuple[float, ...] = (0.1, 0.3, 0.5, 0.7, 0.9)
    ridge_var_gamma: tuple[float, ...] = (0.1, 1.0, 10.0, 100.0)
    ridge_var_gamma_expanded: tuple[float, ...] = (0.1, 1.0, 10.0, 100.0, 1000.0, 10000.0, 100000.0)


@dataclass(frozen=True)
class EvalConfig:
    bootstrap_block: int = 3
    bootstrap_draws: int = 4000
    seed: int = 20261104
    abundance_tiers: tuple[float, ...] = (0.0, 0.5, 0.8, 0.9, 0.95, 0.99, 1.0)
    abundance_tier_labels: tuple[str, ...] = ("bottom 50%", "50-80%", "80-90%", "90-95%", "95-99%", "top 1%")


@dataclass(frozen=True)
class SingleSiteConfig:
    dataset: DatasetConfig = DatasetConfig()
    forecast: ForecastConfig = ForecastConfig()
    evaluation: EvalConfig = EvalConfig()


def _build(cls: type, raw: dict[str, Any] | None) -> Any:
    if not raw:
        return cls()
    names = {f.name for f in fields(cls)}
    unknown = set(raw) - names
    if unknown:
        raise ValueError(f"Unknown {cls.__name__} keys: {sorted(unknown)}")
    vals = {k: tuple(v) if isinstance(v, list) else v for k, v in raw.items()}
    return cls(**vals)


def default_config() -> SingleSiteConfig:
    """Return the frozen default single-site configuration."""
    return SingleSiteConfig()


def load_config(path: str | Path) -> SingleSiteConfig:
    """Load dataset, forecast, and evaluation blocks from a YAML config file."""
    raw = yaml.safe_load(Path(path).read_text()) or {}
    return SingleSiteConfig(
        dataset=_build(DatasetConfig, raw.get("dataset")),
        forecast=_build(ForecastConfig, raw.get("forecast")),
        evaluation=_build(EvalConfig, raw.get("evaluation")),
    )
