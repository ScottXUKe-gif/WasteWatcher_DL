"""Project configuration: one YAML file, loaded into frozen dataclasses."""

from __future__ import annotations

from dataclasses import dataclass, fields
from functools import lru_cache
from pathlib import Path
from typing import Any

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = PROJECT_ROOT / "configs" / "default.yaml"


@dataclass(frozen=True)
class Paths:
    raw_h5ad: Path
    external: Path
    frozen: Path
    outputs: Path


@dataclass(frozen=True)
class DatasetConfig:
    site: str
    sample_type: str
    calibration_samples: int
    min_initial_prevalence: float
    pseudocount_quantile: float
    pseudocount_factor: float


@dataclass(frozen=True)
class ForecastConfig:
    first_inner_origin: int
    first_outer_origin: int
    min_history: int
    ar_first_transition: int
    mean_windows: tuple[str | int, ...]
    centered_ar_k: tuple[int, ...]
    historical_ar_k: int
    local_level_q: tuple[float, ...]
    ar_clip: float
    ridge_lambda: float
    ses_alpha: tuple[float, ...]
    ridge_var_gamma: tuple[float, ...]
    ridge_var_gamma_expanded: tuple[float, ...]


@dataclass(frozen=True)
class EvaluationConfig:
    bootstrap_block: int
    bootstrap_draws: int
    seed: int
    abundance_tiers: tuple[float, ...]
    abundance_tier_labels: tuple[str, ...]


@dataclass(frozen=True)
class Config:
    paths: Paths
    dataset: DatasetConfig
    forecast: ForecastConfig
    evaluation: EvaluationConfig


def _build(cls: type, raw: dict[str, Any]) -> Any:
    names = {f.name for f in fields(cls)}
    unknown = set(raw) - names
    if unknown:
        raise ValueError(f"Unknown {cls.__name__} keys: {sorted(unknown)}")
    values = {k: tuple(v) if isinstance(v, list) else v for k, v in raw.items()}
    return cls(**values)


def _resolve(path: str) -> Path:
    p = Path(path)
    return p if p.is_absolute() else PROJECT_ROOT / p


@lru_cache(maxsize=4)
def load_config(path: str | Path = DEFAULT_CONFIG) -> Config:
    """Load and validate the YAML configuration (cached per path)."""
    raw = yaml.safe_load(Path(path).read_text())
    paths = Paths(**{k: _resolve(v) for k, v in raw["paths"].items()})
    return Config(
        paths=paths,
        dataset=_build(DatasetConfig, raw["dataset"]),
        forecast=_build(ForecastConfig, raw["forecast"]),
        evaluation=_build(EvaluationConfig, raw["evaluation"]),
    )
