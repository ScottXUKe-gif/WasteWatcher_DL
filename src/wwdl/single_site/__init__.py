"""Native single-site wastewater metagenome forecasting in wwdl.

Implements two complementary single-site paradigms on one-step rolling-origin backtests:
  - Count-aware state-space smoothing: 2-parameter Poisson-lognormal local-level model (LocalLevelPLN)
  - Classical CLR shrinkage ensemble (v1 4-way) and nested comparators (SES, AR, Ridge VAR)
"""

from .backtest import Backtest, run_backtest, run_pln_backtest
from .config import DatasetConfig, EvalConfig, ForecastConfig, SingleSiteConfig, default_config, load_config
from .eval import (
    abundance_tiers,
    benjamini_hochberg,
    block_indices,
    cluster_indices,
    cluster_reduction,
    date_losses,
    holm,
    nonoverlapping_species,
    paired_comparison,
    score_table,
    standard_subsets,
)
from .forecasters import Forecast, forecast_benchmarks, forecast_ensemble, ridge_var_candidates, ses_states
from .io import PlantSeries, RawCounts, deepest_rank, read_h5ad_counts, tx_plant_series
from .pln import LocalLevelPLN, expected_clr_target, filter_local_level, laplace_update
from .series import SiteSeries, build_site_series, calibration_pseudocount, clr_transform, prepare_series, reference_mask

__all__ = [
    "Backtest",
    "DatasetConfig",
    "EvalConfig",
    "Forecast",
    "ForecastConfig",
    "LocalLevelPLN",
    "PlantSeries",
    "RawCounts",
    "SingleSiteConfig",
    "SiteSeries",
    "abundance_tiers",
    "benjamini_hochberg",
    "block_indices",
    "build_site_series",
    "calibration_pseudocount",
    "clr_transform",
    "cluster_indices",
    "cluster_reduction",
    "date_losses",
    "deepest_rank",
    "default_config",
    "expected_clr_target",
    "filter_local_level",
    "forecast_benchmarks",
    "forecast_ensemble",
    "holm",
    "laplace_update",
    "load_config",
    "nonoverlapping_species",
    "paired_comparison",
    "prepare_series",
    "read_h5ad_counts",
    "reference_mask",
    "ridge_var_candidates",
    "run_backtest",
    "run_pln_backtest",
    "score_table",
    "ses_states",
    "standard_subsets",
    "tx_plant_series",
]
