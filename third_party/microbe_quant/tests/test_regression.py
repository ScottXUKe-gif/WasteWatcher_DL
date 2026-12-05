"""Regression against frozen historical outputs (data/frozen/). Skipped if fixtures are absent."""

from __future__ import annotations

import numpy as np
import pytest

from microbe_quant.config import load_config
from microbe_quant.data.dataset import SiteSeries, build_site_series
from microbe_quant.data.io import read_raw_counts
from microbe_quant.evaluation.rolling import run_backtest
from microbe_quant.models.benchmarks import forecast_benchmarks
from microbe_quant.models.ensemble import forecast_next

CFG = load_config()
FROZEN = CFG.paths.frozen
pytestmark = pytest.mark.regression

# New name -> name in the frozen benchmark predictions file.
FROZEN_NAMES = {"v1 (4-way)": "NH_CLR_4way_v1", "Two-way blend": "Old two-way",
                "Projected Taxon AR": "Projected Taxon AR", "Nested history mean": "Nested history mean",
                "Fixed five-point mean": "Fixed five-point mean", "Expanding mean": "Expanding Mean",
                "Mean Deviation": "Mean Deviation", "Last value": "Last Value", "SES": "Nested SES",
                "Ridge VAR(1)": "Nested Ridge VAR(1)",
                "Ridge VAR(1), expanded grid": "Nested Ridge VAR(1), expanded grid"}


@pytest.fixture(scope="module")
def series() -> SiteSeries:
    if not CFG.paths.raw_h5ad.exists():
        pytest.skip("raw h5ad not available")
    return build_site_series(read_raw_counts(CFG.paths.raw_h5ad), CFG.dataset)


@pytest.fixture(scope="module")
def frozen():
    path = FROZEN / "benchmark_predictions.npz"
    if not path.exists():
        pytest.skip("frozen fixtures not available")
    return np.load(path)


def test_dataset_matches_frozen_history(series, frozen):
    hist = np.load(FROZEN / "history.npz")
    assert series.z.shape == (42, 14229)
    np.testing.assert_array_equal(series.taxon_ids, hist["taxon_ids"])
    np.testing.assert_array_equal(series.dates.values.astype("datetime64[D]"), hist["history_dates"])
    np.testing.assert_allclose(series.z, hist["history_clr"], rtol=0, atol=1e-12)
    assert series.pseudocount == pytest.approx(2.2683936098444657e-08, rel=1e-12)


def test_backtest_reproduces_frozen_predictions(series, frozen):
    bt = run_backtest(series.z, series.dates,
                      lambda h, d: forecast_next(h, d, CFG.forecast).predictions
                      | forecast_benchmarks(h, d, CFG.forecast),
                      CFG.forecast.first_outer_origin)
    order = list(frozen["model_order"])
    np.testing.assert_array_equal(bt.origins, frozen["origins"])
    np.testing.assert_allclose(bt.observed, frozen["observed"], atol=1e-12)
    for new, old in FROZEN_NAMES.items():
        np.testing.assert_allclose(bt.predictions[new], frozen["predictions"][order.index(old)],
                                   rtol=0, atol=1e-10, err_msg=new)


def test_count_model_reproduces_notebook29_at_first_origin(series):
    from microbe_quant.models.count_state_space import LocalLevelPLN

    path = FROZEN / "count_model_predictions.npz"
    if not path.exists():
        pytest.skip("frozen count-model predictions not available")
    t = CFG.forecast.first_outer_origin
    gaps = series.gap_days / 7.0
    pred, _ = LocalLevelPLN(eps=series.pseudocount).forecast(series.counts[:t + 1], series.depth[:t + 1],
                                                             gaps[:t], gaps[t])
    np.testing.assert_allclose(pred, np.load(path)["pred"][0], rtol=0, atol=1e-8)
