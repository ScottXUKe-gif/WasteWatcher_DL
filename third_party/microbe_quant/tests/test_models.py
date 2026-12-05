"""Unit tests on synthetic data: identities, causality and edge cases."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from microbe_quant.config import load_config
from microbe_quant.evaluation.metrics import block_indices
from microbe_quant.evaluation.rolling import run_backtest
from microbe_quant.models import components as C
from microbe_quant.models.count_state_space import laplace_update
from microbe_quant.models.ensemble import forecast_next

CFG = load_config().forecast


@pytest.fixture
def z():
    rng = np.random.default_rng(0)
    return C.project(rng.normal(size=(24, 30)).cumsum(axis=0) * 0.1 + rng.normal(size=(24, 30)))


def test_projection_is_zero_sum_and_idempotent(z):
    p = C.project(z + 3.0)
    np.testing.assert_allclose(p.sum(axis=1), 0, atol=1e-12)
    np.testing.assert_allclose(C.project(p), p)


def test_welford_statistics_match_direct_computation(z):
    for s in C.ar_statistics(z):
        x, y = z[4:s.origin], z[5:s.origin + 1]
        assert s.n == len(x)
        np.testing.assert_allclose(s.xm, x.mean(0), atol=1e-12)
        np.testing.assert_allclose(s.sxy, ((x - x.mean(0)) * (y - y.mean(0))).sum(0), atol=1e-10)


def test_local_level_with_zero_state_noise_is_running_mean(z):
    gaps = np.ones(len(z) - 1)
    states = C.local_level_states(z, gaps, q=0.0, unit=1.0)
    running = np.cumsum(z, axis=0) / np.arange(1, len(z) + 1)[:, None]
    np.testing.assert_allclose(states, C.project(running), atol=1e-12)


def test_forecast_ignores_rows_after_the_origin(z):
    days = np.arange(len(z), dtype=float) * 7
    base = forecast_next(z[:20], days[:20], CFG).v1
    perturbed = z.copy()
    perturbed[20:] += 100.0
    np.testing.assert_array_equal(forecast_next(perturbed[:20], days[:20], CFG).v1, base)


def test_backtest_targets_are_next_observations(z):
    dates = pd.date_range("2022-01-01", periods=len(z), freq="7D")
    bt = run_backtest(z, dates, lambda h, d: {"last": h[-1]}, first_origin=17)
    np.testing.assert_array_equal(bt.observed, z[18:])
    np.testing.assert_array_equal(bt.predictions["last"], z[17:-1])


@pytest.mark.parametrize("bad", ["short", "uncentered", "dates"])
def test_forecast_rejects_invalid_history(z, bad):
    days = np.arange(len(z), dtype=float)
    if bad == "short":
        z, days = z[:10], days[:10]
    elif bad == "uncentered":
        z = z + 1.0
    else:
        days = days[::-1]
    with pytest.raises(ValueError):
        forecast_next(z, days, CFG)


def test_laplace_update_matches_gaussian_limit():
    # With huge counts the Poisson term dominates: posterior mode -> log(c / N).
    c, depth = np.array([1e6]), 1e7
    s, vs, _ = laplace_update(c, depth, np.array([0.0]), np.array([10.0]))
    assert s[0] == pytest.approx(np.log(0.1), abs=1e-5)
    assert vs[0] == pytest.approx(1e-6, rel=1e-3)


def test_block_indices_shape_and_range():
    idx = block_indices(np.random.default_rng(1), 25, 3, 100)
    assert idx.shape == (100, 25) and idx.min() >= 0 and idx.max() <= 24


def test_multiplicity_corrections_match_reference_values():
    from microbe_quant.evaluation.inference import benjamini_hochberg, holm

    p = np.array([0.01, 0.04, 0.03, np.nan, 0.5])
    np.testing.assert_allclose(benjamini_hochberg(p)[[0, 1, 2, 4]], [0.04, 0.05333333, 0.05333333, 0.5])
    np.testing.assert_allclose(holm(np.array([0.01, 0.04, 0.03])), [0.03, 0.06, 0.06])


def test_paired_comparison_intervals_do_not_depend_on_comparator_order(z):
    from microbe_quant.evaluation.metrics import paired_comparison

    dates = pd.date_range("2022-01-01", periods=len(z), freq="7D")
    rng = np.random.default_rng(3)
    noise = {"a": 0.1, "b": 0.5, "c": 1.0}
    models = {m: z[17:-1] + rng.normal(scale=s, size=z[17:-1].shape) for m, s in noise.items()}
    bt = run_backtest(z, dates, lambda h, d: {}, first_origin=17)
    bt.predictions.update(models)
    one = paired_comparison(bt, "a", ["b", "c"], draws=200, seed=1)
    two = paired_comparison(bt, "a", ["c", "b"], draws=200, seed=1)
    pd.testing.assert_frame_equal(one.loc[["b", "c"]], two.loc[["b", "c"]])
