"""Unit, identity, serialization, and no-leakage tests for wwdl.single_site."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from wwdl.single_site import (
    Backtest,
    DatasetConfig,
    EvalConfig,
    LocalLevelPLN,
    SiteSeries,
    benjamini_hochberg,
    block_indices,
    cluster_indices,
    cluster_reduction,
    default_config,
    forecast_benchmarks,
    forecast_ensemble,
    holm,
    laplace_update,
    paired_comparison,
    prepare_series,
    run_backtest,
    run_pln_backtest,
    tx_plant_series,
)
from wwdl.single_site import components as C

CFG = default_config().forecast


@pytest.fixture
def z():
    rng = np.random.default_rng(0)
    return C.project(rng.normal(size=(24, 30)).cumsum(axis=0) * 0.1 + rng.normal(size=(24, 30)))


@pytest.fixture
def count_data():
    rng = np.random.default_rng(7)
    T, G = 22, 20
    depth = rng.integers(5000, 20000, size=T).astype(float)
    rates = np.exp(rng.normal(-3.5, 0.8, size=(1, G)) + rng.normal(0, 0.15, size=(T, G)).cumsum(axis=0))
    rates /= rates.sum(axis=1, keepdims=True)
    counts = rng.poisson(depth[:, None] * rates).astype(float)
    dates = pd.date_range("2024-01-01", periods=T, freq="7D")
    return counts, dates


def test_projection_is_zero_sum_and_idempotent(z):
    p = C.project(z + 3.0)
    np.testing.assert_allclose(p.sum(axis=1), 0.0, atol=1e-12)
    np.testing.assert_allclose(C.project(p), p)


def test_welford_statistics_match_direct_computation(z):
    for s in C.ar_statistics(z):
        x, y = z[4 : s.origin], z[5 : s.origin + 1]
        assert s.n == len(x)
        np.testing.assert_allclose(s.xm, x.mean(0), atol=1e-12)
        np.testing.assert_allclose(s.sxy, ((x - x.mean(0)) * (y - y.mean(0))).sum(0), atol=1e-10)


def test_local_level_with_zero_state_noise_is_running_mean(z):
    gaps = np.ones(len(z) - 1)
    states = C.local_level_states(z, gaps, q=0.0, unit=1.0)
    running = np.cumsum(z, axis=0) / np.arange(1, len(z) + 1)[:, None]
    np.testing.assert_allclose(states, C.project(running), atol=1e-12)


def test_classical_and_benchmarks_no_future_leakage(z):
    days = np.arange(len(z), dtype=float) * 7.0
    dates = pd.date_range("2022-01-01", periods=len(z), freq="7D")

    def fn(h, d):
        return forecast_ensemble(h, d, CFG).predictions | forecast_benchmarks(h, d, CFG)

    bt0 = run_backtest(z, dates, fn, first_origin=16)
    z_bad = z.copy()
    rng = np.random.default_rng(99)
    z_bad[20:] = C.project(z_bad[20:] + rng.normal(0.0, 50.0, size=z_bad[20:].shape))
    bt1 = run_backtest(z_bad, dates, fn, first_origin=16)
    # Origins 16, 17, 18, 19 (indices 0..3) must be bit-identical
    for m in bt0.models:
        np.testing.assert_array_equal(bt0.predictions[m][:4], bt1.predictions[m][:4])


def test_pln_no_future_leakage(count_data):
    counts, dates = count_data
    dc, ec = DatasetConfig(calibration_samples=12, min_initial_prevalence=0.1), EvalConfig()
    d0 = prepare_series(counts, np.arange(counts.shape[1]).astype(str), dc, ec)
    bt0, _ = run_pln_backtest(d0["counts"], d0["depth"], d0["z"], dates, d0["eps"], first_origin=16)

    c_bad = counts.copy()
    c_bad[19:] = c_bad[19:] * 10.0 + 500.0  # corrupt future after origin 18
    d1 = prepare_series(c_bad, np.arange(counts.shape[1]).astype(str), dc, ec)
    assert d1["eps"] == d0["eps"]
    bt1, _ = run_pln_backtest(d1["counts"], d1["depth"], d1["z"], dates, d1["eps"], first_origin=16)
    # Origins 16, 17, 18 (indices 0..2) depend only on rows <= 18
    np.testing.assert_array_equal(bt0.predictions["PLN local level"][:3], bt1.predictions["PLN local level"][:3])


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
        forecast_ensemble(z, days, CFG)


def test_laplace_update_matches_gaussian_limit():
    c, depth = np.array([1e6]), 1e7
    s, vs, _ = laplace_update(c, depth, np.array([0.0]), np.array([10.0]))
    assert s[0] == pytest.approx(np.log(0.1), abs=1e-5)
    assert vs[0] == pytest.approx(1e-6, rel=1e-3)


def test_site_series_and_backtest_roundtrip(tmp_path, count_data):
    counts, dates = count_data
    depth = counts.sum(axis=1)
    z = C.project(np.log(counts / depth[:, None] + 1e-4))
    taxa = pd.DataFrame(
        {"deepest_rank": ["Species"] * counts.shape[1], "initial_prevalence": 0.5, "initial_rel_abundance": 0.05},
        index=pd.Index([f"t{i}" for i in range(counts.shape[1])], name="taxon_id"),
    )
    ss = SiteSeries(dates=dates, counts=counts, depth=depth, z=z, taxa=taxa, pseudocount=1e-4)
    ss.save(tmp_path / "ds")
    loaded = SiteSeries.load(tmp_path / "ds")
    np.testing.assert_array_equal(loaded.counts, ss.counts)
    np.testing.assert_array_equal(loaded.z, ss.z)
    assert loaded.pseudocount == pytest.approx(ss.pseudocount)
    assert loaded.taxa.index.tolist() == ss.taxa.index.tolist()

    bt = Backtest(np.array([16, 17]), dates[17:19], z[17:19], {"m1": z[16:18]})
    bt.save(tmp_path / "bt.npz")
    bt2 = Backtest.load(tmp_path / "bt.npz")
    np.testing.assert_array_equal(bt2.predictions["m1"], bt.predictions["m1"])


def test_inference_and_tx_grouping():
    p = np.array([0.01, 0.04, 0.03, np.nan, 0.5])
    np.testing.assert_allclose(benjamini_hochberg(p)[[0, 1, 2, 4]], [0.04, 0.05333333, 0.05333333, 0.5])
    np.testing.assert_allclose(holm(np.array([0.01, 0.04, 0.03])), [0.03, 0.06, 0.06])
    idx = block_indices(np.random.default_rng(1), 25, 3, 100)
    assert idx.shape == (100, 25) and idx.min() >= 0 and idx.max() <= 24

    f, c = np.array([0.9, 0.9, 0.9]), np.array([1.0, 1.0, 1.0])
    r = cluster_reduction(f, c, cluster_indices(np.random.default_rng(0), 3, 500))
    assert r["reduction"] == pytest.approx(0.1) and r["clusters_won"] == 3

    samples = pd.DataFrame({
        "plant": ["P1", "P1", "P1"],
        "campaign": ["2022-23", "2022-23", "2022-23"],
        "city": ["H", "H", "H"],
        "date": pd.to_datetime(["2022-06-01", "2022-06-01", "2022-06-08"]),
    })
    series = tx_plant_series(samples, np.array([[5.0, 1.0], [6.0, 2.0], [7.0, 3.0]]), np.array(["10", "20"]), 2)
    assert len(series) == 1
    np.testing.assert_array_equal(series[0].counts, [[11.0, 3.0], [7.0, 3.0]])


def test_paired_comparison_order_invariance(z):
    dates = pd.date_range("2022-01-01", periods=len(z), freq="7D")
    rng = np.random.default_rng(3)
    bt = run_backtest(z, dates, lambda h, d: {}, first_origin=17)
    for m, s in {"a": 0.1, "b": 0.5, "c": 1.0}.items():
        bt.predictions[m] = z[17:-1] + rng.normal(scale=s, size=z[17:-1].shape)
    one = paired_comparison(bt, "a", ["b", "c"], draws=200, seed=1)
    two = paired_comparison(bt, "a", ["c", "b"], draws=200, seed=1)
    pd.testing.assert_frame_equal(one.loc[["b", "c"]], two.loc[["b", "c"]])
