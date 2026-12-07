"""Unit and causality tests for ADR-016 convergence modules (decision metrics, power, synchrony bootstrap)."""

from __future__ import annotations

import numpy as np
import pytest

from wwdl import decision_metrics as DM
from wwdl import sentinel_power as SP
from wwdl import synchrony_boot as SB


def test_auroc_and_classification_rates_exact():
    y = np.array([0, 0, 1, 1], dtype=float)
    assert DM.auroc_binary(y, np.array([0.1, 0.2, 0.8, 0.9])) == pytest.approx(1.0)
    assert DM.auroc_binary(y, np.array([0.9, 0.8, 0.2, 0.1])) == pytest.approx(0.0)
    assert DM.auroc_binary(y, np.array([0.5, 0.5, 0.5, 0.5])) == pytest.approx(0.5)
    r = DM.classification_rates(y, np.array([0, 1, 1, 1], dtype=float))
    assert r["sens"] == pytest.approx(1.0) and r["spec"] == pytest.approx(0.5)
    assert r["bal_acc"] == pytest.approx(0.75)


def test_causal_trend_directions_no_future_leakage():
    rng = np.random.default_rng(0)
    series = rng.normal(size=(4, 15, 3))
    d0 = DM.causal_trend_directions(series, cal_end=6, window=3)
    bad = series.copy()
    bad[:, 10:, :] += 100.0  # corrupt week >= 10
    d1 = DM.causal_trend_directions(bad, cal_end=6, window=3)
    # Eval weeks 6, 7, 8, 9 (indices 0..3) must be bit-identical
    np.testing.assert_array_equal(d0[:, :4, :], d1[:, :4, :])


def test_surge_onset_lag_detection():
    truth = np.zeros((1, 10, 1))
    truth[0, 6:, 0] = 2.0  # onset at week 6
    pred_exact = truth.copy()
    pred_late1 = np.zeros_like(truth)
    pred_late1[0, 7:, 0] = 2.0
    r0 = DM.surge_onset_lags(truth, pred_exact, cal_end=4, threshold=1.0)
    r1 = DM.surge_onset_lags(truth, pred_late1, cal_end=4, threshold=1.0)
    assert r0["n_onsets"] == 1 and r0["detected_within_1w"] == 1.0 and r0["median_lag_weeks"] == 0.0
    assert r1["detected_within_1w"] == 1.0 and r1["median_lag_weeks"] == 1.0


def test_synchrony_boot_recovers_exact_point_estimate_and_wider_sample_ci():
    rng = np.random.default_rng(1)
    P, W, G = 12, 10, 40
    cells = np.array([(p, w) for p in range(P) for w in range(W)])
    # Plant-level shared effect on virus genera so plant bootstrap captures true sample variance
    se_r = np.ones((len(cells), G))
    se_a = np.full((len(cells), G), 0.90)  # Bacteria b = 0.10
    groups = np.array(["Bacteria"] * 30 + ["Phage"] * 10)
    tiers = np.zeros(G, dtype=int)
    plant_shift = rng.normal(0.15, 0.06, size=P)
    for i, (p, _) in enumerate(cells):
        se_a[i, 30:] = 0.90 - plant_shift[p]
    res = SB.bootstrap_borrowing_diffs(cells, se_a, se_r, tiers, groups, ["Phage"], B=300, seed=42)
    pts = res.diff_vs_bacteria.to_numpy()
    np.testing.assert_allclose(pts, pts[0], atol=1e-12)
    assert pts[0] == pytest.approx(plant_shift.mean(), abs=1e-12)
    # Plant-cluster SE must exceed naive genus SE (which is 0 here since all 10 phages share the exact same b_g)
    se_genus = float(res.loc[res.scheme == "genus", "se"].iloc[0])
    se_plant = float(res.loc[res.scheme == "plant", "se"].iloc[0])
    assert se_plant > se_genus


def test_mde_power_curves_monotonic_in_plants_and_effect():
    rng = np.random.default_rng(2)
    P0, W0 = 20, 12
    dropped = np.arange(P0) >= 8
    mse_c = rng.uniform(0.35, 0.55, size=(P0, W0))
    mse_p = np.zeros((P0, W0))
    mse_p[dropped] = rng.uniform(0.85, 1.35, size=(int(dropped.sum()), W0))
    curves = SP.mde_power_curves(mse_c, mse_p, dropped, [20, 120], [12], [0.65, 0.85], reps=50, boot_draws=200, seed=5)
    p_small = float(curves[(curves.n_plants == 20) & (curves.true_ratio == 0.65)]["power"].iloc[0])
    p_large = float(curves[(curves.n_plants == 120) & (curves.true_ratio == 0.65)]["power"].iloc[0])
    p_weak = float(curves[(curves.n_plants == 120) & (curves.true_ratio == 0.85)]["power"].iloc[0])
    assert p_large > p_small and p_large >= p_weak
    mde = SP.summarize_mde(curves, target_power=0.80)
    assert len(mde) == 2
