import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from wwdl.tx_panel import Panel, ffill, make_history, shuffled_history, target

spec = importlib.util.spec_from_file_location("rb2", Path(__file__).resolve().parents[1] / "scripts/run_baseline_v2.py")
rb2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(rb2)
Z_MODELS = list(rb2.PER_PLANT) + list(rb2.PANEL)


def toy_panel(P=6, W=24, G=30, seed=0, miss=0.15):
    rng = np.random.default_rng(seed)
    clr = rng.normal(size=(P, W, G)).cumsum(axis=1) * 0.3
    clr -= clr.mean(axis=2, keepdims=True)
    obs = rng.random((P, W)) > miss
    obs[:, :3] = True
    clr[~obs] = np.nan
    cities = np.array(["A", "A", "A", "B", "B", "C"])[:P]
    fm = np.zeros(G, dtype=bool); fm[:10] = True
    return Panel(np.array([f"p{i}" for i in range(P)]), cities, pd.date_range("2024-01-01", periods=W, freq="7D"),
                 clr, obs, np.arange(G).astype(str), fm)


def test_ffill_uses_past_only():
    x = np.array([[[1.0], [np.nan], [3.0], [np.nan]]])
    assert np.allclose(ffill(x)[0, :, 0], [1, 1, 3, 3])


@pytest.mark.parametrize("h", [1, 2, 4])
def test_no_leakage_all_z_models(h):
    panel, origin = toy_panel(), 10
    corrupt = toy_panel()
    corrupt.clr[:, origin:] = 50.0
    corrupt.obs[:, origin:] = ~corrupt.obs[:, origin:]
    a, b = make_history(panel, origin), make_history(corrupt, origin)
    za, zb = rb2.z_models(a, h, Z_MODELS), rb2.z_models(b, h, Z_MODELS)
    for n in Z_MODELS:
        assert np.allclose(za[n], zb[n]), f"{n} leaked future information"
        assert np.all(np.isfinite(za[n])), n


def test_target_masks_unobserved_and_unusable():
    panel = toy_panel()
    panel.obs[0, :] = False; panel.obs[0, 15] = True  # plant 0 has no training data
    hist = make_history(panel, 10)
    _, mask = target(panel, hist, 10, 6)
    assert not mask[0]


def test_shuffle_keeps_values_changes_order():
    hist = make_history(toy_panel(), 12)
    sh = shuffled_history(hist, np.random.default_rng(0))
    assert np.allclose(np.sort(sh.zf, axis=1), np.sort(hist.zf, axis=1))
    assert not np.allclose(sh.zf, hist.zf)


def test_pooled_ar_recovers_shared_ar_coefficient():
    from wwdl.pooled import pooled_ar

    rng = np.random.default_rng(1)
    P, T, G, phi = 8, 40, 50, 0.7
    z = np.zeros((P, T, G))
    for t in range(1, T):
        z[:, t] = phi * z[:, t - 1] + rng.normal(size=(P, G))
    train, tgt = z[:, :-1], z[:, -1]
    usable, cities = np.ones(P, bool), np.array(list("AABBCCDD"))
    pred = pooled_ar(train, 1, cities, usable, 1, False, "global")
    assert np.mean((pred - tgt) ** 2) < np.mean((train[:, -1] - tgt) ** 2)


@pytest.mark.skipif(importlib.util.find_spec("chronos") is None, reason="chronos not installed")
def test_foundation_models_no_leakage_and_shapes():
    from wwdl import foundation as F

    panel, origin = toy_panel(), 10
    corrupt = toy_panel(); corrupt.clr[:, origin:] = 50.0
    for p in (panel, corrupt):
        p.hist = make_history(p, origin)
    a = F.chronos_bolt(panel.hist.clr_ff, panel.hist.first, panel.hist.usable, panel.fm_genera, 4)
    b = F.chronos_bolt(corrupt.hist.clr_ff, corrupt.hist.first, corrupt.hist.usable, corrupt.fm_genera, 4)
    assert a.shape == (4, 6, 30) and np.allclose(a, b, equal_nan=True)
    assert np.isfinite(a[:, :, :10]).all() and np.isnan(a[:, :, 10:]).all()
    c = F.chronos2_multi(panel.hist.clr_ff, panel.hist.usable, panel.fm_genera, 4)
    d = F.chronos2_multi(corrupt.hist.clr_ff, corrupt.hist.usable, corrupt.fm_genera, 4)
    assert c.shape == (4, 6, 30) and np.allclose(c, d, equal_nan=True) and np.isfinite(c[:, :, :10]).all()
    sh = shuffled_history(panel.hist, np.random.default_rng(0))  # shuffled history contains NaN gaps
    e = F.chronos_bolt(sh.clr_ff, sh.first, sh.usable, panel.fm_genera, 4)
    assert np.isfinite(e[:, :, :10]).all()
