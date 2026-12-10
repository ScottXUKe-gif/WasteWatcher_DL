"""ADR-019 tests: injection preserves depth and the 10-read floor, treats all cells alike, and the scorer
reproduces `wwdl qc` exactly."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from wwdl.qc_injection import FLOOR, as_frames, cell_table, inject
from wwdl.qc_injection_scores import score_panel
from wwdl.qc_tool import run_panel_qc


def _cells(seed=0, P=6, T=14, G=50):
    rng = np.random.default_rng(seed)
    dates = pd.date_range("2025-01-06", periods=T, freq="7D")
    rows, X = [], []
    base = np.exp(rng.normal(5.0, 1.0, size=G))
    for p in range(P):
        for d in dates:
            rows.append(dict(sample=f"s{p}_{d.date()}", plant=f"P{p}", city=f"C{p % 2}", date=d))
            X.append(rng.poisson(base * np.exp(rng.normal(0, 0.2, size=G))))
    samples = pd.DataFrame(rows)
    C, meta = cell_table(samples, np.array(X, float), plant="plant", city="city", freq="W")
    return C, meta, np.array([f"G{g}" for g in range(G)])


@pytest.mark.parametrize("kind,strength", [("T1", 0.5), ("T2", 6.0), ("T3", 10.0), ("T4", 0.1)])
def test_inject_depth_floor_and_labels(kind, strength):
    C, meta, _ = _cells()
    euk = np.zeros(C.shape[1], bool)
    euk[:5] = True
    eligible = np.arange(len(C))
    X, lab = inject(C, meta, eligible, kind, strength, euk, seed=1)
    assert lab.sum() == round(0.05 * len(C))
    assert ((X == 0) | (X >= FLOOR)).all()
    N0, N1 = C.sum(1), X.sum(1)
    # non-injected cells are redrawn at their own depth (only floor removals can lower it)
    assert (N1[~lab] <= N0[~lab]).all() and np.allclose(N1[~lab], N0[~lab], rtol=0.02)
    assert not np.array_equal(X[~lab], C[~lab])
    if kind == "T4":
        assert (N1[lab] < 0.2 * N0[lab]).all()
    else:
        assert np.allclose(N1[lab], N0[lab], rtol=0.02)


def test_inject_is_seed_deterministic_and_respects_eligible():
    C, meta, _ = _cells()
    euk = np.zeros(C.shape[1], bool)
    elig = np.arange(10, 40)
    X1, l1 = inject(C, meta, elig, "T1", 0.25, euk, seed=7)
    X2, l2 = inject(C, meta, elig, "T1", 0.25, euk, seed=7)
    assert np.array_equal(X1, X2) and np.array_equal(l1, l2)
    assert set(np.flatnonzero(l1)) <= set(elig)


def test_score_panel_reproduces_wwdl_qc():
    C, meta, taxa = _cells(seed=3)
    cdf, mdf = as_frames(C, meta, taxa)
    sc = score_panel(cdf, mdf, folds=3, seed=0)
    ref, _ = run_panel_qc(cdf, mdf, folds=3, seed=0)
    j = sc.merge(ref, left_on="sample", right_on="samples")
    assert len(j) == len(sc) == len(ref)
    np.testing.assert_array_equal(j["wwdl_qc"], j["q_per_genus"])
    np.testing.assert_array_equal(j["flag_x"], j["flag_y"])
    for s in ("ridge_diag", "clr_pca_euclid", "depth_only", "zero_frac_only"):
        assert np.isfinite(sc[s]).all() and (sc[s] >= 0).all()
