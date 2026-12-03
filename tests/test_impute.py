import numpy as np
import torch

from wwdl.gt_data import graph_static
from wwdl.impute_baselines import _kalman, features
from wwdl.impute_data import assign_folds, make_fold, nowcast_ok, task_visibility, holdout_cells
from wwdl.impute_model import ImputeGT, windows
from wwdl.impute_run import run_fold
from wwdl.toy_panel import make_toy


def toy(seed=0):
    panel, _ = make_toy("both", seed, P_cities=(2, 3), W=24, G=15)
    return panel


def test_test_cells_skip_first_and_last_and_folds_cover_each_plant():
    panel = toy()
    cells = holdout_cells(panel.obs)
    for p in range(panel.obs.shape[0]):
        w = np.flatnonzero(panel.obs[p])
        got = cells[cells[:, 0] == p, 1]
        assert w[0] not in got and w[-1] not in got and len(got) == len(w) - 2
    f = assign_folds(cells, 5, 0)
    assert set(f) == set(range(5))


def test_hidden_cells_do_not_leak_into_features():
    panel = toy()
    cells = holdout_cells(panel.obs); fid = assign_folds(cells, 5, 0)
    a = make_fold(panel.clr, panel.obs, cells, fid, 0)
    clr2 = panel.clr.copy()
    clr2[a.test[:, 0], a.test[:, 1]] += 50.0   # corrupt every hidden cell
    b = make_fold(clr2, panel.obs, cells, fid, 0)
    for task in "AB":
        for p, t in a.test[:5]:
            fa, _ = features(a.z, task_visibility(a.visible, p, t, task), panel.cities, p, t, task)
            fb, _ = features(b.z, task_visibility(b.visible, p, t, task), panel.cities, p, t, task)
            np.testing.assert_allclose(fa, fb)


def test_nowcast_visibility_has_no_future():
    vis = np.ones((3, 10), bool)
    v = task_visibility(vis, 1, 5, "B")
    assert not v[1, 5:].any() and v[1, :5].all() and v[0, 5] and not v[0, 6:].any()
    v = task_visibility(vis, 1, 5, "A")
    assert not v[1, 5] and v[1, 6:].all()


def test_nowcast_ok_requires_past_and_a_partner():
    vis = np.zeros((2, 10), bool); vis[0, :8] = True
    assert not nowcast_ok(vis, np.array([[0, 6]]))[0]   # no other plant visible at week 6
    vis[1, 6] = True
    assert nowcast_ok(vis, np.array([[0, 6]]))[0]


def test_kalman_smoother_fills_a_gap_between_equal_values():
    y = np.ones((7, 2)); vis = np.ones(7, bool); vis[3] = False
    est, _ = _kalman(y, vis, 0.1, smooth=True)
    np.testing.assert_allclose(est[3], 1.0, atol=0.05)


def test_untrained_model_returns_anchor_exactly():
    panel = toy()
    z = np.nan_to_num(panel.clr)
    x = torch.as_tensor(windows(z, panel.obs, 10)[:4])
    m = ImputeGT(5).eval()
    same, dist = graph_static(panel.cities, np.c_[np.arange(5), np.arange(5)])
    anchor = torch.tensor([0.1, -0.2, 0.3, 0.0])
    out = m(x, torch.zeros(4, dtype=torch.long), torch.ones(4, 5, dtype=torch.bool),
            torch.as_tensor(same), torch.exp(-torch.as_tensor(dist) / 100), anchor)
    torch.testing.assert_close(out, anchor)


def test_run_fold_end_to_end():
    panel = toy()
    cells = holdout_cells(panel.obs); fid = assign_folds(cells, 5, 0)
    fold = make_fold(panel.clr, panel.obs, cells, fid, 1)
    same, dist = graph_static(panel.cities, np.c_[29 + np.arange(5) * 0.1, -95 - np.arange(5) * 0.1])
    for task in "AB":
        preds, y, test, beta = run_fold(fold, panel.cities, same, dist, task, seeds=[0], device="cpu")
        assert set(preds) >= {"plant_mean", "local_level", "ridge_combo", "gt_impute"}
        assert preds["gt_impute"].shape == y.shape and np.isfinite(preds["gt_impute"]).all()


def test_prediction_is_chunk_invariant():
    """Chunked prediction (used to stay under the CUDA grid limit) equals unchunked prediction."""
    import wwdl.impute_run as R
    panel = toy()
    cells = holdout_cells(panel.obs); fid = assign_folds(cells, 5, 0)
    fold = make_fold(panel.clr, panel.obs, cells, fid, 2)
    same, dist = graph_static(panel.cities, np.c_[29 + np.arange(5) * 0.1, -95 - np.arange(5) * 0.1])
    torch.manual_seed(0)
    model = ImputeGT(5).eval()
    with torch.no_grad():
        model.gate.fill_(0.5)
    test = fold.test[:3]
    vis = [task_visibility(fold.visible, p, t, "A") for p, t in test]
    anchors = np.zeros((3, fold.z.shape[2]), np.float32)
    old = R.MAX_SEQ
    a = R.predict_gt(model, fold, test, vis, anchors, same, dist, "cpu")
    R.MAX_SEQ = 7
    b = R.predict_gt(model, fold, test, vis, anchors, same, dist, "cpu")
    R.MAX_SEQ = old
    np.testing.assert_allclose(a, b, atol=1e-5)


def _iid_fold(seed=0, P=4, W=30, G=40):
    rng = np.random.default_rng(seed)
    clr, obs = rng.normal(size=(P, W, G)), np.ones((P, W), bool)
    cells = holdout_cells(obs)
    return make_fold(clr, obs, cells, assign_folds(cells, 5, 0), 0)


def test_training_targets_are_normalised_like_test_cells():
    """ADR-006a: a test cell's own plant mean (other visible weeks) is exactly 0; a pseudo training cell must match."""
    from wwdl.impute_run import _cell_set
    fold = _iid_fold()
    z0 = fold.z.copy()
    pseudo = holdout_cells(fold.visible)[:20]
    for cells in (fold.test[:20], pseudo):
        _, est, _, _ = _cell_set(fold, np.zeros(4, int), cells, "A", loo=cells is pseudo)
        np.testing.assert_allclose(est["plant_mean"], 0.0, atol=1e-9)
    np.testing.assert_array_equal(np.isnan(fold.z), np.isnan(z0))
    np.testing.assert_allclose(np.nan_to_num(fold.z), np.nan_to_num(z0))  # the view is restored


def test_pseudo_target_not_anticorrelated_with_own_level():
    """On iid noise the plant's own temporal level carries no information about a training target."""
    from wwdl.impute_run import _cell_set
    fold = _iid_fold(1, W=12)
    pseudo = holdout_cells(fold.visible)
    for loo, check in [(False, lambda r: r < -0.5), (True, lambda r: abs(r) < 0.1)]:  # buggy: about -0.9
        _, est, y, _ = _cell_set(fold, np.zeros(4, int), pseudo, "A", loo=loo)
        r = np.corrcoef(est["local_level"].ravel(), y.ravel())[0, 1]
        assert check(r), (loo, r)
