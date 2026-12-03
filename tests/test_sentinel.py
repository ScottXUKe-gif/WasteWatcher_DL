import numpy as np

from wwdl import sentinel_masks as S
from wwdl import sentinel_run as R
from wwdl.toy_panel import make_toy

CFG = dict(K=5, inner_folds=3, alpha_grid=[0.0, 0.5, 1.0], nu_grid=[4, 10, float("inf")])
CAL, WARM = 12, 6


def toy():
    panel, _ = make_toy("both", 0, P_cities=(2, 3, 1), W=20, G=12)
    return panel


def masks_for(panel, sc):
    if sc in S.CADENCE:
        return dict(groups=S.cadence_groups(panel.plants, panel.cities, S.CADENCE[sc]))
    return dict(drop=S.sentinel_drop(panel.plants, panel.cities, panel.obs, CAL))


def test_masks():
    panel = toy()
    g = S.cadence_groups(panel.plants, panel.cities, 2)
    for c in np.unique(panel.cities):
        gc = g[panel.cities == c]
        assert abs((gc == 0).sum() - (gc == 1).sum()) <= 1        # alternate within a city
    drop = S.sentinel_drop(panel.plants, panel.cities, panel.obs, CAL)
    assert drop.sum() == 1 + 2 and not drop[panel.cities == "C2"].any()   # single-plant city kept
    V = S.deployment(panel.obs, "C50", CAL, groups=g)
    np.testing.assert_array_equal(V[:, :CAL], panel.obs[:, :CAL])
    for ph in (0, 1):
        Vr = S.replay(panel.obs, "C50", WARM, CAL, phase=ph, groups=g)
        assert not Vr[:, CAL:].any() and (Vr[:, :WARM] == panel.obs[:, :WARM]).all()
        assert (S.targets(panel.obs, Vr, WARM, CAL)[:, 1] >= WARM).all()


def run(panel, clr, sc, task):
    m = masks_for(panel, sc)
    model = R.fit(clr, panel.obs, panel.cities, sc, task, WARM, CAL, m, CFG, 0)
    return model, R.deploy(clr, panel.obs, panel.cities, sc, task, CAL, m, model)


def test_target_cells_and_evaluation_window_do_not_leak():
    panel = toy()
    for sc in ("C50", "P-sentinel"):
        for task in "AB":
            ma, a = run(panel, panel.clr, sc, task)
            clr2 = panel.clr.copy()
            clr2[a["cells"][:, 0], a["cells"][:, 1]] += 50.0          # corrupt every target cell
            mb, b = run(panel, clr2, sc, task)
            for k in a["pred"]:
                np.testing.assert_allclose(a["pred"][k], b["pred"][k])
            clr3 = panel.clr.copy()
            clr3[:, CAL:] += 50.0                                      # corrupt the whole evaluation window
            mc, _ = run(panel, clr3, sc, task)
            for k in ("beta", "W", "d"):
                np.testing.assert_allclose(ma[k], mc[k])
            assert ma["nu"] == mc["nu"] and ma["alpha"] == mc["alpha"]


def test_nowcast_is_causal():
    panel = toy()
    for sc in ("C50", "C33", "P-sentinel"):
        _, a = run(panel, panel.clr, sc, "B")
        t = CAL + 3
        clr2 = panel.clr.copy()
        clr2[:, t + 1:] += 50.0                                        # corrupt everything after week t
        _, b = run(panel, clr2, sc, "B")
        sel = a["cells"][:, 1] <= t
        for k in a["pred"]:
            np.testing.assert_allclose(a["pred"][k][sel], b["pred"][k][sel])


def test_replay_matches_deployment_staleness_for_cadence():
    """In C50 every replay target's own last visit is 1 week before (as in deployment), never more."""
    panel = toy()
    panel.obs[:] = True
    g = S.cadence_groups(panel.plants, panel.cities, 2)
    for V, lo, hi in [(S.replay(panel.obs, "C50", WARM, CAL, phase=1, groups=g), WARM + 1, CAL),
                      (S.deployment(panel.obs, "C50", CAL, groups=g), CAL + 1, 20)]:
        for p, t in S.targets(panel.obs, V, lo, hi):
            assert V[p, t - 1]


def test_normalisation_is_shrunk_and_guarded():
    import pytest
    rng = np.random.default_rng(0)
    clr = rng.normal(size=(3, 10, 4)); obs = np.ones((3, 10), bool)
    clr[0, :5] = 1.0                                   # zero variance in the window for plant 0
    _, std, _ = R.normalise(clr, obs, 5)
    assert std[0].min() > 0.3                          # pulled toward the pooled variance, not floored
    obs[1, :4] = False
    with pytest.raises(ValueError):
        R.normalise(clr, obs, 5)
