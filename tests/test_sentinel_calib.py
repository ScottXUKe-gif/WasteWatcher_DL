"""ADR-008 leakage tests for the interval recalibration."""

import numpy as np

from wwdl import sentinel_calib as C
from wwdl import sentinel_masks as S
from wwdl import sentinel_run as R
from wwdl.toy_panel import make_toy

CFG = dict(K=5, inner_folds=3, alpha_grid=[0.0, 0.5, 1.0], nu_grid=[4, 10, float("inf")])
CAL, WARM, W = 12, 6, 30


def setup(sc):
    panel, _ = make_toy("both", 0, P_cities=(3, 3, 2), W=W, G=12)
    if sc in S.CADENCE:
        m = dict(groups=S.cadence_groups(panel.plants, panel.cities, S.CADENCE[sc]))
    else:
        m = dict(drop=S.sentinel_drop(panel.plants, panel.cities, panel.obs, CAL))
    return panel, m


def run(panel, clr, sc, m, gamma=None):
    obs, cities = panel.obs, panel.cities
    model = R.fit(clr, obs, cities, sc, "B", WARM, CAL, m, CFG, 0)
    out = R.deploy(clr, obs, cities, sc, "B", CAL, m, model)
    Er, DTr = C.replay_residuals(clr, obs, cities, sc, WARM, CAL, m, model, R.N0)
    g, s0 = C.fit_gamma(Er, DTr, model, 0.0) if gamma is None else (gamma, 1.0)
    pseudo = C.pseudo_targets(clr, obs, cities, CAL, out["visible"], model, R.N0)
    e = np.where(out["ok"], out["y"] - out["pred"]["ridge_combo"], 0.0)
    dt = C.staleness(out["visible"], out["cells"])
    res = C.intervals(e, out["ok"], out["cells"], dt, pseudo, model, g, use_s=True, s0=s0)
    sd = np.sqrt((model["W"] ** 2).sum(1) + model["d"])
    half = {r["week"]: (r["k95"], r["c"]) for r in res["path"]}
    width = np.array([half[t][0] for t in out["cells"][:, 1]])[:, None] * sd * np.sqrt(s0 * (1 + g * (dt - 1)))[:, None]
    return dict(g=(g, s0), path=res["path"], cells=out["cells"], width=width, pseudo=pseudo)


def test_staleness():
    V = np.array([[1, 0, 0, 1, 0]], bool)
    np.testing.assert_array_equal(C.staleness(V, [(0, 1), (0, 2), (0, 4)]), [1, 2, 1])


def test_future_does_not_move_week_t():
    for sc in ("C50", "P-sentinel"):
        panel, m = setup(sc)
        base = run(panel, panel.clr, sc, m)
        t0 = CAL + 7
        assert any(r["week"] == t0 and r["pool_cells"] >= C.MIN_CELLS for r in base["path"]) or sc == "P-sentinel"
        bad = panel.clr.copy()
        bad[:, t0:] += 50.0  # every cell of weeks >= t0: visible cells and targets alike
        alt = run(panel, bad, sc, m)
        assert alt["g"] == base["g"]
        pa = {r["week"]: r for r in alt["path"]}
        for r in base["path"]:
            if r["week"] <= t0:
                assert r == pa[r["week"]]
        sel = base["cells"][:, 1] <= t0
        np.testing.assert_allclose(base["width"][sel], alt["width"][sel])


def test_targets_do_not_move_intervals():
    for sc in ("C50", "C33", "P-sentinel"):
        panel, m = setup(sc)
        base = run(panel, panel.clr, sc, m)
        V = S.deployment(panel.obs, sc, CAL, **m)
        bad = np.where((panel.obs & ~V)[..., None] & (np.arange(W) >= CAL)[None, :, None], panel.clr + 50.0, panel.clr)
        alt = run(panel, bad, sc, m)
        assert alt["path"] == base["path"] and alt["g"] == base["g"]
        np.testing.assert_allclose(alt["width"], base["width"])


def test_gamma_ignores_evaluation_window():
    panel, m = setup("P-sentinel")
    bad = panel.clr.copy()
    bad[:, CAL:] = 100.0 * np.random.default_rng(1).normal(size=bad[:, CAL:].shape)
    assert run(panel, bad, "P-sentinel", m)["g"] == run(panel, panel.clr, "P-sentinel", m)["g"]


def test_pseudo_targets_are_visible_evaluation_cells():
    panel, m = setup("C50")
    out = run(panel, panel.clr, "C50", m)
    V = S.deployment(panel.obs, "C50", CAL, **m)
    pc = out["pseudo"][0]
    assert len(pc) == V[:, CAL:].sum() and V[pc[:, 0], pc[:, 1]].all() and (pc[:, 1] >= CAL).all()


def test_gamma_recovers_planted_staleness():
    rng = np.random.default_rng(0)
    G, n = 50, 400
    model = dict(W=np.zeros((G, 0)), d=np.ones(G), nu=float("inf"))
    DT = rng.integers(1, 9, n)
    E = rng.normal(size=(n, G)) * np.sqrt(0.8 * (1 + 0.1 * (DT - 1)))[:, None]
    g, s0 = C.fit_gamma(E, DT, model)
    assert abs(g - 0.1) < 0.03 and abs(s0 - 0.8) < 0.08
    assert C.fit_gamma(E, np.ones(n, int), model)[0] == 0.0  # guard
