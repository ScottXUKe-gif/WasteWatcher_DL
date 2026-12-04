"""ADR-010 / 010a tests: leakage, tau = 1 before S starts, recovery of a planted per-genus scale, S+D limits."""

import numpy as np

from wwdl import sentinel_calib as C
from wwdl import sentinel_gcal as GC
from wwdl import sentinel_masks as S
from wwdl import sentinel_run as R
from wwdl.toy_panel import make_toy

CFG = dict(K=5, inner_folds=3, alpha_grid=[0.0, 0.5, 1.0], nu_grid=[4, 10, float("inf")])
CAL, WARM, W = 12, 6, 30


def setup(sc):
    panel, _ = make_toy("both", 0, P_cities=(3, 3, 2), W=W, G=12, genus_shift=(CAL, (0.6, 1.0, 1.6)))
    if sc in S.CADENCE:
        m = dict(groups=S.cadence_groups(panel.plants, panel.cities, S.CADENCE[sc]))
    else:
        m = dict(drop=S.sentinel_drop(panel.plants, panel.cities, panel.obs, CAL))
    return panel, m


def run(panel, clr, sc, m, m0=None):
    obs, cities = panel.obs, panel.cities
    model = R.fit(clr, obs, cities, sc, "B", WARM, CAL, m, CFG, 0)
    out = R.deploy(clr, obs, cities, sc, "B", CAL, m, model)
    Er, DTr = C.replay_residuals(clr, obs, cities, sc, WARM, CAL, m, model, R.N0)
    g, s0 = C.fit_gamma(Er, DTr, model, 0.0)
    pseudo = C.pseudo_targets(clr, obs, cities, CAL, out["visible"], model, R.N0)
    e = np.where(out["ok"], out["y"] - out["pred"]["ridge_combo"], 0.0)
    dt = C.staleness(out["visible"], out["cells"])
    res = GC.intervals_g(e, out["ok"], out["cells"], dt, pseudo, model, g, s0, m0)
    sd = np.sqrt((model["W"] ** 2).sum(1) + model["d"])
    k95 = {r["week"]: r["k95"] for r in res["path"]}
    tau = np.stack([res["tau"][t] for t in out["cells"][:, 1]])
    width = np.array([k95[t] for t in out["cells"][:, 1]])[:, None] * tau * sd * np.sqrt(s0 * (1 + g * (dt - 1)))[:, None]
    ref = C.intervals(e, out["ok"], out["cells"], dt, pseudo, model, g, use_s=True, s0=s0)
    return dict(path=res["path"], tau=res["tau"], cells=out["cells"], width=width, res=res, ref=ref)


def test_future_does_not_move_week_t():
    panel, m = setup("C50")
    base = run(panel, panel.clr, "C50", m)
    t0 = CAL + 7
    assert any(r["week"] == t0 and r["pool_cells"] >= C.MIN_CELLS for r in base["path"])
    bad = panel.clr.copy()
    bad[:, t0:] += 50.0
    alt = run(panel, bad, "C50", m)
    pa = {r["week"]: r for r in alt["path"]}
    for r in base["path"]:
        if r["week"] <= t0:
            assert r == pa[r["week"]]
            np.testing.assert_array_equal(base["tau"][r["week"]], alt["tau"][r["week"]])
    sel = base["cells"][:, 1] <= t0
    np.testing.assert_allclose(base["width"][sel], alt["width"][sel])


def test_targets_do_not_move_intervals():
    for sc in ("C50", "C33", "P-sentinel"):
        panel, m = setup(sc)
        base = run(panel, panel.clr, sc, m)
        V = S.deployment(panel.obs, sc, CAL, **m)
        bad = np.where((panel.obs & ~V)[..., None] & (np.arange(W) >= CAL)[None, :, None], panel.clr + 50.0, panel.clr)
        alt = run(panel, bad, sc, m)
        assert alt["path"] == base["path"]
        np.testing.assert_allclose(alt["width"], base["width"])


def test_tau_is_one_before_s_starts_and_inf_m0_is_s_plus_d():
    panel, m = setup("C50")
    out = run(panel, panel.clr, "C50", m)
    early = [r for r in out["path"] if r["pool_cells"] < C.MIN_CELLS]
    assert early and all(r["tau_min"] == r["tau_max"] == 1.0 for r in early)
    assert any(r["tau_max"] > 1.0 for r in out["path"])
    lim = run(panel, panel.clr, "C50", m, m0=np.inf)
    for lv in C.LEVELS:
        np.testing.assert_array_equal(lim["res"]["cov"][lv], lim["ref"]["cov"][lv])
    np.testing.assert_allclose(lim["res"]["nll"], lim["ref"]["nll"], rtol=1e-10)
    assert [r["k95"] for r in lim["path"]] == [r["k95"] for r in lim["ref"]["path"]]


def test_planted_scale_recovered():
    rng = np.random.default_rng(0)
    G, n = 60, 20000
    scale = np.array([0.6, 1.0, 1.6])[np.arange(G) % 3]
    u = np.abs(rng.standard_t(5, size=(n, G)) * scale)
    ok = rng.random((n, G)) > 0.1
    for m0 in (None, 50.0):
        tau = GC.genus_tau(u, ok, m0)[0]
        ratio = (tau / scale) / np.median(tau / scale)
        assert np.abs(ratio - 1).max() < 0.15
    assert np.all(np.abs(GC.genus_tau(u[:5], ok[:5], 1e12)[0] - 1) < 1e-9)


def test_eb_homogeneous_and_zero_variance():
    rng = np.random.default_rng(1)
    u = np.abs(rng.standard_t(5, size=(20000, 60)))
    tau, s2 = GC.genus_tau(u, np.ones(u.shape, bool))
    assert s2 < 1e-3 and np.abs(tau - 1).max() < 0.05
    same = np.repeat(np.abs(rng.normal(size=(50, 1))), 8, axis=1)  # identical genera: Var log rho = 0
    tau, s2 = GC.genus_tau(same, np.ones(same.shape, bool))
    assert s2 == 0.0 and np.all(tau == 1.0)


def test_eb_zero_variance_equals_s_plus_d(monkeypatch):
    panel, m = setup("C50")
    monkeypatch.setattr(GC, "genus_tau", lambda u, ok, m0=None: (np.ones(u.shape[1]), 0.0))
    out = run(panel, panel.clr, "C50", m)
    for lv in C.LEVELS:
        np.testing.assert_array_equal(out["res"]["cov"][lv], out["ref"]["cov"][lv])
    np.testing.assert_allclose(out["res"]["nll"], out["ref"]["nll"], rtol=1e-10)
