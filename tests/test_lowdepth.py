"""ADR-009 probe A: correctness and leakage tests."""

import numpy as np

from wwdl import lowdepth as L
from wwdl.lowdepth_mlp import Trainer
from wwdl.lowdepth_toy import make_counts
from wwdl.transform import clr_transform

CFG = dict(inner_folds=3, hidden=32, dropout=0.0, lr=1e-3, weight_decay=0.0, batch=32, max_epochs=3, patience=5,
           val_plant_frac=0.2, seeds=1, train_depth_lo=5e3, train_depth_hi=1e5, n_grid=2, thin_seed=7, depths=[1e4])


def data():
    counts, plants, camp, _ = make_counts("nonlinear", 0, n_plants=8, per_plant=12, n_genera=80, depth=2e6, block=10)
    return counts, plants, camp


def test_thinning_and_folds():
    counts, plants, camp = data()
    th = L.thin(counts, 1e4, np.random.default_rng(0))
    assert abs(th.sum(1).mean() / 1e4 - 1) < 0.02 and (th <= counts).all()
    a = L.stored_thin(counts, [3, 5], 1e4, 1)
    np.testing.assert_array_equal(a, L.stored_thin(counts, [5, 3], 1e4, 1)[::-1])   # per-sample seed
    f = L.plant_folds(plants, camp, 4)
    for p in np.unique(plants):
        assert len(np.unique(f[plants == p])) == 1


def test_lambda_shortcut_matches_direct_fit():
    rng = np.random.default_rng(0)
    X, Y = rng.normal(size=(40, 60)), rng.normal(size=(40, 5))
    grp = np.repeat(np.arange(4), 10)
    lam = L.choose_lambda(X, Y, grp, lambdas=np.array([0.5, 5.0]))
    direct = []
    for l in (0.5, 5.0):
        direct.append(sum(((L.Ridge().fit(X[grp != g], Y[grp != g], l).predict(X[grp == g]) - Y[grp == g]) ** 2).sum()
                          for g in range(4)))
    assert lam == [0.5, 5.0][int(np.argmin(direct))]


def predictions(counts, plants, camp, y, tr, te):
    keep = L.genus_set(counts[tr])
    th_tr = L.stored_thin(counts, tr, 1e4, 7)[:, keep]
    th_te = L.stored_thin(counts, te, 1e4, 7)[:, keep]
    lin = L.fit_linear(L.inputs(th_tr, camp[tr], True), y[tr][:, keep], plants[tr], 3)
    anchor = lin["full"].predict(L.inputs(th_te, camp[te], True))
    tz = Trainer(counts, keep, y[:, keep], camp, plants, CFG, 0).fit(tr)
    return anchor, tz.predict_from(L.inputs(th_te, camp[te], True), anchor, 1e4)


def test_test_targets_never_used():
    counts, plants, camp = data()
    f = L.plant_folds(plants, camp, 4)
    tr, te = np.flatnonzero(f != 0), np.flatnonzero(f == 0)
    y = clr_transform(counts.astype(float))
    bad = y.copy()
    bad[te] += 50.0
    a1, m1 = predictions(counts, plants, camp, y, tr, te)
    a2, m2 = predictions(counts, plants, camp, bad, tr, te)
    np.testing.assert_allclose(a1, a2)
    np.testing.assert_allclose(m1, m2, atol=1e-5)


def test_gain_share():
    U = np.eye(4)[:, :1]
    r_lin = np.array([[2.0, 1.0, 0, 0]])
    r_new = np.array([[0.0, 1.0, 0, 0]])
    assert L.gain_share(r_lin, r_new, U) == 1.0
