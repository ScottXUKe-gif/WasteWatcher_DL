import numpy as np
import pytest
import torch

from wwdl.gt_data import graph_static, inner_examples, outer_inputs, windows
from wwdl.gt_run import run_panel
from wwdl.gt_train import Fitter
from wwdl.toy_panel import make_toy, oracle
from wwdl.tx_panel import make_history

H = (1, 2, 4)


def small_toy(setting="both", seed=0):
    return make_toy(setting, seed, P_cities=(2, 3), W=24, G=20)


def static(panel):
    coords = np.c_[np.linspace(29, 31, len(panel.plants)), np.linspace(-95, -97, len(panel.plants))]
    return graph_static(panel.cities, coords)


def test_windows_pad_and_flag():
    zf = np.arange(5, dtype=float).reshape(1, 5, 1)
    obs = np.array([[1, 0, 1, 1, 1]], bool)
    w = windows(zf, obs, 8)
    assert w.shape == (1, 1, 8, 2)
    assert np.allclose(w[0, 0, -5:, 0], [0, 1, 2, 3, 4]) and np.allclose(w[0, 0, :3], 0)
    assert np.allclose(w[0, 0, -5:, 1], [1, 0, 1, 1, 1])


def test_inner_examples_only_supervise_targets_inside_history():
    panel, _ = small_toy()
    hist = make_history(panel, 16)
    ex = inner_examples(hist.zf, panel.obs[:, :16], hist.usable, H)
    T = hist.zf.shape[1]
    for k, h in enumerate(H):
        sup = ex.origin[ex.mask[:, :, k].any(1)]
        assert (sup + h - 1 <= T - 1).all()


def test_no_leakage_examples_inputs_and_predictions():
    panel, _ = small_toy()
    bad, _ = small_toy()
    o = 16
    bad.clr[:, o:] = 99.0
    bad.obs[:, o:] = ~bad.obs[:, o:]
    a, b = make_history(panel, o), make_history(bad, o)
    ea = inner_examples(a.zf, panel.obs[:, :o], a.usable, H)
    eb = inner_examples(b.zf, bad.obs[:, :o], b.usable, H)
    for f in ("x", "level", "y", "mask"):
        assert np.array_equal(getattr(ea, f), getattr(eb, f)), f
    xa, la = outer_inputs(a.zf, panel.obs[:, :o]); xb, lb = outer_inputs(b.zf, bad.obs[:, :o])
    assert np.array_equal(xa, xb) and np.array_equal(la, lb)
    same, dist = static(panel)
    torch.use_deterministic_algorithms(True)
    fit = Fitter("gt_graph", len(panel.plants), same, dist, device="cpu", n_horizons=3, max_epochs=3)
    pa = fit.predict(fit.fit(ea, a.usable, 0), xa, la, a.usable)[0]
    pb = fit.predict(fit.fit(eb, b.usable, 0), xb, lb, b.usable)[0]
    torch.use_deterministic_algorithms(False)
    assert np.allclose(pa, pb)


def test_oracle_uses_only_past_latents():
    panel, truth = small_toy()
    o = 15
    base = oracle(truth, o, 1)
    truth2 = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in truth.items()}
    truth2["drift"][:, o:] += 5; truth2["s"][:, o:] += 5; truth2["c"][:, o + 1:] += 5
    assert np.allclose(base, oracle(truth2, o, 1))


@pytest.mark.parametrize("variant", ["gt_temporal", "gt_graph_tax"])
def test_run_panel_end_to_end(variant):
    panel, truth = small_toy()
    same, dist = static(panel)
    tax = np.stack([np.arange(20) % 3 + 1, np.arange(20) % 5 + 1, np.arange(20) + 1], axis=1)
    res, names, gt_names, filt = run_panel(panel, 16, H, [variant], [0], same, dist, tax_ids=tax,
                                           origins=[16, 18], shuffle=True, oracle_fn=lambda o, h: oracle(truth, o, h),
                                           device="cpu", log=lambda *_: None)
    assert names[-2:] == [variant, "shuffle__gt_graph"] and "oracle" in names
    assert res[1]["pred"].shape == (len(names), 2, 5, 20)
    assert res[1]["q"].shape == (2, 2, 5, 20, 3)
    assert np.isfinite(res[1]["pred"][:, :, res[1]["mask"][0]]).all()
    assert filt[variant].shape == (2, 3, 12)
    ta = filt[f"temporal_attn__{variant}"]
    assert ta.shape == (2, 12) and np.allclose(ta.sum(1), 1, atol=1e-4)
    assert filt[f"bias_w__shuffle__gt_graph"].shape == (2, 4, 2)
    assert 0 <= filt[f"same_city_attn__shuffle__gt_graph"].min() <= 1
