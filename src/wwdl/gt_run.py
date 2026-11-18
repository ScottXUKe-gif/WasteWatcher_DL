"""Rolling-origin driver for ADR-004 (shared by the toy gate and the real TX run).

For every outer origin: reference models (z units), then each graph-transformer variant trained on the
history only (several seeds, averaged). Also records each model's effective linear filter: the OLS
coefficients of its z-forecast on the last L input weeks (= its response to a unit impulse at each lag,
linearised around the data).
"""

from __future__ import annotations

import time
from functools import partial

import numpy as np

from . import baselines as B
from . import pooled as PL
from .gt_data import L_DEFAULT, inner_examples, outer_inputs
from .gt_train import Fitter, inspect
from .tx_panel import make_history, target

REFS = {
    "persistence": lambda hs, h: _per_plant(B.persistence, hs, h),
    "train_mean": lambda hs, h: _per_plant(B.train_mean, hs, h),
    "rolling_mean_4": lambda hs, h: _per_plant(partial(B.rolling_mean, window=4), hs, h),
    "ewma": lambda hs, h: _per_plant(B.ewma, hs, h),
    "shrunk_ewma": lambda hs, h: PL.shrunk_ewma(hs.zf, h, hs.cities, hs.usable),
    "cross_ar1": lambda hs, h: PL.pooled_ar(hs.zf, h, hs.cities, hs.usable, 1, True, "genus"),
}


def _per_plant(fn, hs, h):
    return np.stack([fn(hs.zf[p], h) if hs.usable[p] else np.zeros(hs.zf.shape[2]) for p in range(hs.zf.shape[0])])


def effective_filter(window_z: np.ndarray, forecast_z: np.ndarray, usable: np.ndarray) -> np.ndarray:
    """OLS of forecast (G, P) on the L input values (G, P, L) over usable nodes -> (L,) coefficients."""
    X = window_z[:, usable].reshape(-1, window_z.shape[-1])
    y = forecast_z[:, usable].reshape(-1)
    X1 = np.c_[X, np.ones(len(X))]
    coef, *_ = np.linalg.lstsq(X1, y, rcond=None)
    return coef[:-1]


def run_panel(panel, min_train, horizons, variants, seeds, same, dist, tax_ids=None, origins=None,
              refs=tuple(REFS), shuffle=False, oracle_fn=None, device="cuda", rng=None, log=print):
    rng = rng or np.random.default_rng(0)
    P, W, G = panel.clr.shape
    origins = list(range(min_train, W)) if origins is None else origins
    gt_names = list(variants) + (["shuffle__gt_graph"] if shuffle else [])
    names = list(refs) + (["oracle"] if oracle_fn else []) + gt_names
    H = len(horizons)
    out = {h: dict(pred=[], truth=[], mask=[], last=[], origins=[], q=[]) for h in horizons}
    filters = {n: [] for n in ["ewma"] + gt_names}
    attn = {n: dict(temporal_attn=[], same_city_attn=[], bias_w=[]) for n in gt_names}
    for o in origins:
        t0 = time.time()
        hist = make_history(panel, o)
        obs_h = panel.obs[:, :o]
        xo, lo = outer_inputs(hist.zf, obs_h)  # (G,P,L,2), (G,P)
        gt_mean, gt_q = {}, {}
        ex = inner_examples(hist.zf, obs_h, hist.usable, horizons) if variants else None
        for n in gt_names:
            if n.startswith("shuffle__"):  # same model on a time-shuffled history (inputs and targets)
                perm = rng.permutation(o)
                zf_s, ob_s = hist.zf[:, perm], obs_h[:, perm]
                ex_n, (xi, li), variant = inner_examples(zf_s, ob_s, hist.usable, horizons), outer_inputs(zf_s, ob_s), "gt_graph"
            else:
                ex_n, xi, li, variant = ex, xo, lo, n
            fit = Fitter(variant, P, same, dist, tax_ids, device=device, n_horizons=H)
            ms, qs = [], []
            ins = []
            for s in seeds:
                model = fit.fit(ex_n, hist.usable, s)
                m, q = fit.predict(model, xi, li, hist.usable, np.arange(G))
                ms.append(m); qs.append(q)
                ins.append(inspect(fit, model, xi, li, hist.usable, same))
            for key in attn[n]:
                attn[n][key].append(np.mean([i[key] for i in ins], axis=0))
            gt_mean[n] = li[..., None] + np.mean(ms, 0)  # (G,P,H) z forecast
            gt_q[n] = li[..., None, None] + np.mean(qs, 0)  # (G,P,H,3)
            filters[n].append([effective_filter(xi[..., 0], gt_mean[n][..., k], hist.usable) for k in range(H)])
        to_clr = lambda z: z * hist.std + hist.mean  # noqa: E731  z (P,G) -> CLR
        for k, h in enumerate(horizons):
            if o + h - 1 >= W:
                continue
            truth, mask = target(panel, hist, o, h)
            stack = [to_clr(REFS[r](hist, h)) for r in refs]
            if oracle_fn:
                stack.append(oracle_fn(o, h))
            stack += [to_clr(gt_mean[n][..., k].T) for n in gt_names]
            r = out[h]
            r["pred"].append(np.stack(stack)); r["truth"].append(truth); r["mask"].append(mask)
            r["last"].append(hist.clr_ff[:, -1]); r["origins"].append(o)
            # quantiles: (G,P,3) -> (3,P,G) -> CLR -> (P,G,3)
            r["q"].append(np.stack([to_clr(gt_q[n][:, :, k].transpose(2, 1, 0)).transpose(1, 2, 0) for n in gt_names]))
        ew = REFS["ewma"](hist, 1)  # (P, G) z
        filters["ewma"].append([effective_filter(xo[..., 0], ew.T, hist.usable)] * H)
        log(f"origin {o}/{W - 1} {time.time() - t0:.1f}s")
    res = {}
    for h, r in out.items():
        if r["origins"]:
            res[h] = dict(pred=np.stack(r["pred"], 1).astype("float32"), truth=np.stack(r["truth"]).astype("float32"),
                          mask=np.stack(r["mask"]), last=np.stack(r["last"]).astype("float32"),
                          origins=np.array(r["origins"]), q=np.stack(r["q"], 1).astype("float16"))
    filt = {n: np.array(v) for n, v in filters.items()}  # (O, H, L)
    filt.update({f"{k}__{n}": np.array(v) for n, d in attn.items() for k, v in d.items()})
    return res, names, gt_names, filt
