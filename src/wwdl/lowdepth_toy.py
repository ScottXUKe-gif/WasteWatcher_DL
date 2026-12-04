"""ADR-009 probe A toy: count panels with known structure.

log weight[s, g] = mu_g + plant offset + campaign shift + loadings_g . f_s + noise   (linear-Gaussian, low rank)
'nonlinear' adds a two-state switch per sample: a block of `block` genera is present (relative abundance
`block_abund` each) in a fraction `p_on` of samples and absent otherwise. Counts: multinomial at `depth`.
"""

from __future__ import annotations

import numpy as np


def make_counts(kind, seed, n_plants=25, per_plant=33, n_genera=1000, K=5, depth=2e7, block=30, block_abund=5e-6,
                p_on=0.6):
    rng = np.random.default_rng(seed)
    S = n_plants * per_plant
    plants = np.repeat([f"T{i:02d}" for i in range(n_plants)], per_plant)
    campaign = np.tile(np.r_[np.zeros(per_plant // 2), np.ones(per_plant - per_plant // 2)], n_plants).astype(int)
    mu = rng.normal(-9, 2, n_genera)
    plant_off = rng.normal(0, 0.3, (n_plants, n_genera))[np.repeat(np.arange(n_plants), per_plant)]
    camp_shift = rng.normal(0, 0.2, (2, n_genera))[campaign]
    load = rng.normal(0, 0.5, (n_genera, K))
    logw = mu + plant_off + camp_shift + rng.normal(size=(S, K)) @ load.T + rng.normal(0, 0.3, (S, n_genera))
    p = np.exp(logw - logw.max(1, keepdims=True))
    p /= p.sum(1, keepdims=True)
    on = np.zeros(S, bool)
    if kind == "nonlinear":
        blk = rng.choice(n_genera, block, replace=False)
        on = rng.random(S) < p_on
        p[:, blk] = 0.0
        p *= (1 - block * block_abund * on)[:, None] / p.sum(1, keepdims=True)
        p[np.ix_(on, blk)] = block_abund
    elif kind != "linear":
        raise ValueError(kind)
    counts = np.stack([rng.multinomial(int(depth), row) for row in p])
    return counts, plants, campaign, dict(on=on, block=blk if kind == "nonlinear" else np.array([], int))
