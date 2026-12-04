"""Synthetic plant x week panels with known structure (ADR-004 toy gate).

x[p,t,g] = level[p,g] + drift[p,t,g] + a*s[p,t,g] + b*cross[p,t,g] + noise
  drift : AR(1), phi 0.95  (slow level change, what EWMA tracks)
  s     : AR(2) with a ~6-week oscillation  (setting 'temporal' / 'both')
  cross : city shock c (AR(1), phi 0.5); the city's leader plant gets c[t], others c[t-1]  ('cross' / 'both')
  noise : iid N(0, 1) observation noise (optionally with an SD ramp, ADR-008, or a per-genus SD shift, ADR-010)
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .tx_panel import Panel

PHI_DRIFT, PHI_C = 0.95, 0.5
R, PERIOD = 0.85, 6.0
PHI1, PHI2 = 2 * R * np.cos(2 * np.pi / PERIOD), -R ** 2
SETTINGS = {"null": (0, 0), "temporal": (1, 0), "cross": (0, 1), "both": (1, 1)}


def _ar1(rng, shape, phi, T):
    x = np.zeros((shape[0], T, shape[1]))
    x[:, 0] = rng.normal(size=shape) / np.sqrt(1 - phi ** 2)
    for t in range(1, T):
        x[:, t] = phi * x[:, t - 1] + rng.normal(size=shape)
    return x


def _ar2(rng, shape, T, burn=50):
    x = np.zeros((shape[0], T + burn, shape[1]))
    for t in range(2, T + burn):
        x[:, t] = PHI1 * x[:, t - 1] + PHI2 * x[:, t - 2] + rng.normal(size=shape)
    return x[:, burn:]


def make_toy(setting: str, seed: int, P_cities=(4, 6), W=40, G=300, miss=0.15,
             sd_drift=0.4, amp_t=0.35, amp_c=0.55, noise_ramp=None, genus_shift=None, regime=None):
    """noise_ramp = (start, factor): noise SD 1 up to week start, rising linearly to factor at the last week (ADR-008).
    genus_shift = (start, factors): from week start on, genus g's noise SD is multiplied by factors[j], genera split
    into equal groups by a seed-fixed permutation (ADR-010). Drawn from a separate stream: the panel is otherwise unchanged.
    regime = (start, k_t, k_c): from week start on, the temporal and cross amplitudes are multiplied by k_t and k_c
    (ADR-011 mechanism change; no extra random draws)."""
    a, b = SETTINGS[setting]
    rng = np.random.default_rng(seed)
    cities = np.repeat([f"C{i}" for i in range(len(P_cities))], P_cities)
    P = len(cities)
    level = rng.normal(0, 2, size=(P, G))
    drift = sd_drift * _ar1(rng, (P, G), PHI_DRIFT, W)
    s = _ar2(rng, (P, G), W)
    c = _ar1(rng, (len(P_cities), G), PHI_C, W + 1)  # (C, W+1, G); index t+1 = time t
    leader = np.r_[True, np.diff(pd.factorize(cities)[0]) != 0]
    ci = pd.factorize(cities)[0]
    cross = np.where(leader[:, None, None], c[ci, 1:], c[ci, :-1])
    m_t, m_c = np.ones(W), np.ones(W)
    if regime is not None:
        m_t[regime[0]:], m_c[regime[0]:] = regime[1], regime[2]
    latent = level[:, None] + drift + a * amp_t * m_t[None, :, None] * s + b * amp_c * m_c[None, :, None] * cross
    sd = np.ones(W)
    if noise_ramp is not None:
        start, factor = noise_ramp
        sd = 1 + (factor - 1) * np.clip((np.arange(W) - start) / max(W - 1 - start, 1), 0, 1)
    sd = np.repeat(sd[:, None], G, axis=1)
    fac = np.ones(G)
    if genus_shift is not None:
        start, factors = genus_shift
        fac = np.asarray(factors, float)[np.random.default_rng([seed, 10]).permutation(G) % len(factors)]
        sd[start:] *= fac
    x = latent + rng.normal(size=latent.shape) * sd[None]
    obs = rng.random((P, W)) > miss
    obs[:, :3] = True
    clr = np.where(obs[..., None], x, np.nan)
    panel = Panel(np.array([f"P{i}" for i in range(P)]), cities,
                  pd.date_range("2024-01-01", periods=W, freq="7D"), clr, obs,
                  np.arange(G).astype(str), np.ones(G, bool))
    truth = dict(level=level, drift=drift, s=s, c=c, leader=leader, ci=ci, a=a * amp_t, b=b * amp_c, genus_factor=fac)
    return panel, truth


def oracle(truth: dict, origin: int, h: int) -> np.ndarray:
    """E[x at week origin+h-1 | all latent states up to week origin-1], (P, G) in CLR units."""
    u, k = origin - 1, h
    d = PHI_DRIFT ** k * truth["drift"][:, u]
    s1, s0 = truth["s"][:, u], truth["s"][:, u - 1]
    for _ in range(k):
        s1, s0 = PHI1 * s1 + PHI2 * s0, s1
    cu = truth["c"][truth["ci"], u + 1]  # city shock at week u
    lead = PHI_C ** k * cu
    follow = PHI_C ** (k - 1) * cu
    cross = np.where(truth["leader"][:, None], lead, follow)
    return truth["level"] + d + truth["a"] * s1 + truth["b"] * cross


def calibration(panel: Panel) -> float:
    """MSE ratio persistence / EWMA on the noisy panel (target ~1.4, as on NHV / TX)."""
    from .baselines import ewma

    e_p, e_e = [], []
    for o in range(16, panel.clr.shape[1]):
        for p in range(panel.clr.shape[0]):
            hist = panel.clr[p, :o]
            ok = panel.obs[p, :o]
            if not panel.obs[p, o]:
                continue
            z = hist[ok]
            e_p.append(np.mean((z[-1] - panel.clr[p, o]) ** 2))
            e_e.append(np.mean((ewma(z, 1) - panel.clr[p, o]) ** 2))
    return float(np.mean(e_p) / np.mean(e_e))


def population_filter(setting: str, h: int, L: int = 12, W: int = 3000, G: int = 200, seed: int = 999) -> np.ndarray:
    """Best linear predictor of x[t+h-1] from the last L observed weeks, fitted on a long noise-free-of-
    missingness simulation of the same process (per-series z-scored). Returns (L,) lag coefficients,
    oldest lag first, to compare with a model's effective linear filter."""
    panel, _ = make_toy(setting, seed, W=W, G=G, miss=0.0)
    x = panel.clr
    x = (x - x.mean(axis=1, keepdims=True)) / x.std(axis=1, keepdims=True)
    rows = range(L, W - h + 1)
    X = np.concatenate([np.moveaxis(x[:, t - L:t], 1, 2).reshape(-1, L) for t in rows])
    y = np.concatenate([x[:, t + h - 1].reshape(-1) for t in rows])
    coef, *_ = np.linalg.lstsq(np.c_[X, np.ones(len(X))], y, rcond=None)
    return coef[:-1]
