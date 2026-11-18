"""Fit / predict for the graph transformer, with early stopping on the latest inner origin."""

from __future__ import annotations

import numpy as np
import torch

from .gt_data import Examples
from .gt_model import QUANTILES, VARIANTS, STGraphTransformer


def _pinball(q, y, mask):
    taus = torch.tensor(QUANTILES, device=q.device)
    e = y[..., None] - q  # (B,P,H,3)
    loss = torch.maximum(taus * e, (taus - 1) * e).mean(-1)
    return (loss * mask).sum() / mask.sum().clamp(min=1)


def _batches(n, bs, rng):
    idx = rng.permutation(n)
    return [idx[i:i + bs] for i in range(0, n, bs)]


class Fitter:
    def __init__(self, variant: str, n_plants: int, same, dist, tax_ids=None, device="cuda",
                 max_epochs=60, patience=8, batch=256, lr=1e-3, wd=1e-2, n_horizons=1):
        self.cfg = VARIANTS[variant]
        self.device = device
        self.same = torch.tensor(same, device=device)
        self.near = torch.exp(-torch.tensor(dist, device=device) / 100.0)
        self.tax = torch.tensor(tax_ids, device=device) if (tax_ids is not None and self.cfg["taxonomy"]) else None
        self.kw = dict(n_plants=n_plants, spatial=self.cfg["spatial"], graph_bias=self.cfg["graph_bias"],
                       tax_sizes=tuple(int(v) for v in tax_ids.max(0)) if self.tax is not None else None,
                       n_horizons=n_horizons)
        self.max_epochs, self.patience, self.batch, self.lr, self.wd = max_epochs, patience, batch, lr, wd

    def _t(self, a, dtype=torch.float32):
        return torch.as_tensor(a, dtype=dtype, device=self.device)

    def _forward(self, model, ex: Examples, idx, node_mask):
        tax = self.tax[ex.genus[idx]] if self.tax is not None else None
        return model(self._t(ex.x[idx]), self._t(ex.level[idx]), node_mask, self.same, self.near, tax)

    def _loss(self, model, ex, idx, node_mask):
        mean, q = self._forward(model, ex, idx, node_mask)
        y, m = self._t(ex.y[idx]), self._t(ex.mask[idx])
        mse = (((mean - y) ** 2) * m).sum() / m.sum().clamp(min=1)
        return mse + _pinball(q, y, m), mse

    def fit(self, ex: Examples, usable: np.ndarray, seed: int):
        torch.manual_seed(seed)
        rng = np.random.default_rng(seed)
        model = STGraphTransformer(**self.kw).to(self.device)
        opt = torch.optim.AdamW(model.parameters(), lr=self.lr, weight_decay=self.wd)
        # early stopping on the 3 most recent inner origins (all supervised horizons count)
        last = ex.origin.max()
        tr, va = np.flatnonzero(ex.origin <= last - 3), np.flatnonzero(ex.origin > last - 3)
        if len(tr) == 0:  # only one inner origin: train on it, no early stopping
            tr, va = va, None
        nm = self._t(usable, torch.bool)
        best, best_state, bad = np.inf, None, 0
        for _ in range(self.max_epochs):
            model.train()
            for b in _batches(len(tr), self.batch, rng):
                idx = tr[b]
                loss, _ = self._loss(model, ex, idx, nm.expand(len(idx), -1))
                opt.zero_grad(); loss.backward(); opt.step()
            if va is None:
                continue
            model.eval()
            with torch.no_grad():
                _, v = self._loss(model, ex, va, nm.expand(len(va), -1))
            if v.item() < best - 1e-6:
                best, bad = v.item(), 0
                best_state = {k: t.clone() for k, t in model.state_dict().items()}
            else:
                bad += 1
                if bad >= self.patience:
                    break
        if best_state is not None:
            model.load_state_dict(best_state)
        return model.eval()

    @torch.no_grad()
    def predict(self, model, x, level, usable, genus_idx=None):
        """x (G,P,L,2), level (G,P) -> mean residual (G,P,H), quantiles (G,P,H,3)."""
        G = x.shape[0]
        nm = self._t(usable, torch.bool).expand(G, -1)
        tax = self.tax[genus_idx] if self.tax is not None else None
        mean, q = model(self._t(x), self._t(level), nm, self.same, self.near, tax)
        return mean.cpu().numpy(), q.cpu().numpy()


@torch.no_grad()
def inspect(fitter: Fitter, model, x, level, usable, same) -> dict:
    """What the model attends to at the outer origin (for the ADR-004 analysis).

    temporal_attn: (L,) attention of the most recent week over the L input weeks, mean over nodes/genera.
    same_city_attn: fraction of spatial attention mass on other plants of the same city (NaN if no spatial).
    bias_w: (heads, 2) learned graph-bias weights [same city, proximity] (zeros if unused).
    """
    G, P, L, _ = x.shape
    xt = fitter._t(x).reshape(G * P, L, 2)
    t = model.inp(xt) + model.lag
    n = model.temporal.norm1(t)
    _, w = model.temporal.self_attn(n, n, n, need_weights=True, average_attn_weights=True)  # (GP, L, L)
    out = dict(temporal_attn=w[:, -1].mean(0).cpu().numpy())
    fitter.predict(model, x, level, usable, np.arange(G))  # fills model.space.last_weights
    if model.space is not None:
        a = model.space.last_weights.mean(0).cpu().numpy()  # (P, P)
        u = np.asarray(usable)
        other_same = (np.asarray(same) > 0) & ~np.eye(P, dtype=bool)
        mass = (a * other_same)[u].sum(1) / np.maximum((a * ~np.eye(P, dtype=bool))[u].sum(1), 1e-9)
        out["same_city_attn"] = float(np.nanmean(np.where(other_same[u].any(1), mass, np.nan)))
        out["bias_w"] = model.space.w.detach().cpu().numpy()
    else:
        out["same_city_attn"], out["bias_w"] = np.nan, np.zeros((4, 2))
    return out
