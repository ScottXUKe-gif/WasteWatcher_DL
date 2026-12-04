"""ADR-009 probe A: residual MLP anchored on lin_ridge_z.

prediction = anchor + g * f([x, log10 D]); g is a scalar gate initialised at 0, so the untrained model is the
linear baseline. Training rows get out-of-fold anchors (inner plant groups) on freshly thinned inputs; the
validation rows (held-out training plants) get anchors from the ridge fitted on the remaining training plants.
"""

from __future__ import annotations

import numpy as np
import torch
from torch import nn

from . import lowdepth as L


class ResMLP(nn.Module):
    def __init__(self, d_in, d_out, hidden=512, dropout=0.1):
        super().__init__()
        self.f = nn.Sequential(nn.Linear(d_in, hidden), nn.GELU(), nn.Dropout(dropout),
                               nn.Linear(hidden, hidden), nn.GELU(), nn.Dropout(dropout), nn.Linear(hidden, d_out))
        self.gate = nn.Parameter(torch.zeros(1))

    def forward(self, x, anchor):
        return anchor + self.gate * self.f(x)


def depth_grid(lo, hi, n, test_depths):
    return np.unique(np.r_[np.logspace(np.log10(lo), np.log10(hi), n), test_depths])


class Trainer:
    """One fold: linear anchors per grid depth, then MLP training with early stopping on held-out plants."""

    def __init__(self, counts, keep, y, camp, plants, cfg, seed):
        self.counts, self.keep, self.y, self.camp, self.plants, self.cfg = counts, keep, y, camp, plants, cfg
        self.rng = np.random.default_rng(seed)
        self.dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
        torch.manual_seed(seed)

    def x(self, idx, depth, stored=False):
        t = (L.stored_thin(self.counts, idx, depth, self.cfg["thin_seed"]) if stored
             else L.thin(self.counts[idx], depth, self.rng))
        return L.inputs(t[:, self.keep], self.camp[idx], zeros=True)

    def fit(self, train_idx):
        c = self.cfg
        up = np.unique(self.plants[train_idx])
        val_p = self.rng.choice(up, max(2, int(round(c["val_plant_frac"] * len(up)))), replace=False)
        val = train_idx[np.isin(self.plants[train_idx], val_p)]
        fit = train_idx[~np.isin(self.plants[train_idx], val_p)]
        self.grid = depth_grid(c["train_depth_lo"], c["train_depth_hi"], c["n_grid"], c["depths"])
        self.lin = {}
        for d in self.grid:  # anchors: OOF for fit rows (inner groups), fit-plant model for validation rows
            self.lin[d] = L.fit_linear(self.x(fit, d, stored=True), self.y[fit], self.plants[fit], c["inner_folds"])
        grp = self.lin[self.grid[0]]["groups"]
        Xv = {d: self.x(val, d, stored=True) for d in c["depths"]}
        Av = {d: self.lin[d]["full"].predict(Xv[d]) for d in c["depths"]}
        sample = np.vstack([self.x(fit, d, stored=True) for d in c["depths"]])
        self.mu, self.sd = sample.mean(0), sample.std(0) + 1e-6
        G = self.y.shape[1]
        self.net = ResMLP(sample.shape[1] + 1, G, c["hidden"], c["dropout"]).to(self.dev)
        opt = torch.optim.AdamW(self.net.parameters(), lr=c["lr"], weight_decay=c["weight_decay"])
        best, best_state, wait = np.inf, None, 0
        for epoch in range(c["max_epochs"]):
            self.net.train()
            ds = self.rng.choice(self.grid, len(fit))
            X = np.zeros((len(fit), sample.shape[1])); A = np.zeros((len(fit), G))
            for d in np.unique(ds):
                s = ds == d
                X[s] = self.x(fit[s], d)
                for g in np.unique(grp[s]):
                    m = s & (grp == g)
                    A[m] = self.lin[d]["inner"][g].predict(X[m])
            perm = self.rng.permutation(len(fit))
            for b in range(0, len(fit), c["batch"]):
                i = perm[b:b + c["batch"]]
                loss = ((self.net(self._t(X[i], ds[i]), self._a(A[i])) - self._a(self.y[fit[i]])) ** 2).mean()
                opt.zero_grad(); loss.backward(); opt.step()
            v = np.mean([((self.predict_from(Xv[d], Av[d], d) - self.y[val]) ** 2).mean() for d in c["depths"]])
            if v < best - 1e-6:
                best, wait = v, 0
                best_state = {k: t.detach().clone() for k, t in self.net.state_dict().items()}
            else:
                wait += 1
                if wait >= c["patience"]:
                    break
        self.net.load_state_dict(best_state)
        self.epochs, self.best_val = epoch + 1, best
        return self

    def _t(self, X, ds):
        z = (X - self.mu) / self.sd
        return torch.tensor(np.hstack([z, np.log10(np.broadcast_to(ds, len(X)))[:, None]]), dtype=torch.float32, device=self.dev)

    def _a(self, A):
        return torch.tensor(A, dtype=torch.float32, device=self.dev)

    @torch.no_grad()
    def predict_from(self, X, anchor, depth):
        self.net.eval()
        return self.net(self._t(X, np.full(len(X), depth)), self._a(anchor)).cpu().numpy()
