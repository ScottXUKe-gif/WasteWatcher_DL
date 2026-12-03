"""One fold of the imputation / nowcast experiment (ADR-006): simple estimates, ridge_combo, gt_impute."""

from __future__ import annotations

from contextlib import nullcontext

import numpy as np
import torch

from .impute_baselines import features, fit_ridge
from .impute_data import Fold, holdout_cells, loo_view, nowcast_ok, task_visibility
from .impute_model import ImputeGT, windows

SIMPLE = ["plant_mean", "ewma", "interp", "local_level", "city", "state"]
MAX_SEQ = 32768  # sequences (graphs x plants) per forward pass; CUDA grid limit is 65,535


def _view(fold: Fold, p, t, loo):
    """Training targets (loo=True) see p's row normalised without week t, as a test cell does (ADR-006a)."""
    return loo_view(fold, p, t) if loo else nullcontext(fold.truth[p, t])


def _cell_set(fold: Fold, cities, cells, task, loo=False):
    """Features, simple estimates and truth for a list of (p, t) cells under the task's visibility."""
    X, est, y, vis = [], {k: [] for k in SIMPLE}, [], []
    for p, t in cells:
        v = task_visibility(fold.visible, p, t, task)
        with _view(fold, p, t, loo) as target:
            f, e = features(fold.z, v, cities, p, t, task)
        X.append(f); y.append(target); vis.append(v)
        for k in SIMPLE:
            est[k].append(e[k])
    return np.stack(X), {k: np.stack(a) for k, a in est.items()}, np.stack(y), vis


def _batches(fold, cells, vis, anchors, genera_idx, loo=False):
    """Graph tensors for (cell, genus) pairs: x (B,P,L,2), target (B,), node mask (B,P), anchor (B,)."""
    xs, tg, nm, an = [], [], [], []
    for i, (p, t) in enumerate(cells):
        with _view(fold, p, t, loo):
            w = windows(fold.z, vis[i], t)[genera_idx[i]]  # (g, P, L, 2)
        xs.append(w); tg.append(np.full(len(w), p)); an.append(anchors[i, genera_idx[i]])
        mask = vis[i].any(axis=1).copy(); mask[p] = True
        nm.append(np.broadcast_to(mask, (len(w), len(mask))))
    return np.concatenate(xs), np.concatenate(tg), np.concatenate(nm), np.concatenate(an).astype(np.float32)


def train_gt(fold, cells, vis, anchors, truth, same, dist, seed, device, genera_per_cell=128,
             max_epochs=40, patience=5, lr=1e-3, wd=1e-2):
    rng = np.random.default_rng(seed); torch.manual_seed(seed)
    P, G = fold.z.shape[0], fold.z.shape[2]
    model = ImputeGT(P).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=wd)
    T = lambda a, dt=torch.float32: torch.as_tensor(a, dtype=dt, device=device)  # noqa: E731
    S, N = T(same), torch.exp(-T(dist) / 100.0)
    order = rng.permutation(len(cells)); n_val = max(1, len(cells) // 10)
    va, tr = order[:n_val], order[n_val:]
    vg = [np.arange(G)] * n_val
    xv, tv, mv, av = _batches(fold, cells[va], [vis[i] for i in va], anchors[va], vg, loo=True)
    yv = np.concatenate([truth[i] for i in va]).astype(np.float32)
    ok = np.isfinite(yv)
    best, state, bad = np.inf, None, 0
    for _ in range(max_epochs):
        model.train()
        gi = [rng.choice(G, min(genera_per_cell, G), replace=False) for _ in tr]
        xb, tb, mb, ab = _batches(fold, cells[tr], [vis[i] for i in tr], anchors[tr], gi, loo=True)
        yb = np.concatenate([truth[i][g] for i, g in zip(tr, gi)]).astype(np.float32)
        perm = rng.permutation(len(yb))
        for s in range(0, len(perm), 512):
            b = perm[s:s + 512]; okb = np.isfinite(yb[b])
            pred = model(T(xb[b]), T(tb[b], torch.long), T(mb[b], torch.bool), S, N, T(ab[b]))
            loss = ((pred - T(np.nan_to_num(yb[b]))) ** 2 * T(okb)).sum() / max(okb.sum(), 1)
            opt.zero_grad(); loss.backward(); opt.step()
        model.eval()
        with torch.no_grad():
            ch = max(1, MAX_SEQ // P)  # graphs per chunk so that graphs x plants stays under the CUDA grid limit
            pv = torch.cat([model(T(xv[s:s + ch]), T(tv[s:s + ch], torch.long), T(mv[s:s + ch], torch.bool), S, N,
                                  T(av[s:s + ch])) for s in range(0, len(av), ch)]).cpu().numpy()
        v = float(np.mean((pv[ok] - yv[ok]) ** 2))
        if v < best - 1e-6:
            best, bad, state = v, 0, {k: x.clone() for k, x in model.state_dict().items()}
        else:
            bad += 1
            if bad >= patience:
                break
    model.load_state_dict(state)
    return model.eval()


@torch.no_grad()
def predict_gt(model, fold, cells, vis, anchors, same, dist, device):
    G = fold.z.shape[2]
    T = lambda a, dt=torch.float32: torch.as_tensor(a, dtype=dt, device=device)  # noqa: E731
    S, N = T(same), torch.exp(-T(dist) / 100.0)
    out = []
    for i, c in enumerate(cells):
        x, t, m, a = _batches(fold, cells[i:i + 1], [vis[i]], anchors[i:i + 1], [np.arange(G)])
        ch = max(1, MAX_SEQ // x.shape[1])
        out.append(torch.cat([model(T(x[s:s + ch]), T(t[s:s + ch], torch.long), T(m[s:s + ch], torch.bool), S, N,
                                    T(a[s:s + ch])) for s in range(0, len(a), ch)]).cpu().numpy())
    return np.stack(out)


def run_fold(fold: Fold, cities, same, dist, task, seeds, device, use_gt=True):
    """Returns dict method -> (n_test, G) estimates, truth (n_test, G), test cells (n_test, 2)."""
    test = fold.test[nowcast_ok(fold.visible, fold.test)] if task == "B" else fold.test
    pseudo = holdout_cells(fold.visible)  # visible cells used as training targets (each hidden in turn)
    Xtr, _, ytr, vtr = _cell_set(fold, cities, pseudo, task, loo=True)
    ok = np.isfinite(ytr)
    beta = fit_ridge(Xtr[ok], ytr[ok])
    Xte, est, yte, vte = _cell_set(fold, cities, test, task)
    preds = dict(est); preds["ridge_combo"] = Xte @ beta
    if use_gt:
        anc_tr = Xtr @ beta
        runs = [predict_gt(train_gt(fold, pseudo, vtr, anc_tr, ytr, same, dist, s, device), fold, test, vte,
                           preds["ridge_combo"], same, dist, device) for s in seeds]
        preds["gt_impute"] = np.mean(runs, axis=0)
    return preds, yte, test, beta
