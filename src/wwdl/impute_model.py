"""Graph transformer for imputation / nowcast (ADR-006): anchored on ridge_combo, residual gated from 0.

One graph per (hidden cell, genus); nodes = plants; node input = that plant's window of +-6 weeks around the
target week ([value, visible flag]); one node is flagged as the target.
"""

from __future__ import annotations

import numpy as np
import torch
import torch.nn as nn

from .gt_model import GraphBiasAttention

HALF = 6  # window = t-6 .. t+6


def windows(z: np.ndarray, vis: np.ndarray, t: int) -> np.ndarray:
    """(G, P, 2*HALF+1, 2) [value (0 if not visible), visible flag] around week t."""
    P, W, G = z.shape
    L = 2 * HALF + 1
    out = np.zeros((P, L, G, 2), np.float32)
    for j, w in enumerate(range(t - HALF, t + HALF + 1)):
        if 0 <= w < W:
            m = vis[:, w]
            out[m, j, :, 0] = np.nan_to_num(z[m, w])
            out[m, j, :, 1] = 1.0
    return np.transpose(out, (2, 0, 1, 3))


class ImputeGT(nn.Module):
    def __init__(self, n_plants: int, d: int = 32, heads: int = 4, dropout: float = 0.1):
        super().__init__()
        L = 2 * HALF + 1
        self.inp = nn.Linear(2, d)
        self.lag = nn.Parameter(torch.randn(L, d) * 0.02)
        self.temporal = nn.TransformerEncoderLayer(d, heads, 2 * d, dropout, batch_first=True, norm_first=True)
        self.plant = nn.Embedding(n_plants, 8)
        self.role = nn.Embedding(2, 8)  # 0 = context plant, 1 = target plant
        self.node = nn.Sequential(nn.Linear(2 * d + 16, d), nn.GELU(), nn.LayerNorm(d))
        self.space = GraphBiasAttention(d, heads, True, dropout)
        self.head = nn.Sequential(nn.Linear(d, d), nn.GELU(), nn.Linear(d, 1))
        self.gate = nn.Parameter(torch.zeros(1))  # untrained model == anchor

    def forward(self, x, target, node_mask, same, near, anchor):
        """x (B,P,L,2), target (B,) plant index, node_mask (B,P), same/near (P,P), anchor (B,) -> (B,) estimate."""
        B, P, L, _ = x.shape
        t = self.temporal(self.inp(x.reshape(B * P, L, 2)) + self.lag)
        pooled = torch.cat([t.mean(1), t[:, HALF]], dim=-1).reshape(B, P, -1)
        ids = torch.arange(P, device=x.device).expand(B, P)
        role = (ids == target[:, None]).long()
        h = self.node(torch.cat([pooled, self.plant(ids), self.role(role)], dim=-1))
        h = self.space(h, node_mask, same, near)
        out = self.head(h[torch.arange(B, device=x.device), target])[:, 0]
        return anchor + self.gate * out
