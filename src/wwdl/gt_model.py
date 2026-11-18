"""Spatio-temporal graph transformer (ADR-004): temporal attention per node, then graph attention."""

from __future__ import annotations

import torch
import torch.nn as nn

QUANTILES = (0.1, 0.5, 0.9)


class GraphBiasAttention(nn.Module):
    """Multi-head attention over plants with an additive bias w1[h]*same_city + w2[h]*exp(-dist/100km)."""

    def __init__(self, d: int, heads: int, use_bias: bool, dropout: float):
        super().__init__()
        self.heads, self.use_bias = heads, use_bias
        self.attn = nn.MultiheadAttention(d, heads, dropout=dropout, batch_first=True)
        self.w = nn.Parameter(torch.zeros(heads, 2))
        self.norm1, self.norm2 = nn.LayerNorm(d), nn.LayerNorm(d)
        self.ff = nn.Sequential(nn.Linear(d, 2 * d), nn.GELU(), nn.Dropout(dropout), nn.Linear(2 * d, d))

    def forward(self, h, node_mask, same, near):
        B, P, _ = h.shape
        bias = torch.zeros(B, self.heads, P, P, device=h.device)
        if self.use_bias:
            bias = bias + self.w[:, 0, None, None] * same + self.w[:, 1, None, None] * near
        bias = bias.masked_fill(~node_mask[:, None, None, :], float("-inf"))
        a, w = self.attn(h, h, h, attn_mask=bias.reshape(B * self.heads, P, P), need_weights=True,
                         average_attn_weights=True)
        h = self.norm1(h + a)
        self.last_weights = w.detach()
        return self.norm2(h + self.ff(h))


class STGraphTransformer(nn.Module):
    def __init__(self, n_plants: int, L: int = 12, d: int = 32, heads: int = 4, spatial: bool = True,
                 graph_bias: bool = True, tax_sizes: tuple[int, ...] | None = None, dropout: float = 0.1,
                 n_horizons: int = 1):
        super().__init__()
        self.spatial = spatial
        self.inp = nn.Linear(2, d)
        self.lag = nn.Parameter(torch.randn(L, d) * 0.02)
        self.temporal = nn.TransformerEncoderLayer(d, heads, 2 * d, dropout, batch_first=True, norm_first=True)
        self.plant = nn.Embedding(n_plants, 8)
        self.node = nn.Sequential(nn.Linear(2 * d + 8 + 1, d), nn.GELU(), nn.LayerNorm(d))
        self.tax = nn.ModuleList([nn.Embedding(n + 1, d) for n in tax_sizes]) if tax_sizes else None
        self.space = GraphBiasAttention(d, heads, graph_bias, dropout) if spatial else None
        self.H = n_horizons
        self.mean_head = nn.Linear(d, n_horizons)
        self.q_head = nn.Linear(d, n_horizons * len(QUANTILES))

    def forward(self, x, level, node_mask, same, near, tax=None):
        """x (B,P,L,2), level (B,P), node_mask (B,P) bool, same/near (P,P), tax (B,R) -> mean (B,P,H), q (B,P,H,3)."""
        B, P, L, _ = x.shape
        t = self.inp(x.reshape(B * P, L, 2)) + self.lag
        t = self.temporal(t)
        self.last_temporal = t.detach()
        pooled = torch.cat([t.mean(1), t[:, -1]], dim=-1).reshape(B, P, -1)
        ids = torch.arange(P, device=x.device).expand(B, P)
        h = self.node(torch.cat([pooled, self.plant(ids), level[..., None]], dim=-1))
        if self.tax is not None and tax is not None:
            h = h + sum(emb(tax[:, r]) for r, emb in enumerate(self.tax))[:, None, :]
        if self.space is not None:
            h = self.space(h, node_mask, same, near)
        return self.mean_head(h), self.q_head(h).reshape(B, P, self.H, len(QUANTILES))


VARIANTS = {
    "gt_temporal": dict(spatial=False, graph_bias=False, taxonomy=False),
    "gt_spatial": dict(spatial=True, graph_bias=False, taxonomy=False),
    "gt_graph": dict(spatial=True, graph_bias=True, taxonomy=False),
    "gt_graph_tax": dict(spatial=True, graph_bias=True, taxonomy=True),
}
