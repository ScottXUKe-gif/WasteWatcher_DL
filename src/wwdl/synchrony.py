"""ADR-012 C: per-genus borrowing gain (ridge_combo vs local_level), taxon groups, abundance-stratified differences."""

from __future__ import annotations

import numpy as np
import pandas as pd

PHAGE_CLASSES = ("Caudoviricetes", "Leviviricetes", "Microviricetes", "Faserviricetes", "Tectiliviricetes",
                 "Vidaverviricetes")
GROUPS = ["Bacteria", "Archaea", "Eukaryota", "Phage", "Human-virus panel", "Other virus"]


def taxon_group(tax, virus_panel):
    """Group per genus row of a taxonomy table (columns domain, class, genus)."""
    dom, cls, gen = tax.domain.astype(str), tax["class"].astype(str), tax.genus.astype(str)
    out = np.where(dom.isin(["Bacteria", "Archaea", "Eukaryota"]), dom,
                   np.where(gen.isin(virus_panel), "Human-virus panel",
                            np.where(cls.isin(PHAGE_CLASSES), "Phage", "Other virus")))
    return pd.Series(out, index=tax.index)


def borrowing_gain(d, task, folds, a="ridge_combo", ref="local_level"):
    """Per genus: SSE of a and ref over all hidden cells of all folds (fold z scale), and b = 1 - SSE_a / SSE_ref."""
    sa = sr = n = 0
    for k in range(folds):
        y = d[f"{task}_{k}_truth"]
        ok, yy = np.isfinite(y), np.nan_to_num(y)
        sa = sa + np.where(ok, (d[f"{task}_{k}_pred__{a}"] - yy) ** 2, 0).sum(0)
        sr = sr + np.where(ok, (d[f"{task}_{k}_pred__{ref}"] - yy) ** 2, 0).sum(0)
        n = n + ok.sum(0)
    return pd.DataFrame(dict(sse_a=sa, sse_ref=sr, n=n, b=1 - sa / sr))


def stratified_diff(df, group, base="Bacteria", B=2000, seed=0):
    """Sum_q w_q (mean b of group in q - mean b of base in q), w_q prop. to the group's count in q; genus bootstrap
    within (quintile, group). df columns: b, tier, group."""
    rng = np.random.default_rng(seed)
    qs = [q for q in sorted(df.tier.unique()) if ((df.tier == q) & (df.group == group)).any()
          and ((df.tier == q) & (df.group == base)).any()]
    g = {q: df.b[(df.tier == q) & (df.group == group)].to_numpy() for q in qs}
    r = {q: df.b[(df.tier == q) & (df.group == base)].to_numpy() for q in qs}
    w = np.array([len(g[q]) for q in qs], float)
    w /= w.sum()
    point = float(sum(wq * (g[q].mean() - r[q].mean()) for wq, q in zip(w, qs)))
    bs = np.zeros(B)
    for q, wq in zip(qs, w):
        bs += wq * (g[q][rng.integers(0, len(g[q]), (B, len(g[q])))].mean(1)
                    - r[q][rng.integers(0, len(r[q]), (B, len(r[q])))].mean(1))
    return point, *np.quantile(bs, [0.025, 0.975]), int(sum(len(g[q]) for q in qs))
