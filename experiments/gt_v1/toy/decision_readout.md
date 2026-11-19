# gt_v1 toy gate — decision readout

Preregistration: `docs/decisions/004-spatiotemporal-graph-transformer.md` (commit `a04c2a4`).
Run: SLURM array 16466121 (12 tasks, commit `ac68c04`, 12–21 min each). Tables: `tables/toy_{skill,filters,gates}.csv`.
Synthetic panels: 10 plants in 2 cities × 40 weeks × 300 genera, 15% missing, noise calibrated so that
persistence is 1.37–1.45× worse than EWMA (as on NHV / TX). 12 origins × 3 data seeds × 3 model seeds per variant.

## 1. Gates (h = 1, mean over 3 data seeds)

| gate | requirement | result | passed |
|---|---|---|---|
| T1 | best variant ≥ 50% of oracle skill (temporal / cross / both) | −0.128 / −0.165 / −0.078 vs thresholds 0.177 / 0.186 / 0.220 | ✗ |
| T2 | on `null`, no variant gains > 0.01 or loses > 0.05 vs EWMA | all variants −0.219 to −0.229 | ✗ |
| T3 | effective filter of the best `temporal` variant correlates r ≥ 0.8 with the true one | r = 0.960 | ✓ |
| T4 | on `cross`, a spatial variant beats `gt_temporal` and is ≥ `cross_ar1` − 0.01 | best spatial −0.165 vs gt_temporal −0.167, cross_ar1 −0.029 | ✗ |

**Verdict: the toy gate FAILS (T1, T2, T4).** Per ADR-004 the real-data step does not run.

Skill vs EWMA at h = 1 (`tables/toy_skill.csv`):

| model | null | temporal | cross | both |
|---|---|---|---|---|
| oracle (knows the noise-free process) | 0.247 | 0.355 | 0.372 | 0.441 |
| shrunk_ewma | 0.001 | 0.010 | 0.014 | 0.028 |
| cross_ar1 | −0.088 | −0.001 | −0.029 | 0.037 |
| gt_temporal | −0.219 | −0.129 | −0.167 | −0.087 |
| gt_spatial | −0.220 | −0.128 | −0.167 | −0.080 |
| gt_graph | −0.219 | −0.129 | −0.165 | −0.078 |
| gt_graph_tax | −0.229 | −0.135 | −0.181 | −0.105 |

## 2. Why it fails (diagnostics run after the gate, not part of the decision)

1. **The model learns the right shape but makes corrections that are far too large.** Its effective linear filter
   matches the true filter (T3, r = 0.96), but its correction to EWMA has an RMS of 0.6–1.1 (z units), as large as the
   oracle's correction, while correlating only 0.2–0.37 with it. Under squared error, corrections that noisy should be
   shrunk by ~3×; the network does not shrink them.
2. **Too little data per fit.** Skill rises steadily with the number of training weeks, from −0.57 at origin 16 to
   −0.03 to −0.10 at origin 38 (`gt_temporal`, mean over seeds).
3. **Even with the best possible shrinkage the gain would be small.** Scaling each variant's correction by the factor
   that is optimal *in hindsight* (chosen using the answers, so an upper bound only) gives skill 0.014 (null), 0.037
   (temporal), 0.027–0.033 (cross), 0.054–0.057 (both).
4. **The spatial part adds almost nothing at this size.** `gt_graph` ≈ `gt_temporal` in every setting, before and after
   shrinkage.
5. **The achievable ceiling is low because of the noise, not the model.** The best linear predictor of each series from
   its own 12 weeks, *with the generating process known exactly* (`wwdl.toy_panel.population_filter`), beats EWMA by only
   0.016 / 0.060 / 0.035 / 0.074 (null / temporal / cross / both).

## 3. A flaw in gate T1, recorded but not acted on

T1 compared the model with an oracle that knows the noise-free latent state. No model that sees only noisy observations
can reach 50% of that: even the known-process linear predictor reaches 0.060 of the oracle's 0.355 in `temporal`
(17%). T1 should have been defined relative to an observation-based ceiling. This does not rescue the verdict: T2 and T4
fail independently of it, and T2 shows the model is actively harmful (−22%) when there is nothing to learn.

## 4. Conclusion

At TX data size and noise, the spatio-temporal graph transformer recognises the temporal pattern (correct filter shape)
but cannot estimate it precisely enough: its forecasts are 8–23% worse than EWMA even when learnable structure exists,
and the most any correction could gain is a few per cent. Together with baseline_v1/v2 this points to signal-to-noise
and series length, not architecture, as the limit. A follow-up model would need built-in shrinkage of its correction
(and a T1 defined against an observation-based ceiling) in a new ADR, tested on fresh toy seeds.
