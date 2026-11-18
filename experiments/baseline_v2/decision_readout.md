# baseline_v2 — decision readout

Preregistration: `docs/decisions/002-baseline-v2-tx-preregistration.md` (accepted in commit `adbdca3`,
before any result). Run: SLURM job 16459815, commit `e87a6e6`, RTX A5000, 6 min 31 s.
Every number below comes from `tables/*.csv`. Figures: `figures/`, notebook `notebooks/03_baseline_v2.ipynb`.

Data: 2022–23 = 10 plants × 40 weeks, 1,154 genera; 2024 = 21 plants × 22 weeks, 1,478 genera.
Foundation models were run on the 500 most abundant genera of each campaign.

One earlier submission (job 16459754) was cancelled before producing results: its node's GPU failed
and the run would have fallen back to CPU. Its outputs were deleted; the job script now fails fast
without CUDA.

## 1. Preregistered rule (h = 1, reference `ewma`)

Source: `tables/decision.csv`. Skill = 1 − MSE/MSE_ewma; CI = block bootstrap over origins and plants.

| campaign | group | model | skill [95% CI] | win | shuffle / train_mean | (a) | (b) | (c) |
|---|---|---|---|---|---|---|---|---|
| 2022–23 | P | shrunk_ewma | −0.003 [−0.038, 0.027] | 46% | −0.260 / −0.256 | ✗ | ✗ | ✓ |
| 2022–23 | P | pooled_ar2_genus | −0.040 [−0.095, 0.005] | 25% | −0.251 / −0.256 | ✗ | ✗ | ✓ |
| 2022–23 | P | pooled_ar2_global | −0.041 [−0.088, 0.005] | 33% | −0.247 / −0.256 | ✗ | ✗ | ✓ |
| 2022–23 | X | cross_ar1 | −0.019 [−0.065, 0.025] | 29% | −0.251 / −0.256 | ✗ | ✗ | ✓ |
| 2022–23 | F | chronos_bolt (500 genera) | −0.053 [−0.104, −0.000] | 25% | −0.594 / −0.389 | ✗ | ✗ | ✗ |
| 2022–23 | F | chronos2_cov (500 genera) | −0.014 [−0.058, 0.029] | 46% | −0.500 / −0.389 | ✗ | ✗ | ✗ |
| 2024 | P | shrunk_ewma | +0.012 [−0.010, 0.040] | 67% | −0.096 / −0.083 | ✗ | ✗ | ✓ |
| 2024 | P | pooled_ar2_genus | −0.001 [−0.054, 0.057] | 50% | −0.088 / −0.083 | ✗ | ✗ | ✓ |
| 2024 | P | pooled_ar2_global | −0.014 [−0.070, 0.048] | 42% | −0.099 / −0.083 | ✗ | ✗ | ✓ |
| 2024 | X | cross_ar1 | +0.010 [−0.044, 0.066] | 50% | −0.080 / −0.083 | ✗ | ✗ | ✓ |
| 2024 | F | chronos_bolt (500 genera) | −0.080 [−0.223, 0.045] | 17% | −0.287 / −0.131 | ✗ | ✗ | ✗ |
| 2024 | F | chronos2_cov (500 genera) | −0.073 [−0.196, −0.008] | 25% | −0.202 / −0.131 | ✗ | ✗ | ✗ |

Cross-plant gain (`cross_ar1` vs `pooled_ar2_genus`): +0.020 (wins 83% of origins) in 2022–23,
+0.011 (92%) in 2024. Both are below the preregistered 0.03.

**Verdict: NO SIGNAL.** No pooled (P), cross-plant (X) or zero-shot foundation (F) model beats EWMA
in either campaign. Under ADR-002, a trained deep model (ADR-003) is not justified on this data.

## 2. Context (`tables/summary.csv`, h = 1, all genera unless noted)

| model | skill vs EWMA, 2022–23 | 2024 |
|---|---|---|
| persistence | −0.444 | −0.410 |
| train_mean | −0.256 | −0.083 |
| rolling_mean_4 | −0.033 | −0.049 |
| rolling_mean_8 | −0.029 | −0.032 |
| mean_revert_taxon | −0.045 | −0.050 |
| ridge_ar1 / ridge_ar2 | −0.099 / −0.085 | −0.062 / −0.059 |

1. **As on NHV, a single week is mostly noise.** Persistence is 41–44% worse than EWMA in both campaigns.
2. **EWMA is the best per-plant model.** Every per-plant model that fits dynamics (AR, mean reversion)
   is worse than EWMA.
3. **Pooling ties EWMA, it does not beat it.** `shrunk_ewma` is the only model at or above EWMA in both
   campaigns (−0.003 / +0.012), with CIs spanning 0.
4. **Cross-plant information is real but tiny.** Adding other plants' current values improves the
   pooled AR in most weeks (83–100% win rate across horizons), by 1–3%.
   Exploratory: Chronos-2 with all plants in context beats univariate Chronos-Bolt by 0.7–5.7%.
   Neither reaches EWMA.
5. **Zero-shot foundation models do not help** on 20–40-point series: −5% / −8% (Bolt), −1% / −7% (Chronos-2).
   Given a time-shuffled history they fall below the train mean, i.e. they extrapolate the last values.
6. **Horizons** (`figures/02_skill_vs_horizon.png`): nothing changes the picture at h = 2 or 4.
   `shrunk_ewma` reaches +0.015 / +0.019 at h = 4, still inside noise.
7. **Intervals** (`tables/coverage.csv`): historical-innovation 90% intervals cover 0.77–0.88, under-covering more as h grows.
8. **Community level** (`tables/community.csv`): EWMA has the lowest Aitchison distance in 2022–23
   (28.76; persistence 34.65), and `shrunk_ewma` the lowest in 2024 (31.04 vs EWMA 31.19).

## 3. Not done

The **cross-campaign transfer test** listed in ADR-002 as secondary (fit on 2022–23, evaluate on 2024)
was not implemented in the run script. It does not enter the decision. It can be run as a follow-up if wanted.

## 4. Answer to the ADR-002 question

Multi-site data adds very little: pooling across 10–21 plants and seeing other plants' current values
give at most 1–2%, and neither lets any model beat a per-plant EWMA. Together with baseline_v1 (NHV),
neither single-site nor multi-site wastewater genus data show predictable signal beyond smoothing the
recent level. Following ADR-002, the next step is the NHV + TX predictability write-up, or new data
(longer series, denser sampling, untargeted sequencing), not a trained deep model on this data.
