# baseline_v1 — decision readout

Preregistration: `docs/decisions/001-baseline-preregistration.md` (commit `eebbdfe`, before any result).
Data: primary taxon set = 10,230 taxa (prevalence ≥ 50% in weeks 0–19), T = 42, CLR space.
Every number below comes from `tables/primary_*.csv`. Figures: `figures/`, notebook `notebooks/01_baseline_v1.ipynb`.

Two earlier runs had bugs and their outputs were deleted: (1) a crash at h=4 because the
inner λ-selection window was too short; (2) NaN in the env models because `Temperature_min`
is missing at week 34 (now forward-filled). Only the run after both fixes is reported.

## 1. Preregistered rule (h = 1, subset `all`, reference `rolling_mean_4`)

Source: `tables/primary_decision.csv`.

| model (non-trivial) | (a) skill > 0.05 | (b) win ≥ 70% | (c) shuffle skill in ±0.05 |
|---|---|---|---|
| mean_revert_taxon | **0.064 ✓** | **72.7% ✓** | −0.133 ✗ |
| ridge_ar2 | 0.048 ✗ | 59.1% ✗ | — |
| ridge_ar1 | 0.035 ✗ | 54.5% ✗ | −0.112 ✗ |
| pca_var4 | 0.026 ✗ | 59.1% ✗ | −0.232 ✗ |
| ridge_ar3 | 0.019 ✗ | 50.0% ✗ | — |
| mean_revert_shared | 0.007 ✗ | 54.5% ✗ | — |
| pca_var2 | 0.006 ✗ | 59.1% ✗ | — |
| pls_var | 0.002 ✗ | 45.5% ✗ | −0.205 ✗ |
| ridge_ar1_env_lag | 0.000 ✗ | 40.9% ✗ | — |
| pca_var8 | −0.274 ✗ | 27.3% ✗ | — |

**Verdict under the rule as written: NO SIGNAL.** No non-trivial model passes (a), (b) and (c) together.

### A flaw in criterion (c), recorded but not acted on

Shuffling the training window destroys *recency*, so a shuffled model collapses to the
train mean: shuffled skill (−0.11 to −0.23) ≈ `train_mean` skill (−0.108). Criterion (c)
compared shuffled skill with 0 relative to `rolling_mean_4`, which itself uses recency,
so (c) could never pass for any model. The correct null would be "shuffled ≈ train_mean".
Under that corrected (c), `mean_revert_taxon` would pass.

**The conclusion does not depend on this.** Even if (c) is corrected, the best non-trivial
model (`mean_revert_taxon`, 0.064) does not beat the best *trivial* smoother: `ewma` 0.068,
win rate 81.8%; `rolling_mean_8` 0.057. Per `docs/01_rules.md` rule 2 the gate is not
changed here; changing it needs a new ADR.

## 2. What the data look like (all from `tables/primary_summary.csv`, subset `all`)

| | h=1 | h=2 | h=4 | h=6 |
|---|---|---|---|---|
| persistence, skill vs rolling_mean_4 | −0.376 | −0.494 | −0.484 | −0.434 |
| train_mean | −0.108 | −0.060 | −0.036 | −0.001 |
| ewma | **0.068** | 0.048 | 0.036 | 0.045 |
| rolling_mean_8 | 0.057 | **0.058** | 0.032 | 0.042 |
| mean_revert_taxon | 0.064 | 0.033 | 0.000 | 0.013 |
| ridge_ar2 | 0.048 | 0.027 | 0.011 | 0.026 |
| pca_var4 | 0.026 | 0.010 | −0.069 | −0.176 |
| pls_var | 0.002 | 0.027 | −0.013 | −0.126 |
| ridge_ar1_env_lag | 0.000 | 0.022 | 0.034 | 0.044 |
| ridge_ar1_env_oracle (upper bound) | −0.016 | 0.006 | 0.006 | 0.028 |

1. **A single week is mostly noise.** Persistence is 38–49% worse than a 4-week mean at
   every horizon. Week-to-week fluctuation is mostly something that averaging removes,
   i.e. measurement/sampling noise around a slowly moving level.
2. **Best forecast = a smoothed recent level; nothing beats it.** EWMA and an 8-week mean
   are best or tied at every horizon. Skill does not decay with horizon (0.04–0.07 from h=1
   to h=6), which is what "slow level + noise, no short-term dynamics" predicts.
3. **No cross-taxon (low-rank) signal.** PCA/PLS factor VAR add nothing at h=1 and get
   worse with horizon; `pca_var8` overfits badly (−0.27 to −0.99).
4. **Environment covariates add nothing, even with oracle future values.** Oracle env
   skill is −0.016 at h=1 and below lagged env at every h. This settles the open item from
   the previous repos (`docs/00_lessons_from_four_repos.md` §2.8), now on a leakage-free protocol.
5. **No subset hides a signal.** At h=1, skill of the best non-trivial model in
   `top500_variance` 0.034, `top500_spike` 0.075 (ewma 0.069), `active` 0.041 (ewma 0.065).
   The pattern matches `all`.
6. **Per-taxon view** (`tables/primary_per_taxon_r2_h1.csv`, R² vs rolling_mean_4):
   `mean_revert_taxon` median +0.064, 62% of taxa > 0; `ewma` +0.059, 75% > 0. Gains are
   small and spread over many taxa; there is no subgroup with large R².
7. **Intervals** (`tables/primary_coverage.csv`): historical-innovation 90% intervals cover
   0.85–0.87 (ridge_ar1) and 0.84–0.86 (mean_revert_taxon) — slightly under-covering, no worse.

## 3. One observation worth following up (not part of the preregistered question)

In the multi-horizon trajectory figure (`figures/traj_fans.png`), many high-variance taxa
sit at a high level in weeks 0–9 and drop sharply around week 10 (2022-11-16). Fraction of
primary taxa whose mean shifts by > 1 train-SD: weeks 0–9 → 10–19 = 30.5%; 10–19 → 20–29 =
15.7%; 20–29 → 30–41 = 15.1%. Mean-reversion models revert toward a train mean that still
contains the pre-week-10 level, which is why their paths overshoot upward in that figure.
Whether this is seasonal, a process change at the plant, or a sequencing batch effect is
unknown. Library size shows no break at week 10 (1.1–5.4 M reads, weeks 0–14).

## 4. Answer to the ADR-001 question

On New Haven single-site 42-week data, with the available covariates, there is **no
predictable signal beyond smoothing the recent level**. The ceiling for any model,
including deep ones, is the gap between a 4-week mean and EWMA: about 7% MSE. That is not
enough signal to justify a deep forecasting model on this dataset.

Per ADR-001 the next ADR has to choose between (i) a characterization / negative-result
write-up, and (ii) different data (multi-site or a long longitudinal series). Changing the
model architecture is not an allowed response.
