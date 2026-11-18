# ADR-002: Baseline experiment `baseline_v2` on the Texas multi-plant data — preregistration

Status: **accepted** 2026-11-18 by the project lead, before any result exists.

## Question

On the Texas wastewater data (25 plants, 10 cities), is there predictable signal **beyond smoothing
the recent level**? Specifically, does information that the single-site NHV data could not offer help:

- **(P) pooling**: one model fit across plants instead of separately per plant;
- **(X) cross-plant information**: other plants' current values (same city, and statewide) as inputs?

## Why

baseline_v1 (ADR-001) found nothing beyond EWMA / an 8-week mean on single-site NHV data
(`experiments/baseline_v1/decision_readout.md`). A deep model can only add value here through (P) or
(X). Both can be measured with linear models first. If neither helps, a deep model has nothing to learn.

## Data protocol

- Source: `data/raw/tx_bracken_genus_data.csv` + plant IDs from `data/raw/sra_metadata/ena_runs.tsv`
  (`wwdl.tx_data.attach_plants`). All three domains kept.
- **Unit = plant × week.** Dates map to calendar weeks (Mon–Sun). Several samples of one plant in one
  week are merged by summing counts (26 such plant-dates). Weeks without a sample are missing.
- **The two campaigns are separate experiments** (one year apart; campaign/batch explains ~37% of PC1
  variance in notebook 02). Plants with ≥ 15 sampled weeks in a campaign are included:
  2022–23 = 10 plants (El Paso 4, Houston 6); 2024 = 21 plants. The two Houston 2025-01 singletons are dropped.
- **Genus set** per campaign: prevalence ≥ 50% across all included plant-weeks of the first `min_train`
  weeks (fixed, no future information).
- Per plant-week: per-sample pseudocount CLR (as v1). Per (plant, genus) z-score fitted on that fold's
  training window only.
- **Missing weeks**: model inputs at or before the origin are forward-filled from the last observed week
  of the same plant (past only). Targets are evaluated only at observed plant-weeks.
- **Splits**: expanding window on the weekly grid, one origin per week, horizons h ∈ {1, 2, 4}.
  `min_train` = 16 weeks (2022–23, ~38-week grid) and 10 weeks (2024, ~22-week grid).

## Models

| Group | Model | Uses |
|---|---|---|
| Trivial | `persistence`, `train_mean`, `rolling_mean_4`, `rolling_mean_8`, `ewma` (α chosen on training origins only; equivalent to a local-level / ETS(A,N,N) point forecast) | own plant |
| Per-plant (as v1) | `mean_revert_taxon`, `ridge_ar1`, `ridge_ar2` | own plant |
| (P) Pooled | `shrunk_ewma`: plant EWMA level shrunk toward the city (or, for one-plant cities, statewide) EWMA level of the same genus, shrinkage weight by empirical Bayes from training residuals — the minimal pooling model the literature says must be beaten; `pooled_ar2_genus`: AR(2) coefficients per genus, shared across plants; `pooled_ar2_global`: one coefficient set for every plant × genus (Montero-Manso & Hyndman 2021) | all plants' histories for fitting |
| (X) Cross-plant | `cross_ar1`: pooled AR(1) + current mean of the *other* plants in the same city (leave-one-out; 0 if the city has one plant) + current statewide mean of all other plants | other plants at the origin |
| (F) Foundation, zero-shot | `chronos_bolt`: Chronos-Bolt-small, univariate per plant × genus on the forward-filled CLR history; `chronos2_cov`: Chronos-2 with the other plants' series of the same genus as in-context covariates. No training, no fine-tuning. Restricted to the 500 most abundant genera for compute | own plant (+ other plants for `chronos2_cov`) |
| Control | `shuffle__<best (P), (X) and (F) model>` refit / re-run on a time-shuffled history | |

λ for every ridge model is chosen by inner rolling validation inside the training window (as v1).
Foundation-model weights come from the public Hugging Face hub (Apache-2.0); pinned model revisions
are recorded in `config.yaml`. TimeGPT is excluded (closed API, would send data off-site).

**Cross-campaign test (secondary):** pooled and cross-plant models are fit on all of 2022–23 and
evaluated on the 2024 rolling origins, including the 11 plants with no 2022–23 history (λ and
shrinkage fixed from 2022–23). Batch differences between campaigns are expected to hurt here; the
test measures transfer, not the primary decision.

## Metrics

As v1: CLR RMSE; skill = 1 − MSE / MSE_ref; paired per-origin win rate (origin MSE pooled over plants);
per-plant and per-genus R² distributions (genus results stratified by mean abundance); energy ratio;
historical-innovation 90% coverage.

Added from the literature review (`docs/03_literature_dl_forecasting.md`):
- **Uncertainty of skill**: block bootstrap over origins and plants (2,000 resamples) → 95% CI for
  skill vs `ewma`.
- **Community-level reference**: Bray–Curtis and Aitchison distance between consecutive observed
  weeks of the same plant (i.e. persistence at the community level), reported next to every model's
  community distance.

## Decision rule (fixed at acceptance)

Primary reference: **`ewma`** (the strongest trivial model in v1). Evaluated at h = 1, all genera,
separately per campaign.

- **Signal from (P), (X) or (F)** if some model in those groups has, in at least one campaign,
  (a) skill vs `ewma` > 0.05 with the bootstrap 95% CI lower bound > 0,
  (b) wins on ≥ 70% of origins vs `ewma`, and
  (c) its shuffle control's skill is within ±0.05 of `train_mean`'s skill.
  *(Corrected control: shuffling removes recency, so the right null is `train_mean`, not 0. See ADR-001
  readout §1. ADR-001's verdict is not changed retroactively.)*
- **Cross-plant gain specifically**: `cross_ar1` vs `pooled_ar2_genus`-style pooling without cross-plant
  inputs: skill difference > 0.03 and wins on ≥ 70% of origins.
- Otherwise **no signal**: multi-site wastewater genus data is not predictable beyond smoothing either.

**DL gate:** training a deep model (ADR-003) is allowed only if a (P) or (X) signal is found; its
target is the best (P)/(X)/(F) model's skill. Following the literature, the first trained candidate
would be one global model over all plant × genus series predicting the residual from EWMA
(DLinear / N-HiTS-style), not a Transformer, graph or VAE. If only (F) shows signal, the next ADR
studies why (e.g. which genera, which horizons) before any training. With no signal at all, the next
step is the NHV + TX predictability write-up.

## Implementation notes (fixed before any result)

1. Everything per plant is computed on the per-(plant, genus) z-scores of the training window, so plant
   offsets and scales are removed before pooling.
2. `shrunk_ewma` = w · EWMA(plant) + (1 − w) · mean of EWMA over all included plants of the same city
   (statewide mean for one-plant cities), in z units. w ∈ {0, 0.25, 0.5, 0.75, 1} is chosen by inner
   rolling validation inside the training window, pooled over plants (instead of a closed-form
   empirical-Bayes weight).
3. `chronos2_cov` gives Chronos-2 all included plants of the campaign for one genus as one multivariate input (one variate per plant), so every plant's forecast
   can use the other plants' histories in context.
4. Foundation models receive the forward-filled CLR history from the plant's first observed week to the
   origin and return the median as the point forecast. Model revisions: chronos-bolt-small
   `772f3d25d38aec6d914c8949dab4462e2d46f5d8`, chronos-2 `29ec3766d36d6f73f0696f85560a422f50e8498c`
   (chronos-forecasting 2.2.2).
5. The (F) decision is evaluated on the 500 genera it was run on, against `ewma` on the same 500 genera.

## Known caveat

All runs are `Targeted-Capture` (viral hybrid-capture panel, study PRJNA966185). Genus profiles come
from off-target reads, so bacterial composition may be distorted relative to shotgun data. This limits
biological interpretation but not the forecasting test itself, which is internal to this data.

## Outputs

`experiments/baseline_v2/{config.yaml, tables/, predictions/, decision_readout.md}`, and
`notebooks/03_baseline_v2.ipynb` with analysis + figures inline: per-plant forecast trajectories for a
fixed panel of plants × genera, per-plant and per-genus error distributions, paired per-origin comparisons.
