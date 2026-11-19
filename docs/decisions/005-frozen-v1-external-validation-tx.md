# ADR-005: External validation of the frozen microbe-quant v1 on the Texas plants

Status: **accepted** 2026-11-18 by the project lead, before any TX forecast from v1 exists.

## Question

microbe-quant's frozen forecaster `NH_CLR_4way_v1` (repo `/gpfs/gibbs/project/gerstein/kx44/microbe-quant`,
commit 0a48d45) was selected on the 25 New Haven development targets. Do its New Haven conclusions hold on data
it has never seen: 28 Texas plant series from a different site, sequencing protocol (viral hybrid capture) and
taxonomic resolution (Bracken genera)?

## What "frozen, as is" means

- **Procedure, not fitted numbers.** v1 is a procedure that re-tunes itself on each series' own history by nested
  inner validation. It is applied unchanged: `microbe_quant.models.ensemble.forecast_next` with
  `microbe_quant.config.load_config().forecast` (grids, `first_inner_origin` 12, `first_outer_origin` 16,
  `min_history` 17, `ar_first_transition` 4, `historical_ar_k` 5, `ridge_lambda` 20, `ar_clip` 0.98).
  No code or configuration from microbe-quant is copied or edited.
- **Dataset recipe frozen too**, applied per series with `microbe_quant.data.dataset` functions and the frozen
  `DatasetConfig` values: reference units = genera with a positive count in ≥ 20% of the series' first 12
  samples; pseudocount = 0.1 × the 1% quantile of positive reference relative abundances in those 12 samples;
  depth = total genus counts of the sample; CLR centred over the reference.
- **Series** = one plant in one campaign (2022–23 or 2024; the year gap and batch differences make them separate
  series), samples in date order; samples of the same plant on the same date are merged by summing counts.
  Series with < 18 sampled dates have no outer target and are excluded. Result: 28 series, 247 one-step
  targets (2022–23: 10 series, 182 targets; 2024: 18 series, 65 targets).
- **Comparators**: every prediction `forecast_next` returns (its 4 components, Two-way blend, SES, Last value,
  Expanding mean, ridge models, etc.), plus the 2-parameter `PLN local level` count model
  (`microbe_quant.models.count_state_space.LocalLevelPLN`, as in microbe-quant `scripts/03`). TimesFM and
  AutoARIMA are not run (separate environments); this is noted, not substituted.

## Metrics and inference

- Primary: one-step MSE in the series' CLR space over all reference units, as in microbe-quant.
  Per series: mean over its targets; overall: mean over series (equal weight per series).
  MSE reduction of v1 vs comparator X = 1 − MSE(v1) / MSE(X).
- Uncertainty: **cluster bootstrap over series** (2,000 resamples, seed 20261118); one-sided p = share of
  resamples with reduction ≤ 0; Holm correction over the primary family below.
- Secondary (reported, not part of the decision): MAE; per campaign; abundance tiers defined from each series'
  calibration samples with microbe-quant's tier cut points (bottom 50%, 50–80%, 80–90%, 90–95%, 95–99%, top 1%).

## Decision rule (fixed now)

Primary family = the comparators of microbe-quant's headline claims that are available here:
**Projected Taxon AR, Nested history mean, SES, Two-way blend, PLN local level**.

- **v1 is externally validated** if its MSE reduction is > 0 with Holm-adjusted p < 0.05 against
  Projected Taxon AR, Nested history mean and SES (pooled over all 28 series).
- Two-way blend and PLN local level are in the family to test the two New Haven findings that weakened v1
  (blend better in the top tier; count model "close to" v1); their results are reported either way.
- If v1 fails against any of the three, the frozen method is **not** validated on TX, and the write-up says so.
- Tier pattern (secondary): does v1's advantage shrink with abundance, as on New Haven?

## Caveats stated in advance

1. TX is viral-capture sequencing at genus level; New Haven was untargeted at a finer resolution. A failure could
   reflect the data type, not the method. A success is strong evidence because the data differ so much.
2. 2024 series contribute only 1–5 targets each.
3. The PLN model uses the target's sampling gap (known in advance; reviewer note, negligible on New Haven).

## Output

First run: `notebooks/05_v1_external_validation_tx.ipynb` (since removed), tables and figures in
`experiments/v1_tx_validation/`. Canonical implementation (moved 2026-11-18): microbe-quant
`scripts/12_external_validation_tx.py` and `notebooks/14_external_validation_tx.ipynb`.
