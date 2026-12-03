# ADR-007a: Sentinel simulation — panel start week and shrunk normalisation

Status: **accepted** 2026-12-03 by the project lead. Amends ADR-007. Scenarios, estimators, metrics and decision rules are
unchanged.

## What went wrong

The first real run of `sentinel_v1` (SLURM 17004480) produced degenerate numbers, and its outputs were deleted.
No number from it is cited here. The diagnosis below uses only the panel's observation counts and the
normalisation statistics, not the results:

1. **2022-23 starts late.** Weeks 1–6 of the panel have 1–5 observed plants out of 10; coverage of at least 90%
   begins at week 7. ADR-007 put the warm-up half at weeks 1–8, where most plants have 1–3 observations. With 1
   observation the per (plant, genus) SD is 0 and was floored at 1e-6, so standardised values reached 10⁷.
   ADR-007's statement that every pseudo target has "at least 8 weeks of fully observed history" was false for
   this panel.
2. **Five-week SDs are too noisy.** Even where every plant has 4–5 warm-up weeks (2024):
   - 4% of (plant, genus) SDs are below a fifth of that pair's full-panel SD;
   - 1.7% of the evaluation-window standardised values exceed 10 in absolute value.
   
   The same-week spatial means and the ridge are fitted on these noisy values. `local_level` and `carry` are not
   affected, because they are equivariant to the per-plant affine scaling. So the defect biases the comparison
   against `ridge_combo`.

## Changes

1. **Panel start.** The simulated panel starts at the first week where at least 90% of plants are observed:
   - 2024: week 1, unchanged;
   - 2022-23: week 7.
   
   Earlier weeks are dropped. The calibration window is the first `min_train` weeks from that start:
   - 2022-23: panel weeks 7–22, warm-up 7–14, evaluation 23–40;
   - 2024: as in ADR-007.
   
   The genus set is unchanged (`build_panel`). It uses data from before the evaluation window only.
2. **Shrunk SD.** Each (plant, genus) variance from a normalisation window is shrunk toward that genus's
   variance pooled over plants in the same window:

   `s²_shrunk = (df_p · s²_pg + n0 · s²_pool,g) / (df_p + n0)`, with n0 = 5 fixed now,

   where `s²_pg` is the unbiased variance (ddof 1) over the plant's n_p observed weeks in the window,
   df_p = n_p − 1, and `s²_pool,g` is the df_p-weighted mean of `s²_pg` over plants. With the biased (ddof 0)
   estimate, the replay (5 weeks) and deployment (10 weeks) variances would be biased by different amounts. The mean is not shrunk. The same rule applies to the replay (warm-up) and the
   deployment (calibration) normalisation. Everything stays causal, because only cells of the window are used.
3. **Guard.** A plant with fewer than 3 observed weeks in a normalisation window stops the run with an error
   instead of being floored.
4. **`offset_spatial` calibration offset.** The offset is taken from the same spatial mean the plant sees in
   deployment: only kept plants contribute. A city whose plants are all dropped falls back to the state mean in
   calibration as in deployment.
5. **Reporting.** The joint NLL is reported per genus on the CLR scale (z-scale NLL plus the log-SD Jacobian),
   so that scenarios with different target plants are on one scale. Estimators that a scenario does not have
   are reported as missing, not 0.

## Rerun

`experiments/sentinel_v1/` with the config extended by `panel_start_min_coverage: 0.9` and `sd_shrink_n0: 5`:
toy check first (toy panels are fully covered from week 1, so only change 2 applies), then the real step.
ADR-007's decision rules apply verbatim.
