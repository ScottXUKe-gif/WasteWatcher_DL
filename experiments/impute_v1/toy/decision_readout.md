# impute_v1 toy gate — readout

Preregistration: `docs/decisions/006-spatiotemporal-imputation.md` (commit `4811f46`). Run: SLURM array 16475055
(6 tasks, commit `44b32ea`, 8–13 min each). Tables: `tables/{skill,per_plant_mse,gates}.csv`.
Synthetic panels: 10 plants in 2 cities × 40 weeks × 300 genera, 15% missing; `null` (drift + noise) and `both`
(6-week oscillation + city lead–lag), 3 data seeds each, 5 folds, 3 model seeds.

| gate | setting | task | value (mean over 3 seeds) | passed |
|---|---|---|---|---|
| gt_impute skill vs ridge_combo ≥ −0.01 | both | A (imputation) | +0.016 | ✓ |
| gt_impute skill vs ridge_combo ≥ −0.01 | both | B (nowcast) | +0.014 | ✓ |
| gt_impute skill vs ridge_combo ≥ −0.01 | null | A | +0.001 | ✓ |
| gt_impute skill vs ridge_combo ≥ −0.01 | null | B | +0.004 | ✓ |
| ridge_combo beats plant mean | both | A / B | +0.213 / +0.188 | ✓ |

**Verdict: the toy gate PASSES.** The anchored graph transformer adds 1.4–1.6% over the linear ceiling where a
planted signal exists and does not lose where none exists (contrast: gt_v1 lost 22% on `null`). Per ADR-006 the
real-data step runs next.
