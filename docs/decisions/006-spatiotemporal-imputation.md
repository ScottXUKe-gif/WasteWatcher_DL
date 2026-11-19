# ADR-006: Spatio-temporal imputation and nowcasting on the TX plant panels (`impute_v1`)

Status: **accepted** 2026-11-18 by the project lead, before any code or result for this task.

## Why this task

Forecasting the next week has almost no signal beyond smoothing (ADR-001/002/004/005). An exploratory check
(not preregistered; 2-fold split by time, linear weights) showed that estimating a plant-week from **both
temporal neighbours and other plants in the same week** beats EWMA by 12% (2022–23) and 18% (2024). This is the
one task found with real headroom, and a plant graph is the natural structure for it. Both tasks are operational
needs: filling missed or failed samples, and estimating a plant that was not sampled this week.

## Data

TX plant × week panels per campaign exactly as baseline_v2 (`wwdl.tx_panel.build_panel`, plants with ≥ 15
sampled weeks, genus set from the first `min_train` weeks, CLR per plant-week). 2022–23: 10 plants × 40 weeks;
2024: 21 plants × 22 weeks.

## Tasks and splits

- **Test cells**: observed plant-weeks, excluding each plant's first and last observed week (so every method has
  data on both sides). They are split into **5 folds** at random, stratified by plant (seed 20261119).
  In fold k, all test cells of fold k are hidden at once (~20% extra missingness), plus the panel's real gaps.
- **Normalisation**: per (plant, genus) mean and SD from the cells visible in that fold only.
- **Task A — imputation**: predict a hidden cell (p, t) from every visible cell (past and future of p, all
  other plants).
- **Task B — nowcast**: predict (p, t) using p's visible cells **before t only**, plus every other plant's
  visible cells up to and including week t. Test cells for B also require ≥ 4 visible earlier weeks of p and
  ≥ 1 other plant visible at t.

## Methods

| Group | Method | A | B |
|---|---|---|---|
| Trivial | plant mean (visible cells) | ✓ | ✓ |
| Temporal | EWMA (past only); linear interpolation (nearest visible before / after) | ✓ | EWMA only |
| Temporal | **local-level Kalman smoother** (two-sided RTS for A, filter for B), q/r from a grid by inner hold-out on visible cells | ✓ | ✓ |
| Spatial | same-city mean and statewide mean of other plants at week t | ✓ | ✓ |
| **Linear ceiling** | `ridge_combo`: ridge regression of the target z on the features above (per genus coefficients shared across plants are **not** used; one shared coefficient vector), fitted on visible cells by masking them one at a time | ✓ | ✓ |
| Deep | `gt_impute`: graph transformer, nodes = plants, node input = own window of ±6 weeks (B: past only) with target and hidden weeks masked, plus other plants' windows; graph bias from city / distance (as ADR-004). **Predicts the residual to `ridge_combo`; the residual is multiplied by a learned gate initialised at 0**, so an untrained model equals the linear ceiling. Trained by masking random visible cells (self-supervised), early stopping on a held-out 10% of visible cells; 3 seeds averaged | ✓ | ✓ |

## Metrics

MSE in fold-normalised z units over hidden cells × genera; skill = 1 − MSE / MSE_ref. Plant-cluster bootstrap
(2,000 draws) over plants for intervals. Secondary: per-genus-abundance tier skill; trajectories with imputed
points for a fixed panel of plants × genera.

## Step 1 — toy gate (before real data)

Synthetic panels from `wwdl.toy_panel` (`null` and `both`, 10 plants × 40 weeks × 300 genera, 15% missing, as
ADR-004), same folds and pipeline. Gate: on both settings, `gt_impute` skill vs `ridge_combo` ≥ −0.01 for
tasks A and B (it does not overfit and at least matches the linear ceiling); and `ridge_combo` beats plant mean
on `both` (the pipeline finds the planted signal). If the gate fails, the real step does not run.

## Step 2 — real-data decision (per task, per campaign)

- **The linear model is useful** if `ridge_combo` skill vs the local-level smoother > 0.03 with cluster-bootstrap
  CI lower bound > 0.
- **The deep model is useful** if `gt_impute` skill vs `ridge_combo` > 0.03 with CI lower bound > 0, in at least
  one campaign for that task. Otherwise the conclusion is that the linear combination is the model to use.

## Outputs

`experiments/impute_v1/{toy,real}/` (config, tables, predictions, decision_readout.md), notebook
`notebooks/06_impute_v1.ipynb` (analysis + figures inline), SLURM GPU jobs with e-mail notification.
