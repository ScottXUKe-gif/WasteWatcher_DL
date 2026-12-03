# headroom_v3: is there structure beyond `ridge_combo` for a deep model to learn? (exploratory, not a gate)

Jobs: SLURM 17002208 (CPU, 2 campaigns; code at HEAD 14cce4f plus the uncommitted probe files).
Analysis and figures: `notebooks/07_headroom_probe.ipynb`, `figures/`. Supersedes headroom_v1 / v2 (deleted).

Every model is a statistical predictive distribution around `ridge_combo`, fitted **inside each fold** on its
visible pseudo targets (leave-week-out normalised, ADR-006a) and scored on the fold's hidden cells of the
impute_v1a folds. Hyperparameters (shrinkage α, t degrees of freedom ν, ridge λ) are chosen by an inner split of
the training cells. Intervals: plant-cluster bootstrap, 2,000 draws.

## Results

Joint distribution over all genera of a hidden plant-week (`tables/ladder.csv`; NLL gain per genus in nats,
95% CI; ES / VS / MSE as relative skill):

| Step | 2022-23 A | 2022-23 B | 2024 A | 2024 B |
|---|---|---|---|---|
| low-rank covariance (K=20, shrunk) vs independent | +0.126 [0.111, 0.142] | +0.127 [0.112, 0.141] | +0.168 [0.148, 0.189] | +0.176 [0.154, 0.201] |
| multivariate t vs Gaussian (same covariance) | +0.035 [0.026, 0.043] | +0.028 [0.019, 0.038] | +0.063 [0.031, 0.103] | +0.068 [0.032, 0.115] |
| + conditional factor mean (K×K ridge) | −0.0001 | +0.0001 | −0.0000 | +0.0000 |
| + conditional factor mean (factor by factor) | −0.0005 | +0.0003 | +0.0000 | −0.0001 |
| + conditional factor scale | −0.0000 | +0.0000 | +0.0000 | −0.0001 |

- Both static steps improve every plant (10/10, 21/21). Multivariate t also gives the largest variogram-score
  gain of the ladder (+0.4% to +1.4%).
- The conditional models use the other plants' same-week innovations. Their point-MSE gain is at most +0.3%.
  The full ridge chooses the largest shrinkage offered (λ = 1e4–1e5, `tables/fits_*.csv`).
- On hidden cells, the predicted and observed factor scores correlate at 0.04 / 0.16 / −0.02 for factors 1–3
  (2024 A, notebook section 5).

Per-genus spread (`tables/marginal_crps.csv`, `tables/coverage_by_tier.csv`):

- A heteroscedastic spread gains +0.19% to +0.40% CRPS.
- Gaussian intervals over-cover at 80% (0.84–0.86) and are about right at 95%: the residuals are peaked and
  heavy-tailed.
- t quantiles move the 80% coverage partway back toward nominal (0.83–0.84).

## Reading

After `ridge_combo`, the TX panels contain one large, robust structure: sample-level co-variation of the genera.
It is low-rank and heavy-tailed, and it is captured completely by a static statistical model (shrunk t
low-rank covariance). None of it is predictable from context. The factor scores jump from week to week within a
plant and are not reflected in the other plants that week. This looks like sample processing (extraction, depth,
dilution) rather than shared community dynamics.

Consequences for ADR-007:

- Any deep model must be compared against `ridge_combo` plus a static shrunk multivariate-t low-rank covariance,
  fitted inside the fold.
- This probe finds no context-dependent signal (point, marginal or joint) for a deep model to add on these data.
  The remaining options are a different dataset, or a task where the sample-level factor is the object of
  interest (e.g. flagging anomalous samples).
