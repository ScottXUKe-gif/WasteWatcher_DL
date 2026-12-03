# sentinel_calib_v1 toy check — decision readout (ADR-008)

**Run.** SLURM 17011211, commit b6f3519 plus the uncommitted ADR-008 code. A first run (17011185) was deleted:
the bounded γ search returned 5e-6 instead of 0, so the "γ > 0" check passed falsely. The code now returns 0
when γ does not lower the NLL.

**Toy panels.** 40 weeks, 300 genera, calibration window 16 weeks, 3 seeds per run. Coverage is pooled over
seeds (`summary.csv`).

## Requirements (ADR-008, `gates.csv`)

| Run | Requirement | Result | Passed |
|---|---|---|---|
| ramp (`both`, C50, noise SD 1 → 1.5) | `frozen` cov95 < 0.92 and `S` cov95 in [0.92, 0.98] | `frozen` 0.923, `S` 0.946 | **no** |
| noramp (`both`, C50) | `S` inside both bands | 0.823 / 0.960 | yes |
| psent (`both`, P-sentinel, 4 cities) | γ > 0 in every seed and `S+D` dropped-plant cov95 closer to 0.95 than `S` | γ = 0 in all 3 seeds; 0.918 vs 0.918 | **no** |

**ADR-008's rule applies: the real step does not run.**

## What failed and why

**Ramp: the precondition failed, not S.** The ramp was too weak to break the frozen model: its 95% coverage stayed
at 0.923. S still moved coverage toward nominal:

- 95%: 0.923 → 0.946;
- 80%: 0.765 → 0.788;
- NLL: 2.003 → 2.000 nats per genus.

**psent: D's γ estimator is mis-specified.** γ is fitted by the joint multivariate t likelihood. On the replay
residuals (`diag_replay_staleness_psent.csv`, cells pooled over the 3 seeds):

- the marginal standardised squared error rises with staleness, from 0.79 at Δt = 1 to 1.14 at Δt = 8;
- the joint Mahalanobis form per genus stays flat at 0.65–0.78.

The low-rank factors are fitted on the same residuals and absorb the staleness-driven error into factor
directions, so the joint likelihood sees no gain from inflating the whole covariance. The intervals that D is
meant to widen are marginal, so the estimator and its use do not match.

## Next

ADR-008a (proposed) fixes both points before any real-data run.
