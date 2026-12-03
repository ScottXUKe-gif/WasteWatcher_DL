# ADR-008a: Staleness factor fitted on marginal residuals; stronger toy ramp

Status: **accepted** 2026-12-03 by the project lead. Amends ADR-008. Variants, decision rules, thresholds and real-data
design are unchanged.

## What went wrong

The ADR-008 toy step (`experiments/sentinel_calib_v1/toy/decision_readout.md`, SLURM 17011211) failed 2 of 3
requirements, so no real-data run took place. The diagnosis uses toy data only.

1. **γ is fitted on a likelihood that cannot see staleness.** On the P-sentinel toy replay
   (`toy/tables/diag_replay_staleness_psent.csv`):
   - the marginal standardised squared residual rises from 0.79 (Δt = 1) to 1.14 (Δt = 8);
   - the joint t Mahalanobis form per genus is flat at 0.65–0.78.

   The low-rank factors are fitted on the same replay residuals and absorb the staleness error. ML of the joint
   likelihood therefore returns γ = 0 in every seed.
2. **The toy ramp was too weak.** The frozen model's 95% coverage under the 1 → 1.5 noise ramp was 0.923, above
   the 0.92 threshold the requirement assumes. The test could not show whether S repairs a failure.
3. **Code fix, already applied.** The bounded γ search returned 5e-6 instead of 0. `fit_gamma` now returns 0
   unless γ lowers the NLL. The affected run was deleted.

## Changes

1. **γ by marginal likelihood, with a free baseline scale.** (γ, s0), with γ ≥ 0 and s0 > 0, maximise the
   likelihood of the replay residuals standardised per genus, u_ig = e_ig / sd_g, under independent univariate
   t_ν marginals (matched variance) with variance factor

   f_i = s0 · (1 + γ (Δt_i − 1)):

   Σ_i Σ_g [ −log t_ν(u_ig / √f_i) + ½ log f_i ],

   implemented as `H.t_nll_from(u² / f, log f, 1, ν)`. ν is frozen from the joint model.

   - **Why s0.** sd_g is fitted on the replay residuals of all staleness levels together, so at Δt = 1 the
     standardised variance is below 1. In the toy diagnostic it is 0.75–0.81 per seed. Pinning f(1) = 1 makes γ
     also carry the overall level. On the diagnostic table this cuts γ̂ from about 0.05 to about 0.01.
   - **How f is used.**
     - `D` uses f_i = s0 · (1 + γ (Δt_i − 1)) for targets.
     - In `S+D`, s0 cancels: pseudo targets and targets are both scaled by their own f. Only the ratio
       1 + γ (Δt − 1) between a stale target and the pseudo targets remains.
     - The joint density in the NLL uses f_i Σ.
   - **Guard.** Unchanged: γ is fitted only if at least 20% of the replay targets have Δt ≥ 2. γ = 0 (with s0
     still fitted) unless the fit with γ lowers the NLL.

   This matches the intervals, which are marginal.
2. **Toy ramp 1 → 2.0** (was 1.5), fixed before any rerun. The ramp requirement and its thresholds are
   unchanged. If the frozen model still covers ≥ 0.92 at this ramp, the requirement is reported as
   uninformative and the ramp is not raised again.

## Rerun

`experiments/sentinel_calib_v1/` toy step again, all three requirements as in ADR-008. Then the real step if
all pass.
