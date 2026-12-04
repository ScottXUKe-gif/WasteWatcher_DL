# ADR-011: Online refit of the sentinel point model — headroom check first

Status: **accepted** 2026-12-04 by the project lead. Builds on ADR-007 / 007a / 008 / 008a. Their results and the paper-1
interval method (`S+D`, ADR-010a) are unchanged. This is a new method compared with the frozen model, not a
re-test of any ADR-007 rule.

## Context

**The drift.** In 2024 the frozen model's 95% coverage falls from 0.932 in the first half of the evaluation
weeks to 0.873 in the second half (`experiments/sentinel_calib_v1/real/decision_readout.md`). `S` (online
conformal) restores pooled coverage. The question here is whether the **point model** goes stale, and whether
refitting it online helps.

**What can be refitted.** The `ridge_combo` weights β are **7 coefficients shared by all genera**:
- ewma, prev, local_level, city, state, has_city;
- an intercept.

The 7 features are strongly collinear (ewma, prev and local_level), so the loss surface in β is flat.

**Design check on the toy (done before this draft, toy only).** Source: `experiments/sentinel_online_v1/toy/design/oracle_beta.csv`,
from `scripts/diag_online_oracle.py`. The oracle is the non-causal upper bound: β fitted on the evaluation-window
targets themselves, compared with the frozen β on the same targets. Toy `both`, 3 seeds; from week 16 the temporal
or cross amplitude is changed.

| Run | Oracle skill vs frozen β (mean, range) |
|---|---|
| stationary, C50 | 0.0074 (0.0047–0.0113) |
| cross ×2, C50 | 0.0284 (0.0227–0.0369) |
| cross off, C50 | 0.0265 (0.0220–0.0320) |
| temporal ×2, C50 | 0.0276 (0.0255–0.0313) |
| stationary, P-sentinel | 0.0062 (0.0025–0.0125) |
| cross ×2, P-sentinel | 0.0143 (0.0047–0.0218) |

**Reading.**
- Even when a mechanism doubles or vanishes, perfect knowledge of the new β gains under 3% (C50) or 1.5%
  (P-sentinel).
- The oracle β can be far from the frozen β with little MSE change. For example, in P-sentinel the ewma weight is
  0.01 frozen and −0.76 oracle.
- An online method, which must learn β from fewer targets, could reach only part of this, against an in-sample
  oracle gain of about 0.7% when nothing changes.

The ADR-009 / 010 lesson applies: a toy gate is meaningless unless the toy has room. Here the room is small by
construction of the model class. Before building an online method, the same upper bound is therefore measured on
the real panels.

## Step 0 — real-data headroom (runs first; stop rule fixed now)

**Measure.** For each of the 6 real scenarios (task B; P-random averaged over its 50 draws), the oracle skill of
refitting β on the evaluation targets, vs the frozen β, on the same cells. It is computed:
- over the whole evaluation window;
- on the second half of the evaluation weeks, with β fitted on that half only.

The normalisation, visibility, features and targets are exactly those of sentinel_v1 deployment.

**Status of the result.** It is non-causal and in-sample, and serves only as an upper bound. No parameter of any
method is chosen from it.

**Stop rule.** The online method (step 1) is built and run only if the full-window oracle skill is **≥ 0.03 in at
least 4 of 6 scenarios**.
- 0.03 is at the top of what the toy gives under a doubled or removed mechanism.
- A causal method recovers at most part of the oracle gain.
- Below 0.03, it could not clear the about 0.7% in-sample oracle gain of a stationary toy by a margin worth a method.

**Otherwise.** ADR-011 ends with step 0. Paper 1 reports that the frozen linear weights are not the bottleneck,
with the oracle bound as evidence, and that the second-half coverage drop is a scale effect, handled by `S`.
The second-half oracle is reported either way, descriptively.

## Step 1 — online refit (only if step 0 passes; design fixed now)

**Method `O`.**
- At target week t, β_t is refitted (ridge, λ = 1) on the calibration replay targets plus online pseudo targets
  of weeks < t.
- The online part starts once ≥ 20 online pseudo cells exist; before that, β_t is the frozen β.
- Fixed from the calibration window:
  - the normalisation (mean, SD per plant × genus). Updating it online would shift kept plants' z but not
    dropped plants' z in the P scenarios;
  - the covariance (K, α, ν, W, d).

**Online pseudo targets, by scenario type.**
- **C50 / C33.** Each visible evaluation cell (p, t′) with t′ < t, hidden alone. Its staleness is 2 or 3 weeks,
  older than real targets; this is a known limit.
- **P-sentinel / P-random.** Kept plants only, each in turn treated as dropped. Every visible evaluation cell of
  kept plant k at t′ < t becomes a target, with all of k's evaluation weeks hidden and the other kept plants as
  in deployment.
  - Hidden-alone cells of kept plants (staleness 1) are not used. They would teach the model that the plant was
    visible last week.
  - These targets reach staleness beyond the 5 weeks of the calibration replay.

**Intervals.** `O+S+D` is ADR-008 `S+D` applied to the residuals of `O`. Each pseudo target's residual uses
β_t′ fitted on weeks < t′ (prequential). This keeps the pseudo residuals out of their own training set.

**Variants.**
- `frozen` and `frozen+S+D` (references);
- `O` and `O+S+D`.

**Metrics.**
- Target-cell CLR MSE skill of `O` vs frozen `ridge_combo`, with a plant-cluster bootstrap CI, over the whole
  window and over the second half.
- Pooled coverage of `O` without S, by half: does the second-half drop shrink?
- `O+S+D` pooled coverage and mean 95% half-width vs `frozen+S+D`.
- Virus panel: Pearson r over unsampled weeks, descriptive.

**Decision rules (per scenario).**
1. **Point gain.** Skill of `O` vs frozen > 0, with CI lower bound > 0.
2. **No interval harm.** `O+S+D` pooled coverage is in [0.75, 0.85] and [0.92, 0.98].

`O` is adopted for paper 1 if rule 1 passes in ≥ 4 of 6 scenarios and rule 2 passes in ≥ 4 of 6.

**Toy check for step 1 (before real step 1).**
- Run `cross_x2_C50` and `stationary_C50` with new seeds 3–5.
- Oracle skill is computed per seed as above.

| Run | Requirement |
|---|---|
| cross ×2, C50 | skill of `O` vs frozen ≥ 0.5 × oracle skill (seed means) |
| stationary, C50 | skill of `O` vs frozen ≥ −0.01 |
| cross ×2, P-sentinel | skill of `O` > 0 (exercises the dropped-plant pseudo targets) |

**Leakage tests.**
- Corrupting any cell at weeks ≥ t does not change β_t or any prediction at t.
- Corrupting target cells changes nothing.
- The prequential residual of a pseudo target at t′ does not depend on cells at weeks ≥ t′.

## Outputs

- `experiments/sentinel_online_v1/{toy,real}/`, with `design/oracle_beta.csv` for step 0.
- Notebook `12_sentinel_online_v1.ipynb`, with the analysis inline.

## Out of scope

- Online normalisation updates.
- Forgetting factors.
- Online covariance refits.
- Per-genus β.
