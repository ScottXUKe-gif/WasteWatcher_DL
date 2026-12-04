# lowdepth_v1 toy check — ADR-009 probe A readout

**Run.** SLURM 17079972 (GPU), commit a23dcea plus the uncommitted probe-A code.

**Toy panels** (`wwdl.lowdepth_toy`, config `toy.generator`):

- 25 plants × 33 samples, 1,000 genera;
- 5 latent factors, multinomial at 2 × 10⁷ reads;
- toy seed 0; 5 plant folds; MLP averaged over 3 seeds.

**Status: paused.** Paper 1 is being finished first (decision of 2026-12-04). The real step is not run, and would
not be run under ADR-009 anyway.

## Requirements (`tables/gates.csv`, `tables/summary.csv`)

| Toy | Requirement | Result | Passed |
|---|---|---|---|
| (i) linear | \|skill of `mlp` vs `lin_ridge_z`\| ≤ 0.01 at every depth | −0.049 at 10⁴ (CI −0.133, +0.008); +0.0007 at 10⁵; +0.0004 at 10⁶ | **no** |
| (ii) nonlinear | skill > 0.03 at 10⁵ | +0.003 (CI +0.001, +0.006) | **no** |

**Under ADR-009 the real step does not run.**

## Diagnosis

### 1. The toy (ii) has almost no headroom at the gated depth

An oracle linear model is given the true switch state as an extra input
(`tables/diag_oracle_headroom.csv`, pooled over the 5 folds). It beats `lin_ridge_z` by:

| Depth | Oracle gain | Block genera's share of the linear error |
|---|---|---|
| 10⁴ | 15.4% | 42% |
| 10⁵ | **3.6%** | 16% |
| 10⁶ | 0.0% | 8% |

At 10⁵, even perfect knowledge of the switch barely clears the 3% threshold. The generator's block abundance
(5 × 10⁻⁶ per genus) was set too high for the gated depth. This is a toy design error: the requirement could
hardly be met by any model.

### 2. The MLP does not learn where there is room

At 10⁴ the oracle gain is 15.4%, yet `mlp` is 1.2% *worse* than `lin_ridge_z` on the nonlinear toy and 4.9%
worse on the linear toy. The learned gates stay at |g| ≤ 0.005 in every fold and seed (`tables/fits_*.csv`), and
early stopping ends training after 21–134 epochs.

**Likely cause.** The output is anchor + g · f(x), with g initialised at 0. The gradients of g and f each scale
with the other, so training starts at a saddle. Small, noisy updates then add variance without learning the
switch. This is a property of the optimisation, not of the data.

**Note on ADR-006.** `gt_impute` used the same zero-initialised gate. Its ≤ 0.15% gain over `ridge_combo` may
therefore also reflect this optimisation issue. The ADR-006 / 007 conclusion does not rest on `gt_impute` alone:
headroom_v3 found no conditional structure after the ridge with non-neural probes. Still, the gated-residual
design should not be read as evidence of "no headroom" by itself.

## Implementation notes (deviations to review before resuming)

1. **The linear baselines choose their shrinkage target by inner CV.**
   - The choice is between the mean (plain ridge) and the thinned CLR (ridge on the residual), together with λ.
   - The plain ridge alone was worse than the naive estimate at 10⁶; the offset alone was worse at 10⁴.
   - Both are linear maps of the same inputs.
2. **MLP training depths form a grid**, not a continuous log-uniform draw: 12 log-spaced depths over
   [5 × 10³, 2 × 10⁶] plus the 3 test depths. Out-of-fold anchors need one ridge per depth.

## Before resuming (needs ADR-009a)

1. **Toy (ii) headroom.** Gate at a depth where the oracle has room (10⁴), or lower the block abundance. Either
   way, fix the requirement from an oracle headroom check before any MLP run.
2. **MLP optimisation.** Replace the zero gate with a zero-initialised last layer and no multiplicative gate, or
   initialise the gate at a small nonzero value.
   - Requirement: on toy (ii) the MLP reaches at least half of the oracle gain.
   - The linear toy requirement stays as written.
3. **The two implementation notes above**, made explicit in the ADR.
