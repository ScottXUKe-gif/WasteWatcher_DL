# ADR-008: Sentinel simulation — causal interval recalibration

Status: **accepted** 2026-12-03 by the project lead. Builds on ADR-007 / 007a; does not change their results.

## Context

`sentinel_v1` (commit 01faa34, `experiments/sentinel_v1/real/tables/gates.csv`) fails rule 2 (calibration) in 5 of
6 scenarios:

- 95% coverage is 0.889–0.918, below the band [0.92, 0.98];
- 80% coverage is 0.740–0.800, inside the band [0.75, 0.85] except P-sentinel, but at or below 0.80 everywhere.

The point predictions and rules 1, 3 and 4 are not affected by this ADR.

Two features of the failure shape the design:

1. **Staleness does not explain the cadence scenarios.** Under C50, a target cell is always 1 week from the
   plant's last sample (C33: 1–2 weeks). Yet 2022-23 C50 covers 0.908. Inflating the variance with the weeks since
   the last sample can only help the P scenarios, where a dropped plant's gap grows from 1 to 12 (2024) weeks.
2. **The tails fail more than the scale.** If the variance were simply too small by a constant factor, the 80%
   and 95% intervals would both under-cover by similar amounts. The 95% intervals fall further short. A single
   scale factor fitted to the average squared residual would widen the 80% intervals too much before it fixes
   the 95% ones.

Likely causes, not tested:

- the model is frozen for 12–18 evaluation weeks, fitted on a replay with at most 5 (2024) or 8 (2022-23)
  masked weeks;
- non-stationarity after the calibration window.

**This ADR is written after the sentinel_v1 coverage was seen on these panels.** No fresh panel exists. The
safeguards are:

- the method has no parameter chosen by evaluation-window outcomes;
- the frozen sentinel_v1 intervals are reported next to the new ones;
- the toy checks the mechanism first.

## Method

The point model of sentinel_v1 is unchanged: frozen `ridge_combo` plus the joint t low-rank model (W, d, ν). Only
the predictive intervals and the scale of the joint density change. Everything stays causal: at evaluation week t
only cells visible at weeks ≤ t − 1 are used for recalibration.

### Component S — online conformal recalibration (all scenarios)

**Pseudo targets.** In deployment, every visible evaluation cell (p, t′) can be scored as if it had been
unsampled:

- hide that one cell;
- nowcast it with the task-B visibility at t′ (all other visible cells at weeks ≤ t′);
- the frozen model gives a residual e and per-genus marginal SDs sd_g.

The standardised score of a genus is u = |e_g| / sd_g. If component D is on, D scales the whole covariance of a
cell by f = 1 + γ · (Δt − 1). Each pseudo target is first standardised with its own factor (sd_g · √f, Q / f), so
S and D never scale the same thing twice.

**Intervals at week t.** The interval at level ℓ is ±k_{ℓ,t} · sd_g, where k_{ℓ,t} is:

- the empirical ℓ-quantile of u over all pseudo targets × genera of evaluation weeks [cal_end, t), i.e. cal_end ≤ t′ ≤ t − 1,
  using an expanding window and no tuning parameter;
- the frozen t quantile of sentinel_v1, while fewer than 20 pseudo-target cells exist.

**Density scale.** For the NLL, the covariance is scaled by c_t², the one-dimensional maximum-likelihood scale of
the multivariate t (ν frozen) over the same pseudo targets:
c_t = argmin_c Σ_i NLL_t(e_i; c² f_i Σ, ν), computed from the stored Q_i and log-determinants by a scalar
minimisation. Unlike the moment estimate mean(Q / G), it is not dominated by a single outlying sample. c_t = 1
while fewer than 20 cells exist.

**Limits.**
- Genera within a cell are dependent, and weeks under drift are not exchangeable. The conformal coverage is
  therefore approximate, with no finite-sample guarantee.
- P scenarios draw their pseudo targets from the kept plants only, whose Δt is 1. S alone cannot see the
  dropped plants' staleness; that is component D's job.
- A hidden visible cell is staler than a real target of the same scenario. Under C50 a real target has Δt = 1 and a
  pseudo target Δt′ = 2; under C33, 1–2 and 3. Without D, S is therefore somewhat conservative under cadence cuts.

### Component D — staleness inflation (matters for P scenarios)

The marginal variance of a target is multiplied by 1 + γ · (Δt − 1), where Δt is the number of weeks since the
plant's last visible week.

- γ ≥ 0 is fitted once, by maximum likelihood of the t joint model, on the **calibration replay residuals**.
  There Δt ranges over 1–5 (2024) and 1–8 (2022-23) for P scenarios.
- It is frozen for deployment. Larger Δt is a linear extrapolation, stated as such.
- Guard: γ is fitted only if at least 20% of the replay targets have Δt ≥ 2; otherwise γ = 0. Under C50 almost
  every replay target has Δt = 1, so γ = 0 there by rule rather than fitted to a few real gaps; C33 and the P
  scenarios are fitted.

### Variants (all reported)

`frozen` (sentinel_v1), `S`, `D`, `S+D`. **Primary: `S+D`.**

## Decision rules (thresholds fixed now)

Per scenario, task B, same scenarios, panels, seeds and bootstrap as sentinel_v1:

1. **Recalibrated** if `S+D` coverage is in [0.75, 0.85] (80%) and [0.92, 0.98] (95%). These are the bands of
   ADR-007 rule 2.
2. **Better density** if `S+D` NLL per genus (CLR scale) is lower than `frozen`, with plant-cluster bootstrap CI
   of the difference excluding 0. Reported in nats.
3. **Components.** `S` and `D` are reported separately. No rule; they explain rules 1–2.

The adopted interval method for paper 1 is `S+D` if rule 1 passes in at least 4 of 6 scenarios. Otherwise the
calibration failure is reported as a limit of the method, with all variants shown. A rule that fails is
reported as a failure.

## Toy check (before real data)

`toy_panel` gets an optional `noise_ramp`: the observation noise SD rises linearly from 1 at cal_end to 1.5 at the
last week. The frozen model is fitted before the ramp, so the ramp has known ground truth.

| Toy run | Requirement |
|---|---|
| `both` + ramp, C50 | `frozen` 95% coverage is below 0.92, and `S` 95% coverage is in [0.92, 0.98] |
| `both`, no ramp, C50 | `S` coverage is inside the bands at both levels ([0.75, 0.85], [0.92, 0.98]): S does no harm when nothing changes. (Not "within 0.02 of `frozen`": the Δt′ = 2 pseudo targets make S legitimately a little wider) |
| `both`, P-sentinel | `D`'s γ > 0, and `S+D` 95% coverage on dropped plants is closer to 0.95 than `S` alone. The toy's AR(1) drift makes staleness matter. This run uses 4 cities of 2, 2, 3, 3 plants, so 4 plants are kept and S has enough pseudo targets within the first evaluation weeks |

If any requirement fails, the real step does not run.

## Leakage tests

- Corrupting any cell at weeks ≥ t does not change k_{ℓ,t}, c_t or any interval half-width at t. Same-week visible
  cells may move the interval centre, because they are legitimate inputs of the point nowcast.
- Corrupting target cells does not change any interval.
- Corrupting evaluation-window cells does not change γ.

## Outputs

- `experiments/sentinel_calib_v1/{toy,real}/`: tables, figures and decision_readout.md.
- Coverage per variant:
  - by scenario;
  - by evaluation week, to show drift;
  - by Δt.
- Plus the k_{ℓ,t} and c_t paths.
- Notebook `09_sentinel_calib_v1.ipynb`, with the analysis inline.

## Out of scope

- Per-genus temporal dynamics, e.g. a per-genus process variance. That gets a separate ADR, scored on the virus
  panel.
- Refitting the point model online.
