# ADR-010: Sentinel intervals — genus-level shrunk conformal recalibration

Status: **accepted** 2026-12-04 by the project lead. Builds on ADR-007 / 007a / 008 / 008a; their results are unchanged.
The point model is not touched. Online refitting of the point model is a separate question (ADR-011).

## Context

ADR-008's `S+D` meets the pooled coverage bands in 6 of 6 scenarios. The per-genus breakdown added afterwards
(`experiments/sentinel_calib_v1/real/decision_readout.md`, addendum; commit 7dfb6d7) shows that this is pooled
calibration only:

- **Spread across genera.** Excluding P-random, 42% (2024) and 52% (2022-23) of genera have 95% coverage outside
  [0.92, 0.98].
- **Abundance.** Coverage falls with abundance: 0.944–0.946 in the rarest quintile, 0.917–0.931 in quintiles 2–4.
- **Virus panel.** Enterovirus is too narrow (95% / 80%: 0.855 / 0.628). Five genera are too wide at 95%
  (0.985–0.994): Betacoronavirus, Mastadenovirus, Betapolyomavirus, Rotavirus, Bocaparvovirus.

**Cause.** One conformal multiplier is shared by all genera. Each genus's scale sd_g comes from about 100 replay
targets in the calibration window. That scale is noisy, and it can also differ from the genus's error scale in the
evaluation window. Enterovirus is under-covered at 80% as well as at 95%, so its problem is the bulk scale, not
only the tails.

**This ADR is written after the per-genus coverage was seen on these panels.** The safeguards are as in ADR-008:

- no parameter is chosen by evaluation-window outcomes;
- the toy step must pass first;
- `S+D` is reported alongside.

## Method

**Notation.** As in ADR-008: pseudo targets are visible evaluation cells hidden one at a time and nowcast by the
frozen model, using only weeks before the target week t. Their standardised scores are
u_ig = e_ig / (sd_g · √f_i), with f_i the 008a staleness factor.

**Variant `Sg+D` (primary).** At target week t, using only pseudo targets of weeks < t (n_t cells):

1. **Robust genus scale.**

   ρ_g,t = median_i |u_ig| / median_{i,g'} |u_ig'|

   This is the genus's median absolute score relative to the median over all genera. It is robust to outbreak
   weeks, which the mean of u² is not.
2. **Shrinkage toward 1 on the log scale.**

   log τ_g,t = n_t / (n_t + m0) · log ρ_g,t, with **m0 = 50 pseudo-target cells**, fixed now.

   At the end of the 2024 evaluation window (about 100 cells per draw) a genus keeps about two thirds of its own
   estimate. Early in the window it stays close to 1.
3. **Pooled conformal multiplier.** k_ℓ,t is the empirical ℓ-quantile of u_ig / τ_g,t over all pseudo targets
   × genera, as in ADR-008, after each genus is brought to a common scale.
4. **Intervals.** ±k_ℓ,t · τ_g,t · sd_g · √f for each target cell.
5. **Joint density.** The covariance becomes c_t² f T Σ T with T = diag(τ_g,t). c_t is the 008 t-ML scale,
   refitted on the τ-standardised pseudo targets.
6. **Before S starts.** With fewer than 20 pseudo-target cells, τ = 1 and `Sg+D` equals the frozen intervals, as
   in ADR-008.

**Variants reported.** `frozen`, `S+D` (ADR-008), `Sg+D` (primary). Sensitivity: `Sg+D` with m0 = 20 and
m0 = 200, descriptive only.

## Metrics

All on target cells, task B, same panels, scenarios, draws and bootstrap as ADR-008.

- **Pooled coverage** at 80% and 95%: the ADR-008 bands.
- **Genus dispersion.** Δ = mean over genera of |cov95_g − 0.95|, together with the share of genera outside
  [0.92, 0.98].
  - For each scenario, the ratio Δ(`Sg+D`) / Δ(`S+D`) has a plant-cluster bootstrap CI. Plants are resampled
    with all their cells, so dependence within a plant is kept.
  - Δ includes sampling noise in both variants. The ratio therefore understates the true reduction; it does not
    overstate it.
- **Virus panel.** Per-genus 80% / 95% coverage for the 10 ADR-007 genera, and Δ over these 10 genera. Reported
  with bootstrap CIs, not gated, because 10 genera are too few for a rule.
- **By abundance quintile**, with quintiles from the calibration window as in the addendum.
- **NLL per genus** (CLR scale), `Sg+D` vs `S+D`, in nats.

**Storage.** Per (plant, genus, variant): target count and covered counts at both levels. P-random is summed
over its draws, as for the plant tables.

## Decision rules (thresholds fixed now)

Per scenario, task B:

1. **No pooled harm.** `Sg+D` pooled coverage is in [0.75, 0.85] and [0.92, 0.98].
2. **Less genus dispersion.** The Δ ratio `Sg+D` / `S+D` is below 1, with bootstrap CI upper bound < 1.

`Sg+D` replaces `S+D` as the interval method for paper 1 if rule 1 passes in ≥ 4 of 6 scenarios and rule 2
passes in ≥ 4 of 6. Otherwise `S+D` stays, and the genus-level miscalibration is reported as a limit. A rule
that fails is reported as a failure.

## Toy check (before real data)

`toy_panel` gets an optional per-genus noise shift: from cal_end on, the observation noise SD of each genus is
multiplied by a factor fixed per genus. A third of the genera get 0.6, a third 1.0 and a third 1.6, assigned by
seed. This plants genus-level miscalibration with known truth.

Runs: setting `both`, C50, 3 seeds each.

| Run | Requirement |
|---|---|
| shift | Δ(`Sg+D`) ≤ 0.7 · Δ(`S+D`), and `Sg+D` pooled coverage inside both bands |
| no shift | Δ(`Sg+D`) ≤ 1.05 · Δ(`S+D`), and `Sg+D` pooled coverage inside both bands: no harm when genera are homogeneous |

If either fails, the real step does not run.

## Leakage tests

- Corrupting any cell at weeks ≥ t does not change τ_g,t, k_ℓ,t, c_t or any interval half-width at t.
- Corrupting target cells does not change any interval.
- τ_g,t is 1 when fewer than 20 pseudo-target cells exist.
- A planted per-genus scale is recovered within ±15% in a large synthetic sample (unit test).

## Outputs

- `experiments/sentinel_gcal_v1/{toy,real}/`: config, tables (including the per-plant × genus coverage), figures
  and decision_readout.md.
- Notebook `11_sentinel_gcal_v1.ipynb`, with the analysis inline.
- (`notebooks/10` is reserved for the paper-2 low-depth probe.)

## Out of scope

- Online refitting of the point model (ADR-011).
- Per-genus temporal dynamics in the point model.
- Changing the ADR-008 staleness factor.
