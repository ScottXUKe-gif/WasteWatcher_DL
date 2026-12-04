# sentinel_calib_v1 real step — decision readout (ADR-008 + 008a)

- **Run.** SLURM 17011525, commit 3145fcd plus the uncommitted ADR-008 code.
- **Prior step.** The toy step passed 3 of 3 requirements (`../toy/decision_readout.md`).
- **Design.** Point model, panels, scenarios, seeds and bootstrap are those of sentinel_v1.
- **Consistency check.** The `frozen` variant reproduces sentinel_v1's coverage exactly.
- **Where the analysis is.** `notebooks/09_sentinel_calib_v1.ipynb` and `figures/`.

## Decision rules (task B, `tables/gates.csv`)

| Dataset | Scenario | `S+D` cov80 / cov95 | Rule 1 | NLL `S+D` − `frozen` (nats/genus) [95% CI] | Rule 2 |
|---|---|---|---|---|---|
| 2024 | C50 | 0.789 / 0.939 | pass | −0.0001 [−0.0002, −0.0001] | pass |
| 2024 | C33 | 0.782 / 0.929 | pass | −0.0001 [−0.0002, −0.0001] | pass |
| 2024 | P-sentinel | 0.790 / 0.936 | pass | −0.0005 [−0.0007, −0.0003] | pass |
| 2024 | P-random | 0.777 / 0.932 | pass | −0.0003 [−0.0003, −0.0002] | pass |
| 2022-23 | C50 | 0.785 / 0.932 | pass | −0.0006 [−0.0010, −0.0003] | pass |
| 2022-23 | C33 | 0.772 / 0.927 | pass | −0.0006 [−0.0008, −0.0004] | pass |

**Rule 1 passes in 6 of 6 scenarios (adoption needed 4), so `S+D` is adopted as the interval method for paper 1.**
For comparison, `frozen` (sentinel_v1) 95% coverage is 0.889–0.925.

## What the variants show (`tables/summary.csv`, `tables/fits_*.csv`)

### The coverage gain is S

`S` alone gives 95% coverage of 0.932–0.941.

`D`'s γ is mostly 0:

| Dataset | Scenario | γ |
|---|---|---|
| 2024 | C50 | 0 |
| 2024 | C33 | 0 |
| 2022-23 | C50 | 0 |
| 2022-23 | C33 | 0.119 |
| 2024 | P-sentinel | 0.011 |
| 2024 | P-random | 0 in 84% of the 50 draws (mean 0.003) |

On the dropped plants of the P scenarios, `S` alone already lifts 95% coverage:

- P-sentinel: 0.889 → 0.933;
- P-random: 0.909 → 0.932.

The staleness that the toy plants (γ ≈ 0.05) is not visible at the marginal level in the TX replay.

### The density gain is small

The NLL falls by 0.0001–0.0006 nats per genus in every scenario. It improves on 86 of 95 plant panels across the
six scenarios. The recalibration buys calibrated intervals, not a materially better joint density.

### The frozen model drifts

In 2024, `frozen` 95% coverage falls from 0.932 in the first half of the evaluation weeks to 0.873 in the second
half (`notebooks/09`, §3).

The conformal multiplier k95 rises from the frozen 1.98 to 2.5–3.0 by the end of the window
(`tables/path_*.csv`).

`S+D` tracks the drift with a lag: from 0.940 to 0.916. In 2024 weeks 19–20, all variants under-cover; `S+D` has
0.870 and 0.850 (`tables/week_2024.csv`).

## Consequences

- The ADR-007 calibration failure is resolved by a causal, parameter-free recalibration. All six scenarios now
  meet the preregistered bands.
- **Caveat for paper 1.** This design was made after the sentinel_v1 coverage was seen on the same panels
  (ADR-008). The safeguards were:
  - no parameter is tuned on evaluation outcomes;
  - the toy step had to pass first;
  - the `frozen` results are reported alongside.
- The intervals widen over the evaluation window because the calibration-window model ages. Refitting the point
  model online would address the cause rather than the symptom. That is out of scope here and needs its own ADR.
- The staleness term D is kept in `S+D` as preregistered. On these panels it changes little.

## Addendum (2026-12-04): per-genus calibration (descriptive, not gated)

A rerun of the same configuration (SLURM 17076917) added `tables/genus_*.csv`. Every other table was
byte-identical. Analysis: `notebooks/09`, §8; figure: `figures/coverage_by_genus.png`.

- **Abundance quintiles** (calibration-window mean CLR). `S+D` 95% coverage:
  - rarest quintile: 0.944 (2024) and 0.946 (2022-23);
  - quintiles 2–4: 0.917–0.931. 2024 quintile 4 is at 0.917 and 2022-23 quintile 3 at 0.917, both below 0.92.
- **Spread across genera.** Excluding P-random, 42% (2024) and 52% (2022-23) of genera have 95% coverage
  outside [0.92, 0.98]. About 20% would be outside from binomial noise alone.
- **Virus panel**, `S+D` 95% / 80%, pooled over datasets and scenarios:

  | Genus | 95% | 80% | |
  |---|---|---|---|
  | Enterovirus | 0.855 | 0.628 | under at both |
  | Mamastrovirus | 0.940 | 0.741 | under at 80% |
  | Sapovirus | 0.963 | 0.803 | |
  | Norovirus | 0.964 | 0.824 | |
  | Alphapolyomavirus | 0.974 | 0.882 | |
  | Betacoronavirus | 0.985 | 0.905 | over at 95% |
  | Mastadenovirus | 0.987 | 0.917 | over at 95% |
  | Betapolyomavirus | 0.992 | 0.923 | over at 95% |
  | Rotavirus | 0.992 | 0.828 | over at 95% |
  | Bocaparvovirus | 0.994 | 0.907 | over at 95% |

**Reading.** The ADR-008 result is a pooled calibration. One shared conformal multiplier corrects the overall
scale but not genus-level miscalibration, which is larger than sampling noise. For the public-health panel this
matters: Enterovirus intervals are too narrow, most others too wide.

**Next step.** A genus-level recalibration (per-genus or per-tier conformal multipliers shrunk toward the pooled
one) is a candidate for a separate ADR. The ADR-008 decision is unchanged.
