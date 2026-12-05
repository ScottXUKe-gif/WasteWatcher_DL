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

## Addendum (2026-12-05): the virus-panel table above is dominated by P-random

The virus table in the 2026-12-04 addendum pools target cells over all datasets, scenarios and draws. P-random
contributes 50 draws, so it supplies 58,810 of the 64,490 virus target cells (91%). The table therefore describes
2024 P-random, not the panel in general. It is also inconsistent with the "42% / 52% of genera" statement just
above it, which excludes P-random.

The table above is kept unchanged. The per-campaign values below come from the same `tables/genus_*.csv` (`S+D`) and
replace it for any citation.

- Pooled cells exclude P-random, as in the 42% / 52% statement.
- The per-scenario range takes P-random as the mean over its draws.

| Genus | 2022-23 95% / 80% | 2024 95% / 80% | 95% range over scenarios, 2022-23 · 2024 |
|---|---|---|---|
| Enterovirus | 0.976 / 0.885 | 0.878 / 0.700 | 0.975–0.978 · 0.846–0.908 |
| Mamastrovirus | 0.952 / 0.793 | 0.950 / 0.761 | 0.924–0.989 · 0.939–0.958 |
| Sapovirus | 1.000 / 0.904 | 0.967 / 0.794 | 1.000 · 0.949–0.981 |
| Norovirus | 0.981 / 0.837 | 0.972 / 0.839 | 0.978–0.983 · 0.963–0.990 |
| Alphapolyomavirus | 0.962 / 0.827 | 0.961 / 0.883 | 0.950–0.978 · 0.950–0.975 |
| Betacoronavirus | 0.909 / 0.750 | 0.989 / 0.903 | 0.899–0.916 · 0.981–1.000 |
| Mastadenovirus | 0.938 / 0.788 | 0.975 / 0.925 | 0.916–0.966 · 0.962–0.989 |
| Betapolyomavirus | 0.986 / 0.861 | 0.992 / 0.925 | 0.983–0.989 · 0.983–1.000 |
| Rotavirus | 0.966 / 0.928 | 1.000 / 0.864 | 0.966 · 0.993–1.000 |
| Bocaparvovirus | 0.971 / 0.798 | 0.997 / 0.933 | 0.966–0.978 · 0.993–1.000 |

**Corrected reading.** Genus-level miscalibration is real, but its direction depends on the campaign:
- Enterovirus is under-covered in 2024 only.
- Betacoronavirus is under-covered in 2022-23 and over-covered in 2024.

"Enterovirus intervals are too narrow, most others too wide" holds for 2024 only. The ADR-008 decision and the
next-step note are unchanged. Figure: paper Fig 5c, `notebooks/paper1/B2_multisite_benchmarks.ipynb`.
