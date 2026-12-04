# ADR-010a: Empirical-Bayes shrinkage of the genus scale; toy rerun on new seeds

Status: **accepted** 2026-12-04 by the project lead. Amends ADR-010. The metrics, decision rules, thresholds, real-data design
and leakage requirements of ADR-010 are unchanged, except where stated below.

## What went wrong

The ADR-010 toy step (`experiments/sentinel_gcal_v1/toy/decision_readout.md`, SLURM 17081894, seeds 0–2) passed
`noshift` and failed `shift`. On `shift`, the mean Δ ratio `Sg+D` / `S+D` was 0.764 against the limit of 0.70.
No real-data run took place. The diagnosis uses toy data only (`toy/tables/diag_oracle_floor.csv`):

- **The toy has room.** With the non-causal oracle τ (the evaluation targets' own robust genus scale), the ratio is
  0.535.
- **The fixed shrinkage is too strong for the pool sizes.** Above the binomial floor (Δ ≈ 0.017 with about 100
  targets per genus), `Sg+D` removes half of the removable excess.
  - With m0 = 50, the weight n / (n + m0) is 0.32–0.50 over weeks 21–28 and 0.66 in the last week.
  - In weeks 16–20 there are fewer than 20 pseudo cells, so τ = 1.
- **m0 = 50 was a guess.** It was not derived from the data or from the noise of the scale estimate. It is the
  only free parameter of the method.

## Change

The fixed weight n / (n + m0) is replaced by an empirical-Bayes weight. It is estimated at each target week t from
the pseudo targets of weeks < t only. Everything else in `Sg+D` is as in ADR-010: robust ratio ρ, pooled
conformal k on |u| / τ, density with T Σ T and c_t refitted, and τ = 1 with fewer than 20 pseudo cells.

1. **Sampling variance of log ρ_g,t.** Let n_g,t be the number of pseudo cells observed for genus g. Then
   v_g,t = 1.36 / n_g,t.
   - This is the asymptotic variance of the log sample median of |Z|, 1 / (4 n f(m)² m²) with m = 0.6745.
   - The constant is fixed now. Under t tails it is slightly larger (about 1.38 at ν = 15).
   - The variance of the common denominator is ignored; it is pooled over all genera.
2. **Between-genus variance, by moments, truncated at zero.**

   σ²_b,t = max( Var_g(log ρ_g,t) − mean_g(v_g,t), 0 )

   Var and mean are taken over genera with n_g,t > 0.
3. **Weight and scale.**
   - w_g,t = σ²_b,t / (σ²_b,t + v_g,t);
   - log τ_g,t = w_g,t · log ρ_g,t.

   Shrinkage is toward log τ = 0, as in ADR-010. The mean of log ρ is close to 0 because ρ is normalised by the
   all-genus median, and any common scale is absorbed by k.
4. **No signal.** If σ²_b,t = 0, then w = 0, τ = 1, and `Sg+D` reduces to `S+D` exactly.

**Clarification of ADR-010.** n in the weight is the per-genus count of observed pseudo cells. It equals the
number of pseudo-target cells when every genus is observed, which is always the case in the toy.

**Variants reported.**
- `frozen`;
- `S+D`;
- `Sg+D` (empirical Bayes, primary);
- `Sg+D_m50`, the ADR-010 fixed weight, descriptive only.

The m0 = 20 and m0 = 200 sensitivity runs are dropped.

## Toy rerun

- Same runs (`shift`, `noshift`), same requirements and limits (≤ 0.70 and ≤ 1.05, pooled coverage in both bands).
- **New seeds 3, 4, 5**, so that the change is not judged on the seeds that showed the failure.
- The seed 0–2 results are moved to `toy/adr010_step/` and kept as the record of the ADR-010 step.
- The diagnostic (oracle τ, binomial floor) is rerun on the new seeds and reported. It is not gated.
- If either requirement fails, the real step does not run, and `S+D` stays with the genus-level miscalibration
  reported as a limit. There is no further amendment for this question.

## Real data: one note on rule 2

The plant-cluster bootstrap repeats plants, which adds noise to the per-genus coverage and raises Δ in both
variants. On the toy the bootstrap distribution of the ratio lies above the point estimate (for example shift_0:
0.789, CI [0.769, 0.867]). For rule 2 (CI upper bound < 1), this bias is conservative. The rule is unchanged;
the point ratio and the CI are both reported, with this note.

## Tests added

- σ²_b,t = 0 gives τ = 1 for all genera, and `Sg+D` equals `S+D` (coverage, NLL, k).
- The weight and σ²_b,t at t do not change when any cell at weeks ≥ t is corrupted (existing leakage test extended).
- A planted per-genus scale (0.6 / 1.0 / 1.6) is recovered within ±15% in a large synthetic sample.
- Homogeneous genera in a large sample give σ²_b,t close to 0 and τ within ±5% of 1.
