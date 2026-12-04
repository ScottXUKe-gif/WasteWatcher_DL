# sentinel_gcal_v1 toy check — ADR-010 readout

**Run.** SLURM 17081894, commit 021cdde plus the uncommitted ADR-010 code.

**Toy panels.** 40 weeks, 300 genera, calibration window 16 weeks, setting `both`, C50, 3 seeds per run.
- `shift`: from week 16 on, the noise SD of each genus is multiplied by 0.6, 1.0 or 1.6 (a third each).
- `noshift`: no change.

## Requirements (`tables/gates.csv`)

| Run | Requirement | Result | Passed |
|---|---|---|---|
| shift | mean Δ(`Sg+D`) / Δ(`S+D`) ≤ 0.70; `Sg+D` pooled coverage in both bands | ratio **0.764**; coverage 0.810 / 0.951 | **no** |
| noshift | ratio ≤ 1.05; `Sg+D` pooled coverage in both bands | ratio 0.821; coverage 0.816 / 0.956 | yes |

Δ is computed per seed (the genus factors differ by seed), then averaged over seeds. Per-seed ratios
(`tables/dispersion.csv`): shift 0.789, 0.743, 0.760; noshift 0.767, 0.817, 0.887.

**Under ADR-010 the real step does not run.**

## What works

- **Direction is right.** In every seed, `Sg+D` lowers Δ and the share of genera outside [0.92, 0.98]:
  - shift: Δ 0.043 → 0.033; share outside 65% → 49%;
  - noshift: Δ 0.029 → 0.023; share outside 44% → 33%.
- **No pooled harm.** Coverage stays in both bands in both runs.
- **Density improves.** NLL per genus (`tables/summary.csv`):
  - shift: 1.9525 → 1.9183 nats;
  - noshift: 1.8713 → 1.8629 nats.
- **Groups move toward 0.95** (`tables/groups.csv`, shift, cov95):
  - factor 0.6: 0.988 → 0.978;
  - factor 1.0: 0.970 → 0.963;
  - factor 1.6: 0.895 → 0.912.

## Diagnosis (`tables/diag_oracle_floor.csv`, `scripts/diag_sentinel_gcal_toy.py`)

**Reference points.** Two references, per seed:
- **Oracle τ.** The robust genus scale of the evaluation targets' own errors, unshrunk. It is non-causal and
  bounds what any genus scale can do.
- **Binomial floor.** The Δ if every genus had true coverage 0.95 with its own target count (about 100 per genus).

| Run | Δ `S+D` | Δ `Sg+D` | Δ oracle τ | Binomial floor | Ratio `Sg+D` | Ratio oracle |
|---|---|---|---|---|---|---|
| shift | 0.0430 | 0.0329 | 0.0230 | 0.0170 | 0.764 | **0.535** |
| noshift | 0.0286 | 0.0234 | 0.0215 | 0.0170 | 0.821 | 0.751 |

**1. The toy has room; the requirement was reachable.** With the true genus scale, the ratio is 0.535. Unlike
probe A, the toy design is not the problem.

**2. Shrinkage takes most of the remaining gap.** Above the binomial floor, `S+D` has 0.026 of excess Δ and the
oracle 0.006. `Sg+D` removes half of the removable excess (0.026 → 0.016). The cause is the size of the pseudo-target
pool against m0 = 50 (`tables/path_shift_0.csv`):
- weeks 16–20 (5 of 24): fewer than 20 cells, so τ = 1;
- weeks 21–28: 23–51 cells, weight n / (n + 50) of 0.32–0.50;
- last week: 96 cells, weight 0.66.

The sensitivity variant m0 = 20 gives ratios 0.714, 0.661, 0.692 and m0 = 200 gives 0.917, 0.889, 0.886. These are
descriptive only: m0 was fixed in ADR-010 and is not changed here.

**3. The 0.70 threshold was set without the noise floor.** Δ includes binomial noise of about 0.017 that no method
can remove. The ADR text notes that this makes the ratio understate the reduction, but the threshold was not
derived from it.

**4. Bias in the bootstrap CI.** The plant-cluster bootstrap CI of the ratio lies above the point estimate
(`tables/dispersion.csv`, e.g. shift_0: 0.789 with CI [0.769, 0.867]). Resampling plants with replacement repeats
plants, so the per-genus counts carry more noise; that raises Δ in both variants and pulls the ratio toward 1. For
real rule 2 (CI upper bound < 1) this bias is conservative. It should still be stated in the ADR.

## Options (decision for the project lead; needs ADR-010a either way)

1. **Stop here.** `S+D` stays the interval method. The genus-level miscalibration is reported as a limit, with
   this toy as evidence that a shrunk genus scale helps but needs more pseudo targets than a 22-week window gives.
2. **Empirical-Bayes shrinkage instead of a fixed m0** (recommended). The weight per genus would be
   σ²_b / (σ²_b + v_g), where:
   - v_g ≈ 1.36 / n_g is the sampling variance of the log median |u| (Gaussian approximation);
   - σ²_b is the between-genus variance of log ρ, estimated at each week by moments from the pseudo targets of
     weeks < t only.

   This is still causal and has no free parameter. It shrinks hard when genera are homogeneous (noshift) and less
   when they are not (shift). The toy would be rerun on **new seeds (3, 4, 5)**, so that the fix is not tuned on the
   seeds that showed the failure.
3. **Threshold on excess over the binomial floor** rather than on the raw ratio. I do not recommend this alone: it
   changes a requirement after seeing the result.
