# sentinel_gcal_v1 toy check — ADR-010a readout (final)

**Run.** SLURM 17083249, commit f073be4 plus the uncommitted ADR-010 / 010a code. Seeds 3, 4, 5 (ADR-010a).

**Toy panels.** As in the ADR-010 step: 40 weeks, 300 genera, calibration window 16 weeks, setting `both`, C50.
- `shift`: per-genus noise SD factors 0.6 / 1.0 / 1.6 from week 16.
- `noshift`: no change.

The ADR-010 step (fixed m0 = 50, seeds 0–2) is archived in `adr010_step/`.

## Requirements (`tables/gates.csv`)

| Run | Requirement | Result | Passed |
|---|---|---|---|
| shift | mean Δ(`Sg+D`) / mean Δ(`S+D`) ≤ 0.70; pooled coverage in both bands | ratio **0.7019** (0.0293 / 0.0417); coverage 0.815 / 0.954 | **no** |
| noshift | ratio ≤ 1.05; pooled coverage in both bands | 0.838; coverage 0.820 / 0.960 | yes |

**Gate arithmetic.** The ratio is taken of Δ averaged over the 3 seeds, as in the ADR-010 step.
- It misses the limit by 0.002.
- Per-seed ratios (`tables/dispersion.csv`): 0.675, 0.722, 0.712.

**Decision under ADR-010a.** The real step does not run, and `S+D` (ADR-008) stays the interval method for
paper 1. The genus-level miscalibration is reported as a limit. ADR-010a rules out a further amendment on this
question.

## What the toy shows (descriptive)

**1. Empirical Bayes did what it was meant to do, and is better than the fixed m0 on the same seeds.**

| Run | Δ `S+D` | Δ `Sg+D` (EB) | Δ `Sg+D_m50` | Δ oracle τ | Binomial floor |
|---|---|---|---|---|---|
| shift | 0.0417 | 0.0293 | 0.0320 | 0.0222 | 0.0170 |
| noshift | 0.0290 | 0.0243 | 0.0241 | 0.0211 | 0.0170 |

Sources: `tables/summary.csv`, `tables/diag_oracle_floor.csv`.

**Share removed.** Above the binomial floor, EB removes 63% of the excess that the oracle τ can remove on
`shift`: (0.0417 − 0.0293) / (0.0417 − 0.0222). The fixed m0 removes 50%.

**2. σ²_b separates the runs** (`tables/path_*.csv`, seed 3):

| Run | σ²_b, weeks 21–39 | Weight at 106 cells |
|---|---|---|
| shift | 0.055–0.064 | about 0.81 |
| noshift | 0.020–0.023 | about 0.61 |

**3. Genera are not homogeneous even without a planted shift.** σ²_b stays above 0 on `noshift`, and `Sg+D` lowers
Δ there too (0.029 → 0.024; ratio 0.84). The calibration-window scale sd_g is itself noisy (about 100 replay
targets per genus). This matches the real-data addendum, where 42–52% of genera were outside [0.92, 0.98].

**4. No pooled harm, better density, every factor group moves toward 0.95.**
- NLL per genus: shift 1.9472 → 1.9102 nats; noshift 1.8704 → 1.8610 nats.
- Shift cov95 by factor (`tables/groups.csv`):
  - 0.6: 0.989 → 0.976;
  - 1.0: 0.968 → 0.959;
  - 1.6: 0.903 → 0.926.

## How this enters paper 1

- **Main text.** The interval method is `S+D`, with its 6/6 pooled calibration.
- **Limit.** Pooled calibration hides genus-level miscalibration (ADR-008 addendum).
- **Supplement.** The genus-shrunk recalibration and this toy:
  - it reduces genus dispersion by about 30% without pooled harm;
  - it falls just short of the preregistered 30% reduction;
  - with roughly 100 pseudo targets per genus, at most about half of the dispersion above the binomial floor is
    removable by any genus scale (oracle ratio 0.53).

  It is reported as a near miss, not as a method.
