# sentinel_v1 real step — decision readout

Run: SLURM 17010634, commit 5dda57c plus the uncommitted sentinel code. Preregistration: ADR-007, amended by
ADR-007a (panel start at ≥90% coverage, shrunk unbiased SD). Toy step passed first (`../toy/decision_readout.md`).
Analysis and figures: `notebooks/08_sentinel_v1.ipynb`, `figures/`. All numbers below are from `tables/`.

Panels: 2024 has 21 plants and 22 weeks, calibration weeks 1–10. 2022-23 starts at panel week 7, giving 34 weeks,
calibration of 16 weeks, and 18 evaluation weeks.

## Gates (task B, `ridge_combo`; `tables/gates.csv`)

| Rule | Dataset | Scenario | Value | 95% CI | Passed |
|---|---|---|---|---|---|
| 1 skill vs local_level > 0.03, CI low > 0 | 2022-23 | C50 | +0.079 | [+0.068, +0.089] | yes |
| | 2022-23 | C33 | +0.069 | [+0.052, +0.086] | yes |
| | 2024 | C50 | +0.047 | [−0.009, +0.099] | **no** |
| | 2024 | C33 | +0.020 | [−0.039, +0.072] | **no** |
| | 2024 | P-sentinel | +0.095 | [+0.068, +0.117] | yes |
| | 2024 | P-random | +0.086 | [+0.067, +0.103] | yes |
| 2 coverage 80% in [0.75, 0.85], 95% in [0.92, 0.98] | 2022-23 | C50 | 0.769 / 0.908 | | **no** |
| | 2022-23 | C33 | 0.771 / 0.910 | | **no** |
| | 2024 | C50 | 0.800 / 0.925 | | yes |
| | 2024 | C33 | 0.790 / 0.918 | | **no** |
| | 2024 | P-sentinel | 0.740 / 0.889 | | **no** |
| | 2024 | P-random | 0.774 / 0.909 | | **no** |
| 3 MSE ratio P-sentinel / P-random, CI < 1 | 2024 | | 0.977 | [0.558, 1.375] | **no** |
| 4 MSE ratio C50 / P-sentinel, CI excludes 1 | 2024 | | 0.772 | [0.547, 1.340] | **inconclusive** |

Visited fraction of the observed evaluation cells (`tables/fits_*.csv`): C50 0.490, C33 0.340, P-sentinel
0.422, P-random mean 0.429. For 2022-23: C50 0.497, C33 0.328.

## What the rules say

1. **Spatial borrowing pays when a plant's own series is thin or absent.** It passes in the plant-cut scenarios
   and in 2022-23 cadence, where it is better on 10 of 10 plants. It fails in 2024 cadence: 13 of 21 plants are
   better under C50 and 9 of 21 under C33.
2. **The joint predictive is not calibrated.** The 95% intervals under-cover in 5 of 6 scenarios. The 80% intervals
   are inside their band except in P-sentinel. The model is fitted on a replay with at most 5 masked weeks and
   then frozen for 12–18 weeks. ADR-007 named this as a limit; it is now a measured failure.
3. **Choosing the best-covered plant per city does not beat random plant cuts.** 26 of 50 random draws have lower
   MSE than P-sentinel (`notebooks/08`, §5).
4. **Cadence vs plants is not resolved by the gate.** The point estimate favours C50, which also had a slightly
   larger budget. The CI is wide because P-sentinel's error is concentrated on its 12 dropped plants.

## Descriptive (not gated)

Virus-panel trajectories over the evaluation weeks (`tables/trajectory_measures.csv`, plant-cluster bootstrap).
The ADR-007 measure averages over plants with at least one nowcast week, and counts sampled weeks, which equal the
truth:

| | Pearson r | Peak-week error (weeks) | Relative AUC error |
|---|---|---|---|
| 2024 C50 | 0.71 [0.67, 0.74] | 1.95 | 0.16 |
| 2024 C33 | 0.56 [0.51, 0.61] | 2.47 | 0.22 |
| 2024 P-sentinel (12 dropped plants) | 0.32 [0.24, 0.40] | 3.68 | 0.34 |
| 2024 P-random (draw 0, 12 dropped plants) | 0.31 [0.26, 0.37] | 3.54 | 0.35 |
| 2022-23 C50 | 0.74 [0.69, 0.79] | 2.40 | 0.10 |
| 2022-23 C33 | 0.53 [0.45, 0.62] | 3.65 | 0.16 |

The cadence and plant-cut rows of this table are not on one basis. The views below were added after the first
readout (`tables/trajectory_r_views.csv`, `figures/trajectory_r_views_and_lag.png`):

| | Full trajectory, all plants | Nowcast weeks only |
|---|---|---|
| 2024 C50 | 0.71 [0.67, 0.74] | 0.35 [0.26, 0.43] |
| 2024 C33 | 0.56 [0.51, 0.61] | 0.29 [0.22, 0.36] |
| 2024 P-sentinel | 0.61 [0.46, 0.76] | 0.32 [0.24, 0.39] |
| 2024 P-random (draw 0) | 0.61 [0.46, 0.76] | 0.31 [0.26, 0.37] |
| 2022-23 C50 | 0.74 [0.69, 0.79] | 0.42 [0.29, 0.56] |
| 2022-23 C33 | 0.53 [0.45, 0.62] | 0.26 [0.12, 0.42] |

- **Network level.** Cadence cuts keep more of the curves than plant cuts (0.71 vs 0.61 in 2024). Every plant
  keeps half of its weeks; under plant cuts, 9 plants are exact and 12 lose their curve
  (`figures/traj_2024_Psentinel.png`).
- **Week level.** The model's own predictions follow the virus curves weakly in every scenario (r 0.26–0.42).
- **Lag** (`tables/nowcast_lag.csv`, cadence scenarios). The nowcast error moves by −0.57 to −0.68 per unit of
  true change since the plant's last sample. This does not distinguish a model defect from unpredictable
  week-to-week noise, which an MSE-optimal nowcast also shrinks.

`offset_spatial` is worse than `local_level` in both P scenarios: target MSE 1.115 vs 0.878 (P-sentinel) and
1.107 vs 0.900 (P-random). Under the P scenarios, tasks A and B are identical by construction, because dropped
plants have no visible evaluation weeks.

## Consequences

- Paper 1 can state:
  - cross-plant borrowing reduces nowcast error by about 7–10% where it passes;
  - at network level, reduced cadence keeps more of the virus curves than dropping plants;
  - week-level nowcasts of virus genera are weak (r 0.26–0.42 on nowcast weeks);
  - the sentinel rule as specified is no better than chance.
- The calibration failure stands for this run. Fixing it needs a new ADR, for example covariance or interval
  inflation as a function of weeks since the plant's last visit, preregistered and checked on the toy first.
  The thresholds of this ADR are not changed.
- Whether per-genus temporal dynamics (e.g. a per-genus process variance) track the virus curves better is
  open. It needs its own ADR, scored on the virus panel. The headline MSE averages over about 1,400 genera, so
  it would not show a gain on 10 virus genera.
