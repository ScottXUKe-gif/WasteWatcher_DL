# sentinel_v1 toy check — decision readout

Run: SLURM 17010624, commit 5dda57c plus the uncommitted sentinel code (`src/wwdl/sentinel_{masks,run}.py`,
`scripts/{run,summarize}_sentinel.py`). Normalisation follows ADR-007a (unbiased SD shrunk with n0 = 5).
Toy panels: 10 plants in cities of 4 and 6, 40 weeks, 300 genera, calibration window 16 weeks; scenario C50,
task B (nowcast). Three toy seeds per setting.

## Gate (ADR-007, toy step)

| setting | skill of ridge_combo vs local_level (mean of 3 seeds) | rule | passed |
|---|---|---|---|
| both | +0.0254 | > 0.0 | yes |
| null | +0.0000 | within ±0.01 | yes |

Source: `tables/gates.csv`, per seed in `tables/summary.csv`.

Per seed (`tables/summary.csv`), skill vs local_level with its plant-cluster bootstrap 95% interval:

- both: +0.025 [+0.006, +0.041], +0.019 [+0.011, +0.024], +0.033 [+0.021, +0.043]
- null: −0.002 [−0.005, −0.000], −0.000 [−0.002, +0.001], +0.003 [+0.002, +0.004]

## Calibration (not a toy gate, reported for the real step)

Marginal t-interval coverage of the ridge residuals (`tables/summary.csv`): 80% intervals 0.813–0.830,
95% intervals 0.949–0.957, across all six panels. Both lie inside the real-data gate ranges [0.75, 0.85] and
[0.92, 0.98].

## Fits

`tables/fits_*.csv`: 66–70 replay pseudo targets per panel, K = 12–13, α = 0.1, ν = 50 or ∞
(the toy noise is Gaussian, so a large ν is expected).

## Reading

The pipeline (replay, frozen deployment, shrunk normalisation, scoring) finds spatial borrowing when the toy
has it and does not invent it when it has none. The gain in `both` is small (about 2.5% of local_level's MSE)
because the toy's shared city signal is weak next to its plant-level noise; the gate only requires the sign.
The toy step passes, so the real step runs under ADR-007's rules unchanged.
