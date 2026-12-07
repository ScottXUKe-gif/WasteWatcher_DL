# sentinel_power_v1 — ADR-016 B readout

**Run.** `python scripts/run_sentinel_power.py experiments/sentinel_power_v1/config.yaml` (single `wwdl` env).
**Consistency.** Exact `(plant, week)` error extraction reproduces `experiments/sentinel_v1/real/tables/gates.csv` Gate 4 (`C50 / P-sentinel` MSE ratio = `0.77225`) to `4.44e-16` (`tables/tx2024_variance_decomp.csv`).

## 1. Why TX 2024 (`P = 21, W_eval = 12`) was inconclusive (`tables/tx2024_variance_decomp.csv`)

Under `P-sentinel`, 9 kept sentinel plants have exact error `0` while 12 dropped plants carry all reconstruction error (`mean = 0.811` among dropped plants, dropped between-plant variance `0.138`). As a result, **between-plant full-window MSE variance is 11.6× larger under `P-sentinel` (`0.245`) than under `C50` (`0.021`)**. Under plant-cluster inference, that site-level variance floor does not shrink as campaign duration $W_{\text{eval}}$ increases.

## 2. Power across network size $P$ × duration $W_{\text{eval}}$ (`tables/power_grid.csv`, `figures/power_heatmap.png`)

Empirical power $P(\text{95\% CI upper} < 1)$ at TX 2024's observed effect structure (`ratio ≈ 0.77`, 400 replicates × 1,000 plant-cluster bootstrap draws per cell):

| Plants $P$ | 12 weeks | 26 weeks | 52 weeks | 104 weeks |
|---:|---:|---:|---:|---:|
| 10 | 0.5% | 0.0% | 0.0% | 0.0% |
| **21 (TX 2024)** | **0.8%** | **1.0%** | **0.2%** | **0.8%** |
| 40 | 10.5% | 10.8% | 10.5% | 9.2% |
| 60 | 23.8% | 25.8% | 23.0% | 21.0% |
| 80 | 56.5% | 60.5% | 62.0% | 63.8% |
| 100 | 71.2% | 73.2% | 76.0% | 78.8% |
| **120** | **88.2%** | **92.5%** | **93.5%** | **93.2%** |
| 160 | 96.5% | 97.5% | 98.5% | 99.5% |

## 3. End-to-end generative verification (`tables/power_generative_check.csv`)

Running full calibrate-then-deploy `ridge_combo` refits on TX-calibrated synthetic panels (`G = 30`, `cal_end = 10`, 25 reps, observed median ratio `0.72`):
- `P = 21, W_eval = 12`: **0%** power (`0/25`);
- `P = 60, W_eval = 20` and `P = 100, W_eval = 20`: **100%** power (`25/25`) under lower synthetic plant heterogeneity.

## Takeaway for surveillance design

1. **Plants, not weeks, are the binding bottleneck.** Extending a 21-plant network from 12 weeks to 2 full years (104 weeks) leaves power near 1%, because site-level heterogeneity under plant dropping dominates the ratio CI.
2. **Actionable sample-size threshold.** At TX 2024's empirical effect size (`ratio ≈ 0.77`) and heterogeneity, reaching ≥ 80% statistical power to separate halving cadence from dropping plants by full-window MSE requires **~105–120 plants** (national-scale network), even with a 12–26 week evaluation window.
3. **Practical implication.** Smaller state-level programs (10–30 plants) should therefore decide between cadence reduction and site dropping using operational criteria—such as preserving local surge onset detection across all sites (`decision_metrics_v1`: 61–82% within ±1 week under `C50` vs 44% under `P-sentinel`)—rather than expecting an empirical MSE ratio test to resolve the choice.
