# decision_metrics_v1 — ADR-016 A / 016a readout (post-hoc descriptive)

**Status (ADR-016a).** Post-hoc descriptive operational analysis defined after `sentinel_v1` outcomes were observed; not
a confirmatory preregistered gate.

**Run.** `python scripts/run_decision_metrics.py experiments/decision_metrics_v1/config.yaml` (single `wwdl` env).
**Consistency.** Across all 6 `(campaign, scenario)` deployment runs, `ridge_combo` matches `experiments/sentinel_v1/real/tables/trajectories_*.csv` to `max |diff| <= 2.55e-13` (`tables/consistency_checks.csv`).

## 1. Statewide / network-mean surveillance curves (`tables/network_decision_metrics.csv`)

Weekly network mean across observed plants for the 10 human-virus genera (causal trailing 3-week trend; causal surge threshold `z > 0.5` on the network mean):

| Campaign | Scenario | Model | Trend acc | Surge AUROC | Surge sens | Surge F1 |
|---|---|---|---:|---:|---:|---:|
| 2022-23 | C50 | `ridge_combo` | **0.861** | **0.969** | **0.926** | **0.945** |
| 2022-23 | C50 | `local_level` | 0.861 | 0.958 | 0.872 | 0.915 |
| 2022-23 | C33 | `ridge_combo` | **0.789** | **0.909** | **0.831** | **0.891** |
| 2022-23 | C33 | `local_level` | 0.744 | 0.885 | 0.784 | 0.862 |
| 2024 | C50 | `ridge_combo` | **0.850** | **0.968** | **0.742** | **0.836** |
| 2024 | C50 | `local_level` | 0.833 | 0.951 | 0.516 | 0.681 |
| 2024 | C33 | `ridge_combo` | **0.808** | **0.943** | **0.645** | **0.702** |
| 2024 | C33 | `local_level` | 0.792 | 0.922 | 0.290 | 0.439 |
| 2024 | P-sentinel | `ridge_combo` | **0.825** | **0.943** | **0.710** | **0.786** |
| 2024 | P-sentinel | `local_level` | 0.783 | 0.935 | 0.258 | 0.410 |
| 2024 | P-random | `ridge_combo` | **0.833** | **0.949** | **0.742** | **0.793** |
| 2024 | P-random | `local_level` | 0.783 | 0.934 | 0.355 | 0.524 |

At the network level, halving cadence (`C50`) with `ridge_combo` preserves **85–86% trend-direction accuracy** and **0.968–0.969 surge AUROC**, and spatial borrowing roughly doubles 2024 surge recall/F1 over `local_level` under `C33` and `P-sentinel` (e.g. `P-sentinel` F1 `0.786` vs `0.410`).

## 2. Plant-week level (`tables/plant_decision_metrics.csv`, plant-cluster 95% CIs)

`ridge_combo` beats `local_level` in **12 of 12** `(campaign × scenario × view)` comparisons on **both** trend direction accuracy and surge AUROC (all 12 plant-cluster 95% CI lower bounds for `ridge_combo − local_level` are strictly `> 0`, ranging from `+0.018` to `+0.052` for trend accuracy and `+0.007` to `+0.061` for AUROC).

- **Unsampled weeks only (`nowcast_only`, causal `z > 1.0` surge):**
  - Trend accuracy: **61.7–66.0%** (`ridge_combo`) vs **51.6–58.7%** (`local_level`), a **+7 to +10 percentage-point** gain.
  - Surge AUROC: **0.760–0.836** under `C50` (`0.668` under 2024 `P-sentinel`), vs **0.678–0.816** (`0.560`) for `local_level`.
  - **Honest operational limit — fixed-threshold recall under shrinkage:** Applying the raw `+1.0 SD` cutoff directly to MSE-shrunk unsampled point predictions yields low recall in 2024 (`19.1%` in `C50`, `6.6%` in `P-sentinel`), even for viruses with high ranking AUROC (e.g. 2024 `C50` `Rotavirus`: AUROC `0.901`, trend accuracy `73.3%`, raw-threshold recall `0%`, vs `Enterovirus`: AUROC `0.765`, recall `64.9%`; `tables/per_virus_decision_metrics.csv`). Alerting on unsampled weeks therefore requires shrinkage-adjusted thresholds or exceedance probabilities rather than raw point-estimate cutoffs.
- **Surge onset detection (`all_eval`):** Under `C50`, **81.6%** (2022-23) and **61.2%** (2024) of plant-virus surge onsets are detected within ±1 week (median lag **0 weeks**), compared with **43.8%** under 2024 `P-sentinel` (where dropped plants are never physically sampled).
