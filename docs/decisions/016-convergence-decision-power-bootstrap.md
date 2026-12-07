# ADR-016: Paper-1 convergence analyses — virus decision metrics (A), reduced-sampling power analysis (B), and plant/week block bootstrap for the borrowing spectrum (C)

Status: **accepted** 2026-12-07 by the project lead. Zero new external data; builds strictly on committed TX panels
and existing predictions from `impute_v1a` (ADR-006a), `sentinel_v1` (ADR-007a), and `synchrony_v1` (ADR-012 C).
No prior gate or number is altered.

## Context

Three targeted gaps limit the operational and statistical strength of Paper 1's multi-site conclusions:

1. **Operational interpretability (A).** `sentinel_v1` evaluates human-virus reconstructions by CLR MSE and Pearson $r$
   ($r = 0.26\text{–}0.42$ on unsampled weeks), which does not directly answer public-health decision questions such as
   trend direction accuracy or surge-threshold alerting.
2. **Inconclusive sampling-design comparison (B).** `sentinel_v1` Gate 4 (`C50 / P-sentinel` MSE ratio
   `0.772 [0.547, 1.340]`) is inconclusive because TX 2024 has only 21 plants and 12 evaluation weeks. Quantifying the
   $(P, W_{\text{eval}})$ sample size required for 80% power turns an inconclusive test into a concrete network-design
   guideline.
3. **Bootstrap dependence in the borrowing spectrum (C).** `synchrony_v1` (ADR-012 C) resampled genera independently,
   noting that shared plants and weeks understate uncertainty.

## Part A — Public-health decision metrics on the 10 human-virus genera (`experiments/decision_metrics_v1/`)

**Data and consistency check.** Re-executes `sentinel_run.fit` and `sentinel_run.deploy` (task B, draw 0) for both TX
campaigns (`2022-23`: `C50`, `C33`; `2024`: `C50`, `C33`, `P-sentinel`, `P-random` draw 0) with the committed
`sentinel_v1/config.yaml` and asserts `max |ridge_combo - recon| < 1e-10` against `sentinel_v1/real/tables/trajectories_*.csv`.
This supplies apples-to-apples causal `ridge_combo`, `local_level`, and `carry` trajectories for the 10 ADR-007 human
viruses on the exact same cells.

**Strictly causal operational metrics** (all baselines/thresholds use calibration weeks `[0, cal_end)` only):
1. **Trend direction accuracy.** At evaluation week $t$, define the trailing 3-week reference mean $\bar{y}_{t-3:t-1}$
   (on the observed/reconstructed operational series for the model, and on the true series for ground truth). A week is
   classified as rising ($y_t > \bar{y}_{t-3:t-1}$) or falling ($\le$). Report overall accuracy and balanced accuracy at
   both **network-mean level** (weekly mean across observed plants per virus) and **plant-week level** (full trajectory
   and unsampled nowcast weeks only).
2. **Surge-threshold alerting.** Define a surge event causally as $z_{p,t,g} > \tau$ ($\tau = 1.0$ primary, i.e., 1
   shrunk calibration SD above calibration mean; $\tau \in \{0.75, 1.5\}$ sensitivity). Report AUROC (from continuous
   $\hat{z}$), sensitivity (recall), specificity, precision, F1, and median surge-onset detection lag (weeks) at both
   network-mean and plant-week levels.
3. **Uncertainty.** Plant-cluster bootstrap (2,000 draws) on plant-level metrics; per-virus summary across all 10 genera.

**Reading rule (descriptive, no model gate).** Reports whether `ridge_combo` improves trend accuracy and surge AUROC
over `local_level` / `carry` (95% plant-cluster CI of difference > 0), and states honestly the gap between network-mean
utility and single-plant unsampled-week alerting limits.

## Part B — Power analysis for reduced-sampling network design (`experiments/sentinel_power_v1/`)

**Question.** At the effect structure observed in TX 2024 (`C50` vs `P-sentinel` full-window MSE ratio ≈ 0.77), what
network size ($P$ plants × $W_{\text{eval}}$ evaluation weeks) achieves ≥ 80% statistical power to distinguish halving
cadence (`C50`) from dropping non-sentinel plants (`P-sentinel`) under the ADR-007 plant-cluster bootstrap rule
(two-sided 95% CI excludes 1)?

**Two complementary estimators:**
1. **TX-2024 variance-component resampling (primary grid).** Extract the exact observed `(plant, week)` full-window
   mean squared errors $L_{p,w}^{(\text{C50})}$ and $L_{p,w}^{(\text{Psen})}$ from TX 2024 deployment (`ridge_combo`,
   task B). Decompose each plant's series into its plant-level mean and weekly deviations so that scaling $P$ (resampling
   cities/plants with replacement preserving the kept/dropped sentinel structure) and scaling $W_{\text{eval}}$
   (moving-block resampling of weeks, block = 2) separates between-plant heterogeneity from temporal length. Evaluate
   power over $P \in \{10, 21, 40, 60, 80, 120\}$ × $W_{\text{eval}} \in \{12, 26, 52, 104\}$ (400 Monte Carlo replicates
   per cell, each scored with a 1,000-draw plant-cluster bootstrap).
2. **End-to-end generative verification.** On a compact TX-calibrated spatiotemporal panel generator ($G = 120$ genera,
   low-rank $t$ residuals $\nu = 10$, city + state weekly shocks calibrated to TX 2024 skill and ratio), run full
   calibrate-then-deploy `ridge_combo` fitting at representative grid points ($P \in \{21, 60, 100\}$ ×
   $W_{\text{eval}} \in \{12, 26, 52\}$) to verify agreement with the resampling power curve.

**Output.** `tables/power_grid.csv`, `tables/power_generative_check.csv`, `tables/tx2024_variance_decomp.csv`, and
`figures/power_heatmap.png`.

## Part C — Plant/week block bootstrap for the borrowing spectrum (`experiments/synchrony_boot_v1/`)

**Consistency check.** Reconstruct per-(cell, genus) squared errors from `impute_v1a/real/predictions/{2022-23,2024}.npz`
(task B, 5 folds) and assert exact agreement (`max |diff| < 1e-12`) with `experiments/synchrony_v1/tables/genus.csv`
and `stratified.csv`.

**Bootstrap schemes ($B = 2{,}000$, fixed seed):**
1. `genus` (original ADR-012 C): resample genera within `(quintile, group)`.
2. `plant`: cluster-resample the $P$ plants with replacement and recompute every genus's $b_g^*$ and $\Delta_{\text{group}}^*$.
3. `week_block`: moving-block resample panel weeks (block = 2) and recompute $b_g^*$ and $\Delta_{\text{group}}^*$.
4. `two_way`: simultaneously resample plants AND genera within `(quintile, group)` (accounts for both shared-sample
   cross-genus dependence and small viral group counts).

**Reading rule.** A taxon group's borrowing advantage over Bacteria is **robust to sample dependence** if its 95% CI
excludes 0 with the same sign in both campaigns under `plant`, `week_block`, and `two_way` bootstraps.

**Outputs.** `experiments/{decision_metrics_v1,sentinel_power_v1,synchrony_boot_v1}/{config.yaml,tables/,figures/,decision_readout.md}`.
