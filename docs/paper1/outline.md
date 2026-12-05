# Paper 1 — outline, figures, tables and claim provenance (draft 2026-12-05, two-module version)

Every number cites a committed file in this repository. Paths are relative to the repo root. "Derived" marks a
number computed from a cited table, with the arithmetic given.

Module A results come from microbe-quant. Its outputs are not under version control there.
- ADR-013 (accepted) archives them in `experiments/mq_reference/tables/`, with the producing commit and SHA-256.
  Those are New Haven at `9748cfa` and TX from the tree committed as `23bdd4b`.
- It vendors the code at `23bdd4b` into `third_party/microbe_quant/`. `experiments/mq_repro_v1/` shows that this
  code reproduces the archive: max |diff| 1.1e-14, and 0 on TX.
- All Module A numbers cite `experiments/mq_reference/tables/`.
- The first TX run in `experiments/v1_tx_validation/` agrees on points and pooled intervals. Its per-campaign
  intervals differ by ≤ 0.002.
- AutoARIMA and TimesFM are frozen external benchmarks from `9748cfa`, and are not rerun.

## Working title and story

**Working title.** *What is predictable in wastewater metagenome time series: single-site dynamics, cross-site
reconstruction under reduced sampling, and calibrated uncertainty.*

**Story (two modules, one question: which information source carries learnable signal).**

**A. A plant's own past (single-site forecasting; microbe-quant).**
- On New Haven (development data, not independent validation), count-aware shrinkage ensembles (v1) and a
  2-parameter Poisson-lognormal local-level model (PLN) are the best one-step forecasters; foundation and AR
  models are not.
- Frozen and applied unchanged to 28 Texas plant series, v1 keeps its ranking: +6.7% vs Projected Taxon AR, +1.0%
  vs SES. On TX the simpler PLN is at least as good as v1 overall and in every abundance tier. On New Haven, v1 is
  ahead of PLN (+0.87%, 15 of 25 dates; derived CI [−1.0, +2.1] includes 0, `notebooks/paper1/A2`).
- On the multi-plant TX panels, the gain over exponential smoothing is small and, in 2022-23, not distinguishable
  from zero.

**B. The same week at other plants (WasteWatcher).**
- A 7-weight linear combination (`ridge_combo`) of the plant's own past and same-week city / state means beats the
  plant-only smoother on every plant.
- Its residual is a static, heavy-tailed, low-rank sample-level structure.
- In a preregistered calibrate-then-deploy simulation of reduced sampling:
  - borrowing pays where a plant's own series is thin;
  - halving visit cadence vs dropping plants is not resolved: the preregistered MSE ratio is inconclusive, and the
    virus-curve r favours cadence only descriptively, with overlapping CIs and a slightly larger budget;
  - choosing sentinels by coverage is no better than chance.
- Frozen intervals drift. A parameter-free online conformal recalibration (`S+D`) restores the preregistered
  bands in 6 of 6 scenarios.
- Applications:
  - an exact decomposition of each sample's Mahalanobis distance gives a QC score. Neither part tracks depth. Both
    the shared and the genus-specific part track the within-plant Eukaryota read share, so that association is
    not specific to the shared factor;
  - at equal abundance, phage, other viruses and Eukaryota gain more from borrowing than bacteria. The genus
    bootstrap understates the uncertainty (ADR-012). Why this happens (for example, regional epidemic
    synchrony) is not tested.

**Wording constraint.** New Haven and TX differ at once in:
- taxonomic level (species-level reference units vs genera);
- capture protocol;
- single vs multiple plants;
- depth;
- reporting floor (TX counts are 0 or ≥ 10).

The A → B contrast is therefore an observed contrast, not a mechanism. The paper does not say "depth or
censoring causes" anything.

## Main figures

| Fig | Content | Source files |
|---|---|---|
| 1 | Data and design: New Haven series; TX panels (2022-23 10 × 34 after ADR-007a, 2024 21 × 22); calibrate-then-deploy timeline; four scenarios | `notebooks/02_tx_data_overview.ipynb`; ADR-007 / 007a; new schematic |
| 2 | Module A: single-site one-step forecasting, New Haven (development) and TX (external, ADR-005), by abundance tier | `experiments/mq_reference/tables/{new_haven/paired_vs_v1.csv, texas/v1_vs_comparators.csv, texas/tier_reduction.csv}`; figures to redraw from these (first-run figures: `experiments/v1_tx_validation/figures/`) |
| 3 | Module B: same-week borrowing and residual structure | `experiments/baseline_v2/tables/decision.csv`; `experiments/impute_v1a/real/figures/`, `tables/gates.csv`, `ridge_weights.csv`; `experiments/headroom_v3/figures/ladder_nll.png`, `latent_factors_2024_A.png` |
| 4 | Reduced-sampling simulation | `experiments/sentinel_v1/real/figures/mse_by_scenario.png`, `paired_plant_ridge_vs_local_level.png`, `sentinel_vs_random_draws.png`, `traj_2024_C50.png`, `traj_2024_Psentinel.png`, `trajectory_r_views_and_lag.png` |
| 5 | Calibration: frozen drift, `S+D` recovery, per-genus coverage (limit) | `experiments/sentinel_calib_v1/real/figures/coverage_by_variant.png`, `coverage_by_week.png`, `recalibration_path.png`, `coverage_by_genus.png` |
| 6 | Applications: QC decomposition and borrowing spectrum | `experiments/qc_decomp_v1/real/figures/assoc_forest.png`, `flag_trajectories.png`; `experiments/synchrony_v1/figures/borrowing_by_group.png`, `genus_b_and_virus_panel.png` |

**Polish before submission.**
- Overlapping labels in `genus_b_and_virus_panel.png`.
- One colour scheme across all figures.
- Final figures are rebuilt from the tables.

## Main tables

| Table | Content | Source |
|---|---|---|
| 1 | Preregistered decisions: ADR, question, rule, outcome (ADR-002 to ADR-012) | `docs/decisions/*` and each decision readout |
| 2 | Module A: v1 vs comparators, New Haven (development) and TX (external) | `experiments/mq_reference/tables/new_haven/paired_vs_v1.csv`, `texas/v1_vs_comparators.csv` |
| 3 | Module B sentinel simulation: skill, coverage (frozen / `S+D`), trajectory r | `experiments/sentinel_v1/real/tables/gates.csv`, `trajectory_r_views.csv`; `experiments/sentinel_calib_v1/real/tables/gates.csv`, `summary.csv` |
| 4 (or supplement) | Bounds on what more could be gained | see "Bounds" below |

## Claims and evidence

### Data

- **TX raw data.** 826 samples, 4,448 genera, 2.0–72.9 M reads per sample (median 14.3 M). Source:
  `notebooks/02_tx_data_overview.ipynb`, cell 2.
- **Plants.** 25 plants are attached in the raw data. The analysis panels have 10 (2022-23) and 21 (2024) plants;
  the 10 plants of 2022-23 all reappear in 2024, so there are 21 distinct plants. Source:
  `experiments/data_facts_v1/tables/plants.csv`, `panels.csv`.
- **Panel sizes.**
  - 2022-23: 10 plants in 2 cities × 40 weeks, 342 observed plant-weeks. The sentinel panel starts at week index 6
    (ADR-007a), leaving 34 weeks.
  - 2024: 21 plants in 9 cities × 22 weeks, 409 observed plant-weeks.

  Source: `experiments/data_facts_v1/tables/panels.csv`.
- **Panel genera.** 1,154 (2022-23) and 1,478 (2024). Source: `experiments/baseline_v2/decision_readout.md`.
- **Count floor.** The smallest positive raw count is 10 (no positive count below 10 in any of the 826 samples).
  The CLR pseudocount (half the plant-week's smallest positive count) is therefore 5–6.5 (2022-23) and 5–7.5 (2024).
  - Per-genus median panel counts: median 165 / 185; ≤ 5 for 1.4% / 0.1% of genera.
  - Zero cells: 11.1% / 8.0%.

  Source: `experiments/data_facts_v1/tables/count_floor.csv`, `count_floor_genus.csv`; figure `figures/count_floor.png`.

### Module A — single-site forecasting

- **New Haven** (development; v1 MSE reduction vs comparator, 25 dates):
  - SES +4.65%;
  - Nested history mean +4.63%;
  - Projected Taxon AR +3.26%;
  - AutoARIMA +17.90%;
  - TimesFM 3.0 +6.57%;
  - PLN +0.87%.

  Source: `experiments/mq_reference/tables/new_haven/paired_vs_v1.csv`. It was written 2026-11-18 at commit
  9748cfa, and is regenerated by `experiments/mq_repro_v1/`. AutoARIMA and TimesFM are frozen, not rerun.
- **TX** (external, ADR-005; 28 series, 247 targets). v1 vs:
  - Projected Taxon AR +6.7% [+5.0, +8.3] (28/28 series);
  - Nested history mean +2.4%;
  - SES +1.0% [+0.1, +1.8] (Holm p 0.0345);
  - PLN −0.7% [−1.7, +0.6].

  PLN is better than v1 in all 6 abundance tiers (−0.2% to −3.8%). Source:
  `experiments/mq_reference/tables/texas/v1_vs_comparators.csv`, `tier_reduction.csv`.
- **Small and not significant in 2022-23.** v1 vs SES is +0.03% [−0.8, +0.8] in 2022-23; the gain comes from the
  short 2024 series. Source: `experiments/mq_reference/tables/texas/v1_vs_comparators.csv` (scope 2022-23).
- **Other model classes.** Among the models compared in baseline_v2 (pooled AR, cross-plant AR, Chronos-Bolt,
  Chronos-2), none beats EWMA. Example: Chronos-2 −0.014 [−0.058, 0.029] (2022-23) and −0.073 [−0.196, −0.008]
  (2024). Source: `experiments/baseline_v2/tables/decision.csv`.
  - This statement is limited to those models; it does not cover v1 or PLN.
- **MSE only.** On MAE, v1 loses to SES (−1.0%) and PLN (−1.1%) on TX, and to TimesFM 3.0 on New Haven (−3.3%; MSE +6.6%; `mq_reference/tables/new_haven/paired_vs_v1.csv`, `MAE_reduction_pct`). Source:
  `experiments/mq_reference/tables/texas/v1_vs_comparators.csv` (`mae_reduction`).

### Module B — imputation and nowcast

- **`ridge_combo` vs `local_level`** (fold z scale):
  - impute: +6.4% / +6.6% (2022-23 / 2024);
  - nowcast: +16.8% / +13.6%;
  - better on 10/10 and 21/21 plants.

  Source: `experiments/impute_v1a/real/tables/gates.csv`, `per_plant_mse.csv`.
- **Deep model (`gt_impute`).** It gains ≤ 0.15% over `ridge_combo` (`gates.csv`). It used a zero-initialised gate
  (`experiments/lowdepth_v1/toy/decision_readout.md`); the no-headroom conclusion rests on headroom_v3.
- **Residual structure.** Low-rank covariance gains +0.126 to +0.176 nats/genus; t tails a further +0.028 to
  +0.068; conditional models ≤ 0.0005. Source: `experiments/headroom_v3/tables/ladder.csv`.
  - Derived, per plant-week, task B: (0.127 + 0.028) × 1,154 ≈ 179 nats (2022-23) and (0.176 + 0.068) × 1,478 ≈
    361 nats (2024).

### Module B — reduced-sampling simulation

Task B, `ridge_combo`; source `experiments/sentinel_v1/real/tables/gates.csv` unless noted.

- **Borrowing pays** (skill vs local_level > 0.03, CI low > 0): 4 of 6 scenarios.
  - 2022-23: C50 +0.079, C33 +0.069.
  - 2024: P-sentinel +0.095, P-random +0.086.
  - It fails in 2024 cadence: C50 +0.047 [−0.009, 0.099], C33 +0.020.
- **Sentinel choice.** P-sentinel / P-random MSE ratio 0.977 [0.558, 1.375].
- **Cadence vs plants.** C50 / P-sentinel MSE ratio 0.772 [0.547, 1.340], inconclusive.
- **Virus trajectories.** Full-trajectory r in 2024: C50 0.71 [0.67, 0.74] vs P-sentinel 0.61 [0.46, 0.76]. On
  nowcast weeks only, r is 0.26–0.42. Source: `trajectory_r_views.csv`.

### Module B — calibration

- **Frozen intervals.** 95% coverage is 0.889–0.925, out of band in 5 of 6 scenarios. Source:
  `experiments/sentinel_v1/real/tables/gates.csv`.
- **`S+D`.** 95% coverage 0.926–0.939 and 80% coverage 0.772–0.790, in band in 6/6. NLL changes by −0.0001 to
  −0.0006 nats/genus. Source: `experiments/sentinel_calib_v1/real/tables/gates.csv`.
- **Limit: pooled calibration only.** Excluding P-random, 42–52% of genera are outside [0.92, 0.98]. Panel-virus
  miscalibration depends on the campaign (`S+D`, 95% / 80%, P-random excluded):
  - Enterovirus is 0.878 / 0.700 in 2024 but 0.976 / 0.885 in 2022-23.
  - Betacoronavirus is 0.909 / 0.750 in 2022-23 but 0.989 / 0.903 in 2024.

  Source: `experiments/sentinel_calib_v1/real/decision_readout.md` (addendum 2026-12-05). The earlier pooled
  Enterovirus 0.855 is 91% P-random and is not cited. Fig 5c.
- **Genus-level near miss** (supplement). EB `Sg+D` gives a toy ratio of 0.7019 against ≤ 0.70, so the real step
  was not run. Source: `experiments/sentinel_gcal_v1/toy/decision_readout.md`.

### Bounds (what more is available)

| Bound | Value | Source |
|---|---|---|
| Deep model over the linear one | ≤ 0.15% | impute_v1a |
| Conditional factor models | ≤ 0.0005 nats/genus, i.e. ≤ about 0.6 / 0.7 nats per plant-week (× 1,154 / 1,478 genera; compare 179 / 361 for the low-rank t structure) | headroom_v3 |
| Point-model staleness (oracle refit of the 7 weights) | 2022-23 ≤ 1.3%; 2024 2.1–5.4% CLR MSE (6–8% in the second half) | `experiments/sentinel_online_v1/real/step0_readout.md` |
| Genus-level recalibration (oracle τ) | Δ ratio 0.53 on the toy | `experiments/sentinel_gcal_v1/toy/tables/diag_oracle_floor.csv` |
| Single-site temporal layer on TX | v1 vs SES +1.0% [+0.1, +1.8] overall; +0.03% in 2022-23 | `experiments/mq_reference/tables/texas/v1_vs_comparators.csv` |

### Module B — applications

Source: `experiments/qc_decomp_v1/decision_readout.md`, `experiments/synchrony_v1/decision_readout.md`.

- **QC.** The shared factor does not track depth (ρ 0.03 / 0.06). It tracks the within-plant Eukaryota share
  (0.22 / 0.28), as does the genus-specific part (0.25 / 0.25). Factor 1 has |ρ| 0.49 with that share. Zero
  fraction goes with the genus-specific part (0.37 / 0.33).
- **Flags.** 15 flagged plant-weeks (8 / 7), including:
  - BRSV_TX1 / TX2 in the same two weeks, the last two test weeks of 2024;
  - EPS J3 2024-03-25, a low-depth sample.
- **Borrowing spectrum.** At equal abundance, gain over Bacteria:
  - phage +0.075 / +0.087;
  - other virus +0.099 / +0.069;
  - Eukaryota +0.037 / +0.057.

  15 of 20 human-virus genus × campaign pairs are above their quintile's Bacteria mean.

## Why the count layer is not inside `ridge_combo` (discussion / supplement)

Each point is a data fact, not an experiment:
1. TX raw counts are 0 or ≥ 10. A 0 may stand for any count below 10, and a Poisson zero model ignores that
   floor. Why the floor exists (a reporting or classification threshold) is not established here.
2. After the panel's prevalence filter, per-genus median counts are around 170. Poisson noise is small next to CLR
   variation.
3. The single-site temporal gain on TX is ≤ about 1% (v1 vs SES +1.0%; +0.03% in 2022-23). The temporal
   features are only part of the 7 `ridge_combo` weights.

Source for points 1–2: `experiments/data_facts_v1/tables/count_floor.csv`.

## Sections

1. **Introduction.**
   - Which information source carries learnable signal in wastewater metagenome series.
   - Surveillance budgets: visits vs sites.
   - Calibrated reconstruction.
2. **Data.** New Haven (development); TX panels.
3. **Methods.**
   - Module A: CLR, v1, PLN, rolling-origin evaluation (from microbe-quant, unchanged).
   - Module B: normalisation (ADR-006a / 007a), `ridge_combo`, shrunk t low-rank covariance, calibrate-then-deploy,
     `S+D`, QC decomposition, borrowing spectrum.
   - Preregistration practice: ADRs, toy checks, leakage tests.
4. **Results.** In the order of Figures 2–6.
5. **Limits.**
   - New Haven is development data.
   - Pooled calibration only.
   - Weight staleness bound in 2024.
   - Two TX campaigns, one state, one protocol.
   - Weak week-level virus nowcasts.
   - Small virus groups.
   - The A / B contrast is confounded by data differences.
6. **Supplement.** Every failed preregistered rule with its readout; the paper-2 probe archive (ADR-009).

## Open items

- Redraw Module A figures from `experiments/mq_reference/tables/`.
- Paper-1 figure notebooks: rules and figure list in `docs/paper1/figure_plan.md`.
- Choose the target journal; it decides how much of the supplement moves to the main text.
