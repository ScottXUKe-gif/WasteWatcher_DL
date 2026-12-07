# ADR-015: Native single-site forecasting subpackage (`wwdl.single_site`)

Status: **accepted** 2026-12-07 by the project lead. Engineering and unification only. No model, gate, or paper-1
result changes; the goal is to replace the separate vendored `microbe-quant` execution environment (`.venv-mq`,
Python 3.12) with a native, single-environment implementation inside `src/wwdl/single_site/`.

## Context

Under ADR-013, single-site forecasting (New Haven development series and 28 Texas external plant series) ran inside a
separate read-only copy under `third_party/microbe_quant/` in `.venv-mq` (Python 3.12 + `pyarrow`), with CSV tables
bridging to `wwdl` (Python 3.10). That split created two issues:

1. **Packaging and naming.** The name `microbe-quant` was a historical folder name, not a separate method; paper 1
   presents one unified framework (`wwdl`) covering both single-site temporal ceilings (`LocalLevelPLN`, 4-way
   shrinkage ensemble, classical comparators) and multi-site same-week reconstruction / QC.
2. **Extensibility.** Upcoming external validation (e.g. WastewaterSCAN `PRJNA1438722`) needs to run both single-site
   and multi-site evaluations natively inside `wwdl` without maintaining two Python environments.

## Decision

1. **Native subpackage (`src/wwdl/single_site/`).** Re-implement the single-site forecasting core cleanly in `wwdl`
   under Rule 7 (< 200 lines per file, single responsibility, no `pyarrow` dependency — `SiteSeries` saves `series.npz`
   and `taxa.csv`):
   - `config.py`: `DatasetConfig`, `ForecastConfig`, `EvalConfig`, `SingleSiteConfig`.
   - `io.py`, `series.py`: `read_h5ad_counts`, `SiteSeries`, `PlantSeries`, `build_site_series`, `prepare_series`,
     `tx_plant_series`, `reference_mask`, `calibration_pseudocount`, `clr_transform`.
   - `components.py`: CLR projection, online Welford AR(1) statistics, shrunk/ridge AR, gap-aware local-level filter,
     trailing window means, mean-deviation baseline.
   - `pln.py`: 2-parameter Poisson-lognormal local-level state-space model (`LocalLevelPLN`).
   - `forecasters.py`: nested 4-way shrinkage ensemble (`v1 (4-way)`) and classical comparators (`SES`, `Ridge VAR(1)`).
   - `backtest.py`, `eval.py`: rolling-origin backtests, moving-block and cluster bootstrap inference, Holm / BH
     adjustments, abundance-tier strata.
2. **Runner and parity check.**
   - `scripts/run_single_site.py` + `experiments/single_site_v1/config.yaml` run New Haven and Texas in the single
     `wwdl` environment, writing tables to `experiments/single_site_v1/tables/{new_haven,texas}/`.
   - `scripts/check_single_site_parity.py` verifies parity against `experiments/mq_reference/tables/` under the same
     ADR-013 tolerance classes:
     - **Class 1 (deterministic point estimates, non-PLN):** max |diff| < 1e-10, 0 NaN mismatches.
     - **Class 2 (`LocalLevelPLN`, Nelder–Mead):** reported without hard gate; verify sign and rounding agreement.
     - **Class 3 (bootstrap CIs and p-values, non-PLN):** max |diff| < 1e-10, identical seeds.
   - `tests/test_single_site.py` verifies mathematical identities, serialization roundtrips, and strict future-corruption
     invariance (no leakage) for both classical models and `LocalLevelPLN`.
3. **Provenance preservation.** `third_party/microbe_quant/` and `experiments/mq_reference/` remain untouched as
   read-only provenance records; all active execution, tests, and paper-1 documentation switch to `wwdl.single_site`
   and `experiments/single_site_v1/` once parity passes. AutoARIMA and TimesFM 3.0 remain archived frozen external
   benchmarks in `experiments/mq_reference/tables/new_haven/paired_vs_v1.csv`.

## Out of scope

- Changing any hyperparameter grid, seed, or statistical test of the single-site benchmark.
- Rerunning AutoARIMA or TimesFM 3.0.
- External cohort downloads (covered by a separate ADR in Step 3).
