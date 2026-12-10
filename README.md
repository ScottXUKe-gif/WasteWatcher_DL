# WasteWatcher_DL

**What is predictable in wastewater metagenome time series.** The study looks at three sources: a plant's own
past, the same week at other plants, and calibrated uncertainty under reduced sampling.

The repository holds the code, preregistrations, results and notebooks of paper 1. Draft outline, with the source
of every number: `docs/paper1/outline.md`.

| Scope | Question | Code | Data |
|---|---|---|---|
| **Single-site forecasting** | Does a plant's own past predict next week beyond smoothing? | `src/wwdl/single_site/` (ADR-015; native `LocalLevelPLN`, 4-way shrinkage ensemble, classical comparators) | New Haven (development), 28 Texas plant series (external) |
| **Multi-site reconstruction & QC** | Do other plants' same-week samples reconstruct an unsampled plant-week, with calibrated uncertainty and sample QC? | `src/wwdl/` | Texas plant panels, 2022-23 (10 plants) and 2024 (21 plants) |

## Rules and decisions

- **Rules:** `docs/01_rules.md`.
  - Baselines first.
  - Preregister, then run.
  - Every number points to a file.
  - Leakage tests.
  - Small files.
  - Vendored code is read-only.
- **Lessons from the four earlier repositories:** `docs/00_lessons_from_four_repos.md`.
- **Decision records:** `docs/decisions/` (ADR-001 … 013). Each experiment's gate was committed before its result.
  A failed gate stays failed. A changed design gets a new ADR.

## Experiments

Each folder has its config, `tables/`, `figures/` and a `decision_readout.md`. Predictions (`.npz`) stay on gibbs
and are gitignored.

| Experiment | ADR | Role in paper 1 | Notebook |
|---|---|---|---|
| `baseline_v1` | 001 | New Haven baselines | `01_baseline_v1` |
| `baseline_v2` | 002 | TX: no pooled, cross-plant or foundation model beats EWMA | `03_baseline_v2` |
| `single_site_v1` | 015 | Native `wwdl.single_site` reproduction of New Haven + TX (max diff 9.6e-13, single env) | `15_single_site_parity` |
| `mq_reference` | 013 | Archived provenance reference outputs (incl. frozen AutoARIMA / TimesFM 3.0) | — |
| `mq_repro_v1` | 013 | Legacy vendored provenance check (superseded for execution by `single_site_v1`, ADR-015) | `14_mq_reproduction` |
| `v1_tx_validation` | 005 | First TX validation run of the frozen v1 (kept as record) | removed; now `14_mq_reproduction` |
| `impute_v1a` | 006 / 006a | Module B point model: `ridge_combo` vs `local_level`; deep model ≤ 0.15% headroom | `06_impute_v1a` |
| `headroom_v3` | exploratory, no gate | Residual structure: static, heavy-tailed, low-rank | `07_headroom_probe` |
| `sentinel_v1` | 007 / 007a | Reduced-sampling simulation (cadence vs plants, sentinel choice) | `08_sentinel_v1` |
| `sentinel_calib_v1` | 008 / 008a | `S+D` online conformal recalibration: in band in 6/6 scenarios | `09_sentinel_calib_v1` |
| `qc_decomp_v1` | 012 A | Sample QC by exact Mahalanobis decomposition | `13_applications_qc_synchrony` |
| `synchrony_v1` | 012 C | Abundance-stratified borrowing gain by taxon group | `13_applications_qc_synchrony` |
| `decision_metrics_v1` | 016 A / 016a | Post-hoc descriptive virus trend direction, surge AUROC/F1, and onset lag | `16_convergence_decision_power_bootstrap` |
| `sentinel_power_v1` | 016 B / 016a | Post-hoc prospective MDE curves & target-only contrast (`C50` vs `P-sentinel`) | `16_convergence_decision_power_bootstrap` |
| `synchrony_boot_v1` | 016 C | Plant, week-block, and two-way bootstraps for the borrowing spectrum | `16_convergence_decision_power_bootstrap` |
| `wwscan_val_v1` | 017 / 017a | National 11-state WastewaterSCAN validation (B2 3/3 pass, B3 fails, B4 descriptive) + TX bridge | `17_wwscan_external_validation` |
| `wwscan_decision_v1` | 018 | WastewaterSCAN `C50` `nowcast_only` virus decision metrics: primary D1 trend direction fails (both models 56–58%), secondary D2 surge AUROC +0.033 | `18_wwscan_decision_metrics` |
| `qc_injection_v1` | 019 | Supplement: semi-synthetic QC detection limits; Q1 fails 3/3 (weak shifts undetectable by any score); low-rank t helps for genus-specific anomalies, not for host-DNA increases or failed libraries | `19_qc_injection_detection_limits` |
| `sentinel_gcal_v1` | 010 / 010a | Supplement: genus-level recalibration, toy gate failed (0.7019 vs ≤ 0.70) | `11_sentinel_gcal_v1` |
| `sentinel_online_v1` | 011 | Supplement: oracle refit headroom; stop rule met at step 0 | `12_sentinel_online_v1` |
| `gt_v1` | 004 | Supplement: graph transformer, toy gate failed | `04a_gt_model_explained` |
| `impute_v1` | 006 | Superseded by `impute_v1a` (normalisation bug, ADR-006a); config only | — |
| `lowdepth_v1`, `data_inventory_v1` | 009 | Paper-2 probes, paused | — |

`notebooks/02_tx_data_overview` describes the TX data. ADR-003 (CASPER pilot) was withdrawn before any download.
Numbers in this table are taken from each experiment's readout.

## Layout

```
src/wwdl/                 Module B package (data, panels, baselines, imputation, low-rank covariance,
                          sentinel simulation and calibration, applications); every file < 200 lines
scripts/                  one run_*.py (config -> predictions) and summarize_*.py (-> tables) per experiment;
                          check_mq_repro.py
third_party/microbe_quant Module A, verbatim and read-only; VENDOR.md lists commit, SHA-256 and external inputs
experiments/<name>/       config, tables/, figures/, decision_readout.md, run.sbatch
notebooks/                one notebook per experiment, analysis inline
tests/                    unit and leakage tests for wwdl
docs/                     rules, lessons, decisions/, paper1/
data/bin/                 download scripts and data README (data/raw/ is not in git)
envs/mq-requirements.txt  pins for the Module A environment
```

## CLI deliverable (`wwdl`)

After `pip install -e .`, two standalone commands expose the core framework on any wastewater count matrix:

```bash
# 1. Orthogonal Mahalanobis sample QC (flags anomalies missed by sequencing depth alone)
wwdl qc --counts counts.csv --meta meta.csv --out qc_out/
#    -> qc_scores.csv, qc_flags.csv, qc_summary.png

# 2. Single-site one-step CLR forecasting (2-parameter LocalLevelPLN, or --model v1 / ses)
wwdl forecast --counts site_counts.csv --out fc_out/ --model pln
#    -> next_step_forecast.csv, fit_params.json
```

## Environment

All native single-site (`src/wwdl/single_site/`) and multi-site (`src/wwdl/`) experiments run in one Python 3.10 environment (`wwdl`, `pip install -e .`).

```bash
pip install -e . && pytest
```

**Single-site reproduction (`ADR-015`).**
```bash
python scripts/run_single_site.py --config experiments/single_site_v1/config.yaml --only all
python scripts/check_single_site_parity.py --new experiments/single_site_v1/tables --out experiments/single_site_v1/tables
```
(Legacy read-only provenance archive in `third_party/microbe_quant/` and `.venv-mq` is retained only for historical SHA-256 audit per ADR-013; AutoARIMA and TimesFM 3.0 are frozen external benchmarks archived in `experiments/mq_reference/tables/new_haven/`.)

## Reproducing

**Experiments.** Where an experiment has a SLURM job, it runs from the repo root as
`sbatch experiments/<name>/run.sbatch` (or `<name>/{toy,real}/run.sbatch`). The others run their
`scripts/run_*.py` / `summarize_*.py` directly; each readout gives its command. Toy steps come before real data.

**Module A.** `sbatch experiments/mq_repro_v1/run.sbatch` does the following:
1. verifies the vendored hashes;
2. runs the microbe-quant stages 01, 02, 03, 05 and 12;
3. compares the outputs with `experiments/mq_reference/`.

AutoARIMA and TimesFM 3.0 are frozen external benchmarks and are not rerun.

**Data.** Raw data is not in git: `data/raw/` holds the New Haven h5ad and the TX Bracken genus counts. Download
scripts and sources are in `data/bin/`. The vendored configs read the New Haven h5ad and the TX counts from
absolute paths on gibbs (see `third_party/microbe_quant/VENDOR.md`).
