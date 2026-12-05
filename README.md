# WasteWatcher_DL

**What is predictable in wastewater metagenome time series.** The study looks at three sources: a plant's own
past, the same week at other plants, and calibrated uncertainty under reduced sampling.

The repository holds the code, preregistrations, results and notebooks of paper 1. Draft outline, with the source
of every number: `docs/paper1/outline.md`.

| Module | Question | Code | Data |
|---|---|---|---|
| **A** — single-site forecasting | Does a plant's own past predict next week beyond smoothing? | `third_party/microbe_quant/`, the microbe-quant core vendored read-only at `23bdd4b` (ADR-013) | New Haven (development), 28 Texas plant series (external) |
| **B** — cross-site reconstruction | Do other plants' same-week samples reconstruct an unsampled plant-week? With what calibrated uncertainty? | `src/wwdl/` | Texas plant panels, 2022-23 (10 plants) and 2024 (21 plants) |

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
| `mq_reference` | 013 | Module A frozen outputs (New Haven `9748cfa`, TX `23bdd4b`), see `PROVENANCE.md` | — |
| `mq_repro_v1` | 013 | The vendored core reproduces `mq_reference` (max diff 1.1e-14) | `14_mq_reproduction` |
| `v1_tx_validation` | 005 | First TX validation run of the frozen v1 (kept as record) | removed; now `14_mq_reproduction` |
| `impute_v1a` | 006 / 006a | Module B point model: `ridge_combo` vs `local_level`; deep model ≤ 0.15% headroom | `06_impute_v1a` |
| `headroom_v3` | exploratory, no gate | Residual structure: static, heavy-tailed, low-rank | `07_headroom_probe` |
| `sentinel_v1` | 007 / 007a | Reduced-sampling simulation (cadence vs plants, sentinel choice) | `08_sentinel_v1` |
| `sentinel_calib_v1` | 008 / 008a | `S+D` online conformal recalibration: in band in 6/6 scenarios | `09_sentinel_calib_v1` |
| `qc_decomp_v1` | 012 A | Sample QC by exact Mahalanobis decomposition | `13_applications_qc_synchrony` |
| `synchrony_v1` | 012 C | Abundance-stratified borrowing gain by taxon group | `13_applications_qc_synchrony` |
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

## Environments

Two Python environments. Only CSV files cross between them.

| Environment | Python | Used for |
|---|---|---|
| `wwdl` (conda, `pip install -e .`) | 3.10 | `src/wwdl`, scripts, notebooks, tests |
| `.venv-mq` (gitignored) | 3.12.3 | the vendored microbe-quant stages |

```bash
# Module B
pip install -e . && pytest

# Module A environment (once)
python3.12 -m venv .venv-mq && .venv-mq/bin/pip install -r envs/mq-requirements.txt
PYTHONPATH=$PWD/third_party/microbe_quant/src .venv-mq/bin/python -m pytest third_party/microbe_quant/tests
```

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
