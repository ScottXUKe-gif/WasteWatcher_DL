# ADR-014: Display dumps for paper-1 figures — sentinel interval bands and factor-1 loadings

Status: **accepted** 2026-12-05 by the project lead.
- Descriptive only. No model, gate, threshold or cited result of ADR-008 / 008a or ADR-012 changes.
- The two dumps re-execute committed code with committed configs and seeds, and save quantities that were
  computed but not kept.
- No number from them enters the paper's results text. They are drawn in figures, and each figure caption cites
  this ADR.

## Context

`docs/paper1/figure_plan.md` needs two quantities that exist only inside past runs.

1. **Fig 4c: per-cell interval bands and the `local_level` reconstruction for the panel viruses.**
   `experiments/sentinel_v1/real/tables/trajectories_2024.csv` stores `truth`, `recon` (`ridge_combo`) and
   `visited` only. The sentinel prediction files were not kept. In `sentinel_calib.intervals`, coverage uses the
   half-width k_t · sd_g · √f. Of its parts:
   - k_t is stored per week in `path_2024.csv`;
   - sd_g (from the frozen W, d) and the per-cell staleness Δt are not stored.
2. **Fig 6 or supplement: genus loadings of shared factor 1.**
   - ADR-012 reports factor-1 scores. In 2024 their |ρ| with the within-plant Eukaryota share is 0.49.
   - The loadings W are refitted inside each fold and were never saved.
   - The factor is stable across folds: `cos_f1` ≈ 1.000 in `experiments/qc_decomp_v1/real/tables/fits_*.csv`.

## Dump 1 — sentinel bands (2024, C50 and P-sentinel)

**Run.** A new script, `scripts/dump_sentinel_bands.py`, calls the same functions in the same order as
`scripts/run_sentinel_calib.py`:
- `R.fit`, `R.deploy`, `C.replay_residuals`, `C.fit_gamma`, `C.pseudo_targets`, `C.intervals`;
- with `experiments/sentinel_calib_v1/config.yaml` unchanged, campaign 2024, scenarios C50 and P-sentinel (one
  draw each, so the seed is `seed + 0`), variant `S+D`.

No file in `src/` changes.

**Output.** `experiments/sentinel_bands_v1/tables/bands_2024.csv`, for the 10 ADR-007 panel viruses (all 10, so
that no later choice depends on the dump). Every target cell is on the CLR scale. Columns:
- `scenario`, `plant`, `week`, `genus`, `dt`;
- `truth`, `ridge_combo`, `local_level`;
- `lo80`, `hi80`, `lo95`, `hi95`.

The half-width is k_t · sd_g · √(s0 (1 + γ (Δt − 1))), which is exactly the quantity `intervals` compares |e|
with. It is mapped to CLR with the plant × genus calibration SD; the centre is mapped with the mean.

**Consistency checks (both must hold, or nothing is drawn).**
1. Coverage recomputed from the bands, over **all** genera, equals the committed `S+D` counts **exactly, per
   genus**: `n_target`, `cov80` and `cov95` in `experiments/sentinel_calib_v1/real/tables/genus_2024.csv`. Summed
   over genera these are 155,190 / 122,431 / 145,768 (C50) and 175,882 / 138,922 / 164,693 (P-sentinel).
   - The pooled fractions then equal `summary.csv`: 0.7889 / 0.9393 (C50) and 0.7899 / 0.9364 (P-sentinel).
2. `ridge_combo` on target cells equals `recon` in `experiments/sentinel_v1/real/tables/trajectories_2024.csv`, to
   1e-10.

## Dump 2 — factor-1 loadings (both campaigns)

**Run.** A new script, `scripts/dump_factor_loadings.py`, repeats the fold loop of `scripts/run_qc_decomp.py`
(`real`):
- with `experiments/qc_decomp_v1/config.yaml` unchanged;
- fitting the same `CJ.fit_models` per fold;
- applying the same sign alignment to fold 0.

**Output.** `experiments/factor_loadings_v1/tables/loadings_{2022-23,2024}.csv`: for each panel genus, the
sign-aligned loadings on factors 1–3 per fold, their mean and SD over folds, plus genus name, domain, class and
abundance quintile. A second table lists the top 20 genera by |mean factor-1 loading| per campaign, and a figure
shows the loading distribution by domain.

**Scale.** W is on the z scale of the ridge residuals after shrinkage α. Loadings are reported as fitted, and
also normalised to unit norm per fold.

**Consistency checks (both must hold, or nothing is reported).**
1. Per fold, K, α and ν equal `qc_decomp_v1/real/tables/fits_*.csv` exactly.
2. Factor-1 scores recomputed from the dumped W, d equal `f1` in `qc_decomp_v1/real/tables/cells_*.csv`, to 1e-10.

**Reading limit (fixed now).** The loadings say which genera move together in a plant-week's shared deviation.
- They do not say why.
- Any reading in terms of taxonomy or Eukaryota content stays descriptive.
- No new test is run on them.

## Run and outputs

- One sbatch job: partition day, account gerstein, BEGIN/END/FAIL mail. Expected time is a few minutes; past runs
  took about 1.5 min per campaign for sentinel_calib and 50 s for qc_decomp.
- Each output folder gets `tables/`, `figures/` and a short `readout.md` with the consistency checks.
- The bands are drawn in `notebooks/paper1/B2_multisite_benchmarks.ipynb`, Fig 4c. The loadings are drawn there
  in Fig 6 or the supplement.

## Out of scope

- Other scenarios and draws.
- Variants other than `S+D`.
- Per-genus recalibration.
- Any test on the loadings.
- Any change to an accepted readout.
