# ADR-019: Semi-synthetic detection limits of `wwdl qc` by raw-count perturbation injection

- **Date:** 2026-12-09
- **Status:** Accepted 2026-12-09. Committed before any injection run.
- **Depends on:** ADR-012 A (`qc_decomp_v1`, TX), ADR-017 / 017a (`wwscan_val_v1`, B4 descriptive), commit `168805f`
  (cross-fold factor sign alignment in `wwdl.qc_tool`).
- **Paper role:** Supplement only. The real-data QC results stay "candidate anomalies"; this ADR adds detection limits
  under known, injected perturbations. It does not turn real-data flags into validated detections.

## 1. Scope

There are no laboratory-failure labels for TX or WastewaterSCAN. Real flags (TX 2024: 8 of 367 scored plant-weeks,
`qc_decomp_v1`; WastewaterSCAN: 7 of 259 site-slots, B4) therefore cannot be scored for precision or recall. This ADR
injects perturbations of known type and size into the **raw count tables**, reruns the full QC pipeline, and measures
how well `wwdl qc` and simpler scores rank the injected cells.

Calibrated exceedance alerting (the earlier "Part B") is **out of scope**. The low recall of the raw `+1.0 SD`
threshold (ADR-018) is explained in one Discussion sentence and is not addressed in Paper 1.

## 2. Data and pipeline (frozen)

- **Cohorts:** TX 2024 (weekly plant-weeks) and WastewaterSCAN (half-week site-slots, `freq = "halfwk"`).
  TX 2022–23 is not used.
- **Pipeline:** `wwdl.qc_tool.run_panel_qc` (the `wwdl qc` deliverable), defaults: `min_prevalence = 0.5`,
  `folds = 5`, `flag_quantile = 0.99`. Fold assignment is fixed at `seed = 0` for every injection seed, so seeds
  differ only in the injection.
- **Cells:** samples are summed into (plant, slot) cells before injection; the tool's panel spans all observed
  slots (WastewaterSCAN: 24 slots, 261 scored cells, vs 22 slots and 259 cells in B4).
- **Consistency check (descriptive):** on the unperturbed tables, report the Spearman correlation between
  `run_panel_qc` `q_per_genus` and the committed `qc_decomp_v1` (TX 2024) / B4 (WastewaterSCAN) scores per cell.

## 3. Injection protocol

For each cohort, perturbation type, strength and seed `s ∈ {0, …, 19}`:

1. **Target cells.** Draw `round(0.05 × n_scored)` cells uniformly from the scored (interior) cells, **excluding**
   the cells flagged by `run_panel_qc` on the unperturbed table. This exclusion uses only real data and is fixed
   before any injection.
2. **Perturb** each target cell's composition π (raw counts / depth N), as defined in §4.
3. **Resample every cell, injected or not.** Under T1–T3, injected cells are redrawn as `Multinomial(N, π)` from
   their perturbed π. Under T4, only injected cells are binomially thinned with probability p. In every type,
   non-injected cells are redrawn as `Multinomial(N, π)` from their own unperturbed π at their original depth N.
   All cells then pass the same Bracken floor `c[c < 10] = 0`, so resampling and the floor do not mark injected
   cells.
4. **Contaminated table.** The whole table, including injected cells, goes to the pipeline. Injected cells also enter
   other folds' training data, as real anomalies would.
5. **Labels.** Injected cells are positives; all other scored cells are negatives.

## 4. Perturbation types

| Type | Simulates | Construction | Strengths |
|---|---|---|---|
| **T1** | Sample swap, cross-matrix contamination, extraction drift | π ← (1 − α) π + α π_donor, where the donor is a uniformly drawn observed cell from a **different** site; depth N kept | α ∈ {0.05, **0.10**, 0.25, 0.50} |
| **T2** | Host / eukaryotic DNA taking up the read budget | Multiply all Eukaryota genera in π by m, renormalise; depth N kept | m ∈ {**3**, 6, 12} |
| **T3** | Genus-specific library bias or dropout | Draw 5% of the cell's nonzero genera; set half to 0 and multiply half by m; renormalise; depth N kept | m ∈ {5, 10, 20} |
| **T4** | Failed library (positive control for depth) | Binomial thinning of every count with probability p; depth not restored | p ∈ {0.20, 0.10, 0.05} |

**T2 on WastewaterSCAN.** Under `k2_standard_20240904` the WastewaterSCAN panel holds only 2 Eukaryota genera, which
are mainly human DNA. TX holds a broad eukaryotic set. WastewaterSCAN T2 is therefore read as "human-DNA increase"
and reported as a detection-limit curve only. It is not compared with TX T2 and not gated.

## 5. Scores compared

All scores are computed on the same contaminated table, with the same folds and the same fold-kept genera:

1. **`depth_only`:** |log10 N − plant median of log10 N|, the median taken over the plant's visible cells in the
   fold.
2. **`zero_frac_only`:** |zero fraction over fold-kept genera − plant median|, the median taken over the plant's
   visible cells in the fold.

As for the other scores, nothing from a fold's held-out cells enters its plant medians.
3. **`clr_pca_euclid`:** PCA residual (SPE) of the plant-centred CLR vector. The plant means and K principal
   components (K as in `run_panel_qc`) are fitted on the fold's visible cells.
4. **`ridge_diag`:** the `ridge_combo` held-out residual, each genus divided by its residual SD on the fold's
   pseudo-targets, then summed in squares and divided by G. It is `wwdl qc` with the low-rank *t* covariance removed.
5. **`wwdl qc`:** `q_per_genus`; components `d_par` (δ²∥) and `d_perp` (δ²⊥) are reported.

## 6. Metrics

- **Primary:** PR-AUC (average precision) per seed.
- **Reported:** AUROC; recall at FPR = 5%; precision and recall at the default `F_{0.99}` flag threshold (report
  only, not gated).

## 7. Gate Q1 (preregistered; each cell judged and reported separately)

| Gate cell | Cohort | Perturbation |
|---|---|---|
| Q1-a | TX 2024 | T1, α = 0.10 |
| Q1-b | WastewaterSCAN | T1, α = 0.10 |
| Q1-c | TX 2024 | T2, m = 3 |

A gate cell **passes** if `wwdl qc` meets both conditions:

1. Against **`ridge_diag`:** mean ΔPR-AUC over 20 seeds > 0.05, and higher PR-AUC in ≥ 16 / 20 seeds.
2. Against **each** of `depth_only`, `zero_frac_only`, `clr_pca_euclid`: mean ΔPR-AUC > 0.10, and higher PR-AUC in
   ≥ 16 / 20 seeds.

All other cohort × type × strength combinations are reported as detection-limit curves and are not judged.

## 8. Sanity check Q2 (not a gate)

The orthogonal decomposition should separate shared from genus-specific shifts. On both cohorts, compare the median
log(δ²∥ / δ²⊥) of injected cells under T1 (α = 0.50) with T3 (m = 10). Expected: T1 higher in ≥ 16 / 20 seeds;
the Wilcoxon p-value is reported. A failure is reported as an implementation or identifiability issue. It is not a
scientific result.

## 9. Sensitivity (reported, not gated)

Recompute PR-AUC with the real flagged cells (§3 step 1) removed from the negatives. `wwdl qc` may rank these real
anomalies high, and the primary analysis counts them as false positives, so it is conservative for `wwdl qc`.

## 10. Reading rules

1. **Q1 cell passes:** the supplement may state that, under this injection model, `wwdl qc` ranks normal-depth
   shifts of this type and size above both the diagonal-residual ablation and the naive scores.
2. **Q1 cell fails:** reported as is, including when `wwdl qc` beats the naive scores but not `ridge_diag`. In that
   case the low-rank covariance adds no detection value at that strength.
3. **Wording in every case:** "detection limits under semi-synthetic perturbation". Real-data flags in the main
   text remain "candidate anomalies".
4. No strength, threshold or score is changed after results are seen.

## 11. Implementation and outputs

| File | Role |
|---|---|
| `src/wwdl/qc_injection.py` | Cell table and T1–T4 injectors (resample all cells, 10-read floor) |
| `src/wwdl/qc_injection_scores.py` | `wwdl qc` score (identical to `run_panel_qc`) and the 4 comparison scores |
| `scripts/run_qc_injection.py` | One SLURM array task per cohort × type × strength (26 tasks), 20 seeds each |
| `scripts/summarize_qc_injection.py` | Gate Q1, curves, Q2, sensitivity, consistency |
| `experiments/qc_injection_v1/{config.yaml,run.sbatch}` | Frozen config; SLURM job (`day`, account `gerstein`, mail BEGIN/END/FAIL) |
| `experiments/qc_injection_v1/tables/` | `per_seed.csv`, `gates.csv`, `curves.csv`, `q2_sanity.csv`, `sensitivity.csv`, `consistency.csv` |
| `experiments/qc_injection_v1/decision_readout.md` | Readout under §10 |
| `tests/test_qc_injection.py` | Depth preserved (T1–T3); 10-read floor; non-injected cells resampled the same way; no labels reach scorers |
| `notebooks/19_qc_injection_detection_limits.ipynb` | Inline analysis and figures (detection-limit curves, Q2, per-seed ΔPR-AUC) |
