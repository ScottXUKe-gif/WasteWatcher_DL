# factor_loadings_v1 — readout (ADR-014, dump 2)

**Status.** Descriptive display dump. No test is run on the loadings, and no ADR-012 result changes.

**Run.**
- Job 17112202 (`experiments/sentinel_bands_v1/run.sbatch`) at commit fd67791. The log ends `ALL CHECKS PASS`.
- `scripts/dump_factor_loadings.py <campaign>` repeated the fold loop of `run_qc_decomp.py` (real) with
  `qc_decomp_v1/config.yaml` unchanged.

## Consistency checks (`tables/checks_<campaign>.csv`)

| Campaign | K, α, ν equal `fits_*.csv` (5 folds) | max \|f1 − cells f1\| | \|cos\| of factor 1 with fold 0, folds 1–4 |
|---|---|---|---|
| 2022-23 | yes | 4.4e-16 | 0.933, 0.977, 0.971, 0.971 |
| 2024 | yes | 4.4e-16 | 0.883, 0.854, 0.874, 0.883 |

Both checks required by ADR-014 hold.

**Correction to ADR-014's context.** The ADR said `cos_f1` ≈ 1.000. That held only for fold 0, which is the
reference. Folds 1–4 give 0.93–0.98 (2022-23) and 0.85–0.88 (2024). Factor 1 is stable in direction, less so in
2024. The fold SD is kept in `loadings_*.csv` (`f1_sd`).

## Output

- `tables/loadings_<campaign>.csv`: one row per panel genus (1,154 / 1,478). Columns:
  - sign-aligned loadings on factors 1–3 per fold;
  - mean, SD and unit-norm mean;
  - genus, domain, class and abundance quintile.
- `tables/top20_<campaign>.csv`: the 20 genera with the largest |mean factor-1 loading|.
- `figures/loadings_<campaign>.png`: loading distribution by domain, and the top 20. Paper version: Fig 6d in
  `notebooks/paper1/B2_multisite_benchmarks.ipynb`.

## Description (no test; the sign of a factor is arbitrary)

| Campaign | Mean unit-norm f1 loading: Bacteria (n) | Eukaryota (n) | Archaea (n) |
|---|---|---|---|
| 2022-23 | −0.0097 (1045) | +0.0385 (74) | −0.0068 (6) |
| 2024 | +0.0062 (1287) | −0.0110 (144) | +0.0083 (8) |

- **2022-23.**
  - One end: abundant gut anaerobes, mostly Q4–Q5 (Clostridia, Negativicutes, Bacteroidia, Desulfovibrionia).
  - Other end: Eukaryota (Macrophomina, Aspergillus) and environmental bacteria (Streptomyces, Bradyrhizobium,
    Micromonospora).
- **2024.** The top 20 is almost all gut anaerobes on one side. Eukaryota sit on the other side as a group.
- **Across campaigns.** Both oppose gut anaerobes to Eukaryota, with opposite signs.

**Reading limit (ADR-014).**
- This says which genera move together in a plant-week's shared deviation, not why.
- It is consistent with ADR-012's factor-1 association with Eukaryota share, and adds no test.
