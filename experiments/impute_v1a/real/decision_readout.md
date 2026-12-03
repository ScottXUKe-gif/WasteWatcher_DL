# impute_v1a real-data decision (ADR-006 Step 2, rerun under ADR-006a)

Jobs: SLURM 16989020 (commit 5b3b9c4), TX campaigns 2022-23 (10 plants × 40 weeks) and 2024 (21 × 22).
Analysis and figures: `notebooks/06_impute_v1a.ipynb`, `real/figures/`.

## Gates (`real/tables/gates.csv`)

| Campaign | Task | Linear model useful (`ridge_combo` vs local level) | Deep model useful (`gt_impute` vs `ridge_combo`) |
|---|---|---|---|
| 2022-23 | A impute | +0.0639 (CI low 0.0517) **PASS** | +0.0002 (CI low 0.0001) FAIL |
| 2022-23 | B nowcast | +0.1681 (CI low 0.1424) **PASS** | +0.0015 (CI low 0.0007) FAIL |
| 2024 | A impute | +0.0662 (CI low 0.0527) **PASS** | +0.0009 (CI low 0.0004) FAIL |
| 2024 | B nowcast | +0.1357 (CI low 0.1217) **PASS** | +0.0005 (CI low 0.0002) FAIL |

Rule (ADR-006): skill > 0.03 with plant-cluster bootstrap CI lower bound > 0.

## Decision

Per ADR-006, **the linear combination is the model to use** for imputation and nowcast in both campaigns. The
deep model is not useful: its gain is consistently positive but at most 0.15%, twenty times below the gate.

## Supporting evidence

- `ridge_combo` beats the local-level smoother on every plant (10/10, 21/21) and in every fold (5/5;
  `real/tables/fold_metrics.csv`) of every panel (plants:
  `real/tables/per_plant_mse.csv`). `gt_impute` beats `ridge_combo` on 8–17 of the plants by fractions of a percent.
- Ridge weights (`real/tables/ridge_weights.csv`): imputation is mostly the plant's two-sided level
  (0.59 / 0.52) plus same-week other plants (city + state 0.43 / 0.70); nowcast is the plant's past plus the
  same-week other plants (city + state 0.55 / 0.80).
- Tier skill (`real/tables/tier_skill.csv`): the linear gain grows with genus abundance (2024 A: +2.6% for the
  rarest fifth, +12.0% for the most abundant); the deep gain is ≤ 0.42% in every tier.
- Residuals `y − ridge_combo` are low-rank across genera: the top 10 components carry 26–37% of the residual
  variance (`real/tables/residual_spectrum.csv`). This is sample-level co-variation that a per-genus point
  estimate cannot use, and the headroom to quantify before ADR-007.

## Effect of the ADR-006a fix

The `impute_v1` outputs were deleted (bug), so no before/after number is cited. Qualitatively, the 2024 task A
linear gate, which had failed under the bug, now passes; the deep gates fail as before.
