# impute_v1a toy gate (ADR-006 Step 1, rerun under ADR-006a): PASS

Jobs: SLURM 16988876 (6 tasks; HEAD 7ccc683 plus the uncommitted ADR-006a fix, committed unchanged as 5b3b9c4), `null` and `both` × toy seeds 0–2.
Source: `toy/tables/gates.csv`, `toy/tables/skill.csv` (means over the three toy seeds).

| Setting | Task | Gate | Value | Pass |
|---|---|---|---|---|
| both | A | `gt_impute` skill vs `ridge_combo` ≥ −0.01 | +0.0113 | yes |
| both | B | `gt_impute` skill vs `ridge_combo` ≥ −0.01 | +0.0124 | yes |
| null | A | `gt_impute` skill vs `ridge_combo` ≥ −0.01 | −0.0000 | yes |
| null | B | `gt_impute` skill vs `ridge_combo` ≥ −0.01 | +0.0004 | yes |
| both | A | `ridge_combo` beats plant mean | +0.222 | yes |
| both | B | `ridge_combo` beats plant mean | +0.193 | yes |

The anchored transformer does not overfit on noise and recovers about 1% over the linear ceiling where a planted
non-linear signal exists. The real step was run.
