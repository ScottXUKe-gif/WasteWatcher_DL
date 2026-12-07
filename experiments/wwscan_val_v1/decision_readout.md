# wwscan_val_v1 — ADR-017 / ADR-017a external validation readout

**Run.** All 426 / 426 frozen WastewaterSCAN (`PRJNA1438722`) paired-end runs processed cleanly (`0` missing).
Four-benchmark evaluation ran as SLURM job `17144552` (`r813u09n09`, elapsed `00:03:03`, commit `5beb9a0`, **after**
ADR-017a was committed). Analysis & inline figures: `notebooks/17_wwscan_external_validation.ipynb`.

**Panel (`tables/panel_facts.csv`).** 14 sites across 11 U.S. states × 22 consecutive half-week slots (`2026-01-08` to
`2026-03-23`), 287 / 308 observed site-slots (93.2% occupancy), **1,745 panel genera** (≥ 50% prevalence in first 10
slots).

## Preregistered Gates (`tables/gates.csv`, ADR-017a)

| Gate | Metric | Value | 95% CI / detail | Rule | Passed |
|---|---|---:|---|---|---|
| **B2a** | `ridge_combo` vs `local_level` Task B skill | **+10.55%** | `[+7.09%, +14.0%]`, **13 / 14 sites** | > 3%, CI low > 0, ≥ 11/14 sites | **yes** |
| **B2b** | `t_lr` NLL gain over `indep` | **+0.2533** nats/genus | `gauss_lr` +0.2123; ≈ 442 nats/slot | > +0.05 nats/genus | **yes** |
| **B2c** | Best conditional factor gain over `t_lr` | **+0.000008** nats/genus | `t_lr_cscale` +0.000008; `t_lr_cmean` −0.000034 | < 0.01 nats/genus | **yes** |
| **B3** | Pooled `All virus` Δ borrowing vs Bacteria (`plant` CI) | **−0.0060** | `[−0.0257, +0.0139]` ($n = 159$ viral genera) | CI low > 0 | **no** |

## Benchmark-by-benchmark summary

### B1 — Single-site forecasting (`tables/b1_single_site_comparisons.csv`, 14 raw-date series, 27–33 dates each)
Single-site one-step forecasting saturates near exponential smoothing, as on NHV and TX:
- `v1 (4-way)` beats `Last value` (`+34.6%`, 14/14), `Projected Taxon AR` (`+3.86% [+2.87%, +5.03%]`, 14/14, Holm
  `p < 0.001`), and `Nested history mean` (`+4.46%`, 11/14, Holm `p < 0.001`), but is indistinguishable from `SES`
  (`+0.86% [−0.66%, +2.33%]`, 9/14, Holm `p = 0.15`, MAE `−0.59%`) and `Local-level filter` (`+0.05%`).
- `LocalLevelPLN` beats `Last value` (`+32.8%`, 14/14) and `Fixed five-point mean` (`+3.5%`, 13/14), and is
  statistically indistinguishable from `SES` (`−1.82% [−5.07%, +1.30%]`) and `v1 (4-way)` (`−2.71% [−5.96%, +0.59%]`).

### B2 — Cross-site borrowing and static low-rank $t$ residual structure (`tables/b2_*.csv`)
**3 / 3 gates pass.** Linear same-slot borrowing (`ridge_combo`) improves over `local_level` on **13 / 14 sites**
(`+10.55%`, plant-cluster 95% CI `[+7.09%, +14.0%]`; site range `−0.2%` in Las Vegas NV to `+21.8%` in Rochester MN).
Virtually all remaining joint structure resides in static heavy-tailed low-rank sample covariance (`+0.212` low-rank +
`+0.041` Student-$t$ = `+0.253` nats/genus, ≈ 442 nats/site-slot), while cross-site conditional factor models add
`≤ 0.000008` nats/genus. Scope caveats per ADR-017a §4 apply (10.5 winter weeks, 9/14 single-site states, non-causal
cross-cohort comparison).

### B3 — Abundance-stratified borrowing spectrum (`tables/b3_borrowing_boot.csv`, `tables/b3_genus.csv`)
**Primary Gate B3 fails.** Pooled `All virus` ($n = 159$ genera) shows no borrowing excess over Bacteria (`−0.0060`,
`plant` CI `[−0.0257, +0.0139]`, `two_way` `[−0.0281, +0.0156]`). Secondary subgroups agree (`Phage` `−0.0020`,
`Other virus` `−0.0125`, `Human-virus panel` `−0.0080`). Viruses still gain from cross-site borrowing (human-virus
panel mean $b = 0.122$, led by `Rotavirus 0.209`, `Sapovirus 0.152`, `Betacoronavirus 0.150`), at roughly the same rate
as Bacteria (`0.108` overall, `0.130` in tier 4).

**Consequence for Paper 1 (strictly per ADR-017a §4):** The viral borrowing excess over Bacteria **did not replicate on
WastewaterSCAN**, and the reason **cannot be distinguished** among cohort/geography, half-weekly vs weekly cadence,
sequencing depth, and taxonomic-database shift (whose Aitchison shift ratio is `1.10` in the TX bridge). The Texas
viral borrowing excess must therefore be reported as a **single-source, externally unreplicated finding**.

### B4 — Orthogonal Mahalanobis sample QC (descriptive only, not gated; `tables/b4_qc_assoc.csv`, `tables/b4_qc_cells.csv`)
Descriptive within-site Spearman correlations (plant-cluster 95% CIs) across 259 scored cells:
- **`|log10_depth|`:** `d_par` $\rho = 0.112$ `[−0.006, +0.243]`, `d_perp` $\rho = 0.063$ `[−0.047, +0.169]`. The 95% CI
  for `d_par` **excludes `|ρ| ≥ 0.25`** (ruling out a moderate-to-strong depth correlation, rather than proving zero
  association).
- **`zero_frac`:** `d_perp` $\rho = +0.462$ `[+0.309, +0.619]` vs `d_par` $\rho = +0.058$ `[−0.068, +0.195]`.
- **`|euk_share|`:** `d_par` $\rho = +0.291$ `[+0.158, +0.410]`, `d_perp` $\rho = +0.178$ `[+0.100, +0.270]` (note:
  under `k2_standard_20240904`, Eukaryota consists almost entirely of host/human reads).
- **Flags:** 7 of 259 scored cells (2.7%) exceed the 99th-percentile $F$ threshold, including normal-depth compositional
  outliers (`CA_Los_Angeles 2026-02-12`: `q/G = 5.36`, `d_par = 5.19`, `d_perp = 5.36`, depth `−0.11 log10`;
  `TX_Garland 2026-01-26`: `q/G = 2.43`, depth `+0.05 log10`) alongside low-depth dropouts (`TX_Laredo 2026-02-16`:
  depth `−0.74`, `zero_frac +0.51`).
