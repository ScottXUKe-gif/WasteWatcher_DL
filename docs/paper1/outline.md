# Paper 1 — outline, figures, tables, and claim provenance (method-first 6-figure architecture, 2026-12-07)

> **Review checkpoint.** This outline and its companion [figure_plan.md](figure_plan.md) fix the paper narrative,
> main-figure allocation, preregistered-vs-post-hoc boundaries, and exact table provenance **before** redrawing figures
> or rewriting `paper1_manuscript_skeleton.tex`. Every cited number traces to a committed CSV/readout in this
> repository (to be verified automatically by `scripts/audit_manuscript_numbers.py` once the manuscript is drafted).

## 1. Working title and positioning

**Working title.** *WasteWatcher (`wwdl`): a lightweight, calibrated framework for cross-site reconstruction, sample
quality control, and operational surveillance in wastewater metagenomes.*

**Positioning.** Method + predictability-bounds + community-deliverable paper (target venues: *Genome Biology*,
*Nature Communications*). Rather than presenting "single-site forecasting" and "multi-site imputation" as two loosely
stitched studies, the manuscript follows a unified four-stage arc:

1. **Method & CLI (`wwdl`)** — Define the framework as an integrated, lightweight toolkit for multi-site wastewater
   metagenomic surveillance:
   - same-week linear cross-site borrowing (`ridge_combo`, 7 weights on plant history + same-week city/state means);
   - static, heavy-tailed, low-rank Student-$t$ residual covariance;
   - parameter-free online conformal recalibration (`S+D`);
   - exact orthogonal Mahalanobis sample-QC decomposition ($\delta_\parallel^2 + \delta_\perp^2$);
   - packaged as a single-environment Python 3.10 toolkit and standalone CLI (`wwdl forecast`, `wwdl qc`), plus a
     unified native single-site baseline module (`wwdl.single_site`).
2. **Why the framework is designed this way (empirical saturation & bounds)** — Across **three independent cohorts**
   (New Haven development, Texas multi-site external, WastewaterSCAN national external), single-site temporal
   forecasting saturates near exponential smoothing (`SES` / `LocalLevelPLN`), while AR, AutoARIMA, and foundation
   models (TimesFM 3.0, Chronos-Bolt, Chronos-2) add no gain. Meaningful accuracy comes from **same-week cross-site
   borrowing**, where linear `ridge_combo` beats single-site smoothing on every Texas plant (`10/10`, `21/21`) and a
   deep graph/transformer imputer (`gt_impute`) adds `<= 0.15%`. Table 1 (Bounds) establishes that this simple design
   already approaches the learnable signal ceiling.
3. **External reliability & portability boundaries** — On a preregistered, independent 11-state national cohort
   (WastewaterSCAN, `PRJNA1438722`, 14 sites × 22 half-week slots, 426 paired-end runs), **3/3 core structural gates
   replicate** (`B2a` cross-site skill `+10.55%`, 13/14 sites; `B2b` static low-rank $t$ residual gain `+0.253`
   nats/genus; `B2c` conditional factor gain `7.9e-6`). Simultaneously, a 10-run Texas pipeline bridge (`Kraken2 2.1.3`
   + `k2_standard_20240904` + `Bracken v3.0`) yields median Aitchison shift ratio `1.10` (`6/10 > 1.0`) and union-genus
   Spearman `0.511` (`78.2%` genus recall), bounding the claim to **structural replication across cohorts rather than
   direct cross-database numeric portability**.
4. **Three downstream surveillance deliverables (with honest limits)** —
   - **Downstream 1 (Reduced-sampling design & online calibration):** Calibrate-then-deploy network design (including
     preregistered `P-sentinel` vs `P-random` comparison), `S+D` calibration recovery (`6/6` scenarios), unequal-budget
     disclosure (`C50` 51.0% vs `P-sentinel` 57.8% hidden cells), and a one-sentence post-hoc sensitivity note
     (Supplement S3) that network size—not duration—governs MDE sensitivity.
   - **Downstream 2 (Unsupervised sample QC, `wwdl qc`):** Orthogonal Mahalanobis decomposition catches normal-depth
     compositional anomalies in both Texas and WastewaterSCAN alongside low-depth dropouts.
   - **Downstream 3 (Operational viral surveillance fidelity & cross-cohort borrowing boundary):** On strictly unsampled
     timepoints (`nowcast_only`, evaluated against the full-sampling metagenomic panel — explicitly **operational
     fidelity**, not external clinical truth), Texas post-hoc exploration is paired with **preregistered ADR-018
     WastewaterSCAN replication**: the **primary trend-direction endpoint D1 did not replicate** (`+1.67 pp [-1.90,
     +5.60]`), and both methods stay near the 50% random baseline (`56.5–58.2%`), showing that short-term trend
     direction on unsampled half-week slots is barely recoverable. As **secondary evidence**, exceedance-ranking AUROC
     (D2) shows a modest gain (`0.778 vs 0.745`, `+0.0334 [+0.0088, +0.0588]`, 9/10 viruses improved), while raw
     `+1.0 SD` threshold under-alerting replicates (`3.88%` recall). Side-by-side, the Texas excess viral borrowing
     spectrum (`post-hoc` sample-level bootstraps in TX, Eukaryota withdrawn) is plotted directly next to **WWSCAN B3
     FAIL** (`−0.0060 [−0.0257, +0.0139]`, unreplicated).

### Attribution and provenance of the single-site module
- The single-site forecasting comparators and frozen New Haven benchmarks (including AutoARIMA and TimesFM 3.0)
  originated in the companion `microbe-quant` pipeline, archived verbatim in `experiments/mq_reference/tables/` and
  vendored read-only in `third_party/microbe_quant/` (ADR-013).
- ADR-015 (`experiments/single_site_v1/decision_readout.md`) re-implemented the active single-site engine natively in
  `src/wwdl/single_site/` (Python 3.10, zero `pyarrow`) and verified exact numerical equivalence against all 7 archived
  tables (`100%` row match, Class 1 max |diff| `1.39e-13`, `LocalLevelPLN` `9.56e-13`, bootstraps `5.55e-15`, `0/63`
  failures).
- In the manuscript, the unified framework is referred to as `wwdl`, while **Methods** and **Code Availability**
  explicitly credit `microbe-quant` as the origin of the single-site baseline formulation and frozen external
  benchmarks, and retain `third_party/microbe_quant/` for auditability.

---

## 2. Main figures (6 figures)

| Fig | Narrative role | Panels & content | Label / boundary discipline |
|---|---|---|---|
| **Fig 1** | **Method framework & cohorts** | **a** `wwdl` end-to-end schematic (inputs → `ridge_combo` + static low-rank $t$ → `S+D` calibration / `wwdl qc` / `wwdl forecast` CLI); **b** 3 cohorts: New Haven (42 samples, 25 targets), TX panels (`10 × 40` / `21 × 22`), WastewaterSCAN (11 U.S. states, 14 sites × 22 half-week slots, 426 runs); **c** calibrate-then-deploy timeline & 4 visibility masks (`C50`, `C33`, `P-sentinel`, `P-random`) | Cross-cohort differences (taxonomic rank, capture protocol, depth, database, reporting floor) stated explicitly up front; no causal cross-cohort attribution |
| **Fig 2** | **Why this design** | **a–b** Single-site one-step MSE/MAE saturation across **all 3 cohorts** (New Haven dev, TX external, **WWSCAN B1 external**) + abundance-tier ladder; **c** TX per-plant Task B MSE: `local_level` → `ridge_combo` (10/10, 21/21 plants) → `gt_impute` (≤ 0.15% gain) alongside `baseline_v2` AR/Chronos failure | Single-site saturation across 3 cohorts motivates cross-site borrowing; pairs directly with **Table 1 (Bounds)** |
| **Fig 3** | **External reliability & portability limits** | **a** **Side-by-side residual headroom ladder** (`indep → gauss_lr → t_lr → conditional`, single unit nats/genus + annotated nats/slot) for **TX (2022–23, 2024) and WastewaterSCAN (B2b/B2c)**; **b** WWSCAN **B2a** per-site Task B skill (`+10.55% [+7.09%, +14.0%]`, 13/14 sites); **c** **10-run TX pipeline bridge** (shared-genus $\rho = 0.822$, union $\rho = 0.511$, 78.2% recall, Aitchison shift ratio median `1.10`, 6/10 > 1.0) | Explicitly paired: **structural replication passes 3/3 gates, while cross-database numeric values are not directly portable** |
| **Fig 4** | **Downstream 1: Reduced sampling & `S+D` online calibration** | **a** TX `sentinel_v1` skill across 6 scenarios + **preregistered `P-sentinel` vs 50 `P-random` draws** (narrow strip, 26/50) + unequal-budget note (`51.0%` vs `57.8%` hidden cells, `target_only` `0.875` in main text); **b** Representative virus trajectories under `C50` / `P-sentinel` with `S+D` 80%/95% bands; **c–d** `S+D` online calibration recovery (`frozen` → `S+D`, 6/6 scenarios in band) + per-genus/virus coverage heterogeneity limit | All 4 main panels are **preregistered**; `post-hoc` MDE curves stay in **Supplement S3** (one sentence in main text noting network size governs sensitivity, labeled `post-hoc`) |
| **Fig 5** | **Downstream 2: Unsupervised sample QC (`wwdl qc`)** | **a** Orthogonal Mahalanobis association forest ($\delta_\parallel^2$, $\delta_\perp^2$ vs 4 within-site centred covariates) for TX and WWSCAN (**descriptive B4**); **b** Dual-cohort flagged sample profiles: TX normal-depth (`BRSV_TX1 2024-07-01`), TX low-depth (`EPS J3 2024-03-25`), TX high-Euk (`HOU Z9 2022-07-04`), and **WWSCAN normal-depth outlier (`CA_Los_Angeles 2026-02-12`, $\delta_\parallel^2 = 5.19$, $\delta_\perp^2 = 5.36$, depth `−0.11 log10`)**; **c** `wwdl qc` fold-internal leak-free workflow summary | WWSCAN B4 labeled **`descriptive`**; depth wording strictly "95% CI excludes $|\rho| \ge 0.25$" (never "independent of depth") |
| **Fig 6** | **Downstream 3: Operational viral fidelity & borrowing boundary** | **a–b (Left)** Operational fidelity on strictly unsampled **`nowcast_only`** cells (10 human-virus genera, `C50`): TX (`post-hoc`) alongside **WWSCAN preregistered ADR-018** — **headline: primary trend endpoint D1 did not replicate, and both models sit near 50% chance (`56.5–58.2%`)**; **secondary evidence:** modest exceedance-AUROC gain (D2: `0.778 vs 0.745`, `+0.0334 [+0.0088, +0.0588]`, 9/10 viruses) + replicated raw `+1.0 SD` shrinkage-recall limit (`19.1%` TX 2024, `3.88%` WWSCAN); **c (Right)** Taxonomic borrowing spectrum **side-by-side: TX (`post-hoc` sample-level bootstraps, ADR-016 C; Eukaryota dropped) vs WWSCAN B3 FAIL** (`−0.0060 [−0.0257, +0.0139]`, unreplicated) | Caption & text explicitly define truth as **full-sampling metagenomic panel** (operational fidelity, not clinical truth); TX sample-level bootstraps labeled **`post-hoc`**; positive human-virus borrowing on WWSCAN (`mean b = 0.122`) labeled **`descriptive`** (not a preregistered test) |

---

## 3. Main tables (3 tables; full ADR ledger in Supplement)

| Table | Content | Source files |
|---|---|---|
| **Table 1** | **Predictability & structure bounds** (the core design justification): single-site ceiling across 3 cohorts, linear cross-site gain, deep-model bound (`<= 0.15%`), static low-rank $t$ vs conditional factor headroom (TX + WWSCAN), point-weight staleness bound (`<= 1.3%` in 2022–23, `2.1–5.4%` in 2024), and genus-level calibration oracle floor | `mq_reference/tables/`, `wwscan_val_v1/tables/b1_*`, `impute_v1a/real/tables/gates.csv`, `headroom_v3/tables/ladder.csv`, `wwscan_val_v1/tables/gates.csv`, `sentinel_online_v1/real/step0_readout.md`, `sentinel_gcal_v1/toy/tables/diag_oracle_floor.csv` |
| **Table 2** | **Cross-cohort single-site & structural replication summary**: New Haven (dev), TX (2022–23, 2024), and WastewaterSCAN (B1, B2a/b/c, B3, TX bridge) side-by-side | `mq_reference/tables/` (parity $\le 10^{-12}$ with `wwdl.single_site`, ADR-015), `impute_v1a/real/tables/gates.csv`, `headroom_v3/tables/ladder.csv`, `wwscan_val_v1/tables/gates.csv`, `wwscan_val_v1/tx_bridge/tables/bridge_summary.csv` |
| **Table 3** | **Operational deployment, calibration, and viral fidelity summary**: TX `sentinel_v1` / `sentinel_calib_v1` / `sentinel_power_v1` (`target_only`) + `decision_metrics_v1` (`post-hoc`) + WWSCAN `wwscan_decision_v1` (preregistered ADR-018 D1/D2) | `sentinel_v1/real/tables/gates.csv`, `sentinel_calib_v1/real/tables/gates.csv`, `sentinel_power_v1/tables/target_only_comparison.csv`, `decision_metrics_v1/tables/plant_decision_metrics.csv`, `wwscan_decision_v1/tables/gates.csv` |

*(De-ADR'd main text: main narrative refers to "preregistered criteria/amendments" in plain language; internal ADR numbers 001–018 and full pass/fail/withdrawn ledger live in Supplement Table S1.)*

---

## 4. Verified claims and exact table provenance

### 4.1 Datasets
- **New Haven (single-site development):** 42 site samples (`2022-09-07` to `2023-06-28`), 25 one-step target dates, 14,229 reference units, zero fraction `0.327`. Source: `third_party/microbe_quant/outputs/dataset/summary.json`, `experiments/mq_reference/tables/new_haven/`.
- **Texas (multi-site primary):** 826 raw samples, 4,448 genera, 2.0–72.9 M reads/sample (median 14.3 M), 21 distinct plants across 2 campaigns:
  - `2022-23`: 10 plants in 2 cities × 40 weeks (342 observed; sentinel panel starts at week index 6 leaving 34 weeks, 331 observed; 1,154 panel genera; 11.1% zero cells).
  - `2024`: 21 plants in 9 cities × 22 weeks (409 observed; 1,478 panel genera; 8.0% zero cells).
  - Raw count floor: smallest positive raw count is `10`; per-genus median counts `165 / 185`.
  - Source: `experiments/data_facts_v1/tables/{plants,panels,count_floor,count_floor_genus}.csv`, `experiments/baseline_v2/decision_readout.md`.
- **WastewaterSCAN (`PRJNA1438722`, national external validation):** 426 paired-end Twist viral hybrid-capture runs processed cleanly (`0` missing) via `SRA-Toolkit 3.1.1` → `Kraken2 2.1.3` (`k2_standard_20240904`) → `Bracken v3.0 (-l G -t 10)`.
  - Panel: 14 sites across 11 U.S. states × 22 consecutive half-week slots (`2026-01-08` to `2026-03-23`), 287 / 308 observed site-slots (`93.2%` occupancy), **1,745 panel genera** (≥ 50% prevalence in first 10 slots), all 10 human-virus panel genera present.
  - Raw-date single-site series (B1): 14 site series, 27–33 dates each.
  - Source: `experiments/wwscan_val_v1/tables/{panel_facts,b1_series}.csv`.

### 4.2 Why the framework is designed this way (Fig 2 + Table 1)
- **Single-site saturation across 3 cohorts:**
  - **New Haven (dev, 25 dates):** `v1 (4-way)` MSE reduction vs `SES +4.65%`, `Nested history mean +4.63%`, `Projected Taxon AR +3.26%`, `TimesFM 3.0 +6.57%`, `AutoARIMA +17.90%`, `LocalLevelPLN +0.87%` (15/25 dates; derived CI `[−1.0%, +2.1%]`). On MAE, `v1` loses to `TimesFM 3.0` (`−3.3%`). Source: `experiments/mq_reference/tables/new_haven/paired_vs_v1.csv`, verified to `<= 1.39e-13` / `9.56e-13` in `experiments/single_site_v1/tables/`.
  - **Texas (external, 28 series, 247 targets):** `v1` beats `Projected Taxon AR` (`+6.7% [+5.0, +8.3]`, 28/28), `Nested history mean` (`+2.4%`), and `SES` (`+1.0% [+0.1, +1.8]`, Holm `p = 0.0345`; `+0.03% [−0.8, +0.8]` in `2022-23`), while simpler `LocalLevelPLN` is at least as good overall (`v1 vs PLN −0.7% [−1.7, +0.6]`) and in all 6 abundance tiers (`−0.2%` to `−3.8%`). On MAE, `v1` loses to `SES` (`−1.0%`) and `PLN` (`−1.1%`). Source: `experiments/mq_reference/tables/texas/{v1_vs_comparators,tier_reduction}.csv`.
  - **Texas multi-site temporal baselines (`baseline_v2`):** Pooled AR, cross-plant AR, Chronos-Bolt, and Chronos-2 do not beat EWMA (e.g., Chronos-2 `−0.014 [−0.058, +0.029]` in 2022–23; `−0.073 [−0.196, −0.008]` in 2024). Source: `experiments/baseline_v2/tables/decision.csv`.
  - **WastewaterSCAN (external B1, 14 site series):** `v1 (4-way)` beats `Last value` (`+34.6%`, 14/14), `Projected Taxon AR` (`+3.86% [+2.87%, +5.03%]`, 14/14, Holm `p < 0.001`), and `Nested history mean` (`+4.46%`, Holm `p < 0.001`), but is indistinguishable from `SES` (`+0.86% [−0.66%, +2.33%]`, 9/14, Holm `p = 0.15`, MAE `−0.59%`); `LocalLevelPLN` is indistinguishable from `SES` (`−1.82% [−5.07%, +1.30%]`). Source: `experiments/wwscan_val_v1/tables/b1_single_site_comparisons.csv`.
- **Cross-site borrowing & deep-model bound (TX):**
  - `ridge_combo` vs `local_level` (fold $z$ scale): Task A impute `+6.4% / +6.6%` (`2022-23 / 2024`), Task B nowcast `+16.8% / +13.6%`, beating `local_level` on `10/10` and `21/21` plants. Deep `gt_impute` adds `<= 0.15%`. Source: `experiments/impute_v1a/real/tables/{gates,per_plant_mse}.csv`.

### 4.3 External reliability & portability limits (Fig 3)
- **TX residual headroom ladder:** Low-rank Gaussian gains `+0.126 to +0.176` nats/genus; Student-$t$ tails add `+0.028 to +0.068` (Task B total `+0.155 / +0.244` nats/genus, derived `≈ 179 / 361` nats/plant-week); conditional factor models add `<= 0.0005` nats/genus (`<= 0.6 / 0.7` nats/plant-week). Source: `experiments/headroom_v3/tables/ladder.csv`.
- **WastewaterSCAN preregistered B2 (3/3 gates PASS):**
  - **B2a:** `ridge_combo` vs `local_level` Task B skill **`+10.55%`** (`[+7.09%, +14.0%]`, **13/14 sites**, range `−0.2%` Las Vegas NV to `+21.8%` Rochester MN).
  - **B2b:** `t_lr` NLL gain over `indep` **`+0.2533`** nats/genus (`gauss_lr +0.2123`, $t$ tail `+0.041`; derived `≈ 442` nats/site-slot).
  - **B2c:** Best conditional factor gain over `t_lr` **`+0.000008`** nats/genus (`t_lr_cscale +7.9e-6`, `t_lr_cmean −3.4e-5`).
  - Source: `experiments/wwscan_val_v1/tables/{gates,b2_per_plant_mse,b2_headroom_ladder}.csv`.
- **TX 10-run pipeline bridge (portability limit):**
  - Shared-genus CLR correlation `r = 0.873`, `ρ = 0.822`, and `100%` overlap on detected human-virus panel genera (`10/10` runs), **but** only `78.2%` recall of original TX genera (`>= 10` reads), union-genus Spearman **`0.511`**, and median Aitchison shift ratio **`1.10`** (`0.94–1.22`; `6/10` runs `> 1.0`, all `5/5` 2024 runs `1.12–1.22`).
  - **Required wording:** Database/pipeline shift did **not** meet the "smaller than routine weekly variation" criterion; therefore, external validation establishes **structural replication across cohorts**, not direct cross-database numeric portability, and cross-cohort numerical differences remain confounded across geography, cadence, depth, and database version.
  - Source: `experiments/wwscan_val_v1/tx_bridge/tables/{bridge_summary,bridge_metrics}.csv`.

### 4.4 Downstream 1 — Reduced-sampling design & `S+D` calibration (Fig 4; MDE in Supplement S3)
- **Borrowing under reduced sampling (TX `sentinel_v1`, Task B):**
  - Passes skill gate (`> 3%`, CI low `> 0`) in 4/6 scenarios: `2022-23 C50 +0.079`, `C33 +0.069`; `2024 P-sentinel +0.095`, `P-random +0.086`. Fails in `2024 C50 +0.047 [−0.009, +0.099]` and `C33 +0.020`.
  - Sentinel selection by calibration coverage is no better than chance: `P-sentinel / P-random` MSE ratio `0.977 [0.558, 1.375]` (26 of 50 draws).
  - Virus trajectories (2024): full-trajectory `r = 0.71 [0.67, 0.74]` (`C50`) vs `0.61 [0.46, 0.76]` (`P-sentinel`); strictly unsampled `nowcast_only` `r = 0.26–0.42`.
  - Source: `experiments/sentinel_v1/real/tables/{gates,plant_metrics_2024,trajectory_r_views}.csv`.
- **Cadence vs site dropping — unequal-budget disclosure & `target_only` sensitivity (`post-hoc`, ADR-016a Part B):**
  - **Must appear in main text:** In the preregistered `sentinel_v1` design, `C50` and `P-sentinel` have unequal hidden-cell budgets (`51.0%` vs `57.8%` hidden cells; ratio `0.510 / 0.578 ≈ 0.882`). Under `full_window`, the `C50 / P-sentinel` MSE ratio is `0.772 [0.534, 1.345]` (with 9 zero-error kept sentinel plants inflating between-plant variance `11.6×`: `0.245` vs `0.021`). Restricting strictly to hidden target cells (`target_only`, `0.882 × 0.875 ≈ 0.772`) gives ratio **`0.875 [0.644, 1.187]`** (between-plant variance `0.116` vs `0.138`)—meaning roughly half of `C50`'s apparent full-window advantage on the log scale reflects sampling `6.8` percentage points more cells, and the comparison remains inconclusive.
  - Source: `experiments/sentinel_power_v1/tables/target_only_comparison.csv`.
- **Online conformal recalibration (`S+D`, TX `sentinel_calib_v1`):**
  - Frozen intervals drift out of `[0.92, 0.98]` in 5/6 scenarios (`95%` coverage `0.889–0.925`). `S+D` restores both `95%` (`0.926–0.939`) and `80%` (`0.772–0.790`) bands in **6/6 scenarios** with negligible NLL change (`−0.0001` to `−0.0006` nats/genus).
  - **Limit (pooled calibration only):** Excluding `P-random`, `42–52%` of genera fall outside `[0.92, 0.98]`, and virus miscalibration flips across campaigns (Enterovirus `0.878 / 0.700` in 2024 vs `0.976 / 0.885` in 2022–23; Betacoronavirus `0.909 / 0.750` in 2022–23 vs `0.989 / 0.903` in 2024).
  - Source: `experiments/sentinel_calib_v1/real/tables/{gates,summary,genus_*}.csv`.
- **Prospective $\text{MDE}_{80}$ network sizing (`post-hoc`, ADR-016a Part B — Supplement S3; one sentence in main text):**
  - Plants—not weeks—govern sensitivity (extending `12w → 52w` shifts $\text{MDE}_{80}$ by `<= 2.5 pp`).
  - Under `target_only` (`full_window` in parentheses): `P = 21` resolves `32.3–32.5%` (`> 45%`); `P = 80` resolves `18.8–20.1%` (`25–26%`); `P = 120` resolves `14.9–17.4%` (`20–22%`). No single plant count is prescribed.
  - Source: `experiments/sentinel_power_v1/tables/{mde_summary,mde_power_curves}.csv`.

### 4.5 Downstream 2 — Unsupervised sample QC & `wwdl qc` CLI (Fig 5)
- **TX `qc_decomp_v1`:** Shared component $\delta_\parallel^2$ shows near-zero depth correlation (`ρ = 0.03 / 0.06`), tracks within-plant Eukaryota share (`0.22 / 0.28`, as does $\delta_\perp^2$ `0.25 / 0.25`; Factor 1 `|ρ| = 0.49`), while zero fraction tracks $\delta_\perp^2$ (`0.37 / 0.33`). 15 flagged plant-weeks (`8 / 7`), including normal-depth (`BRSV_TX1 2024-07-01`: $\delta_\parallel^2 = 11.1$, $\delta_\perp^2 = 10.3$, depth `+0.16`), low-depth (`EPS J3 2024-03-25`: depth `−0.66`, zero fraction `+0.36`), and high-Eukaryota (`HOU Z9 2022-07-04`: Euk `+0.58`) cases. Source: `experiments/qc_decomp_v1/real/tables/{assoc,flags,cells_*}.csv`.
- **WastewaterSCAN B4 (descriptive only, not gated):** Across 259 scored site-slots, `|log10_depth|` vs $\delta_\parallel^2$ has `ρ = 0.112 [−0.006, +0.243]` (**95% CI excludes `|ρ| >= 0.25`**, rather than proving zero association), `zero_frac` tracks $\delta_\perp^2$ (`+0.462 [+0.309, +0.619]` vs $\delta_\parallel^2$ `+0.058`), and `|euk_share|` (primarily host/human under `k2_standard`) tracks $\delta_\parallel^2$ (`+0.291 [+0.158, +0.410]`) and $\delta_\perp^2$ (`+0.178`). 7/259 cells (`2.7%`) flagged, including normal-depth compositional outliers (`CA_Los_Angeles 2026-02-12`: `q/G = 5.36`, $\delta_\parallel^2 = 5.19$, $\delta_\perp^2 = 5.36$, depth `−0.11`; `TX_Garland 2026-01-26`: `q/G = 2.43`, depth `+0.05`) alongside low-depth dropouts (`TX_Laredo 2026-02-16`: depth `−0.74`). Source: `experiments/wwscan_val_v1/tables/{b4_qc_assoc,b4_qc_cells}.csv`.
- **Tool deliverable:** Fold-internal leak-free implementation packaged as `wwdl qc` (`src/wwdl/qc_tool.py`, `src/wwdl/cli.py`), paired with `wwdl forecast`.

### 4.6 Downstream 3 — Operational viral fidelity & borrowing-spectrum boundary (Fig 6)
- **Ground-truth definition (explicitly non-circular):** In both TX (`decision_metrics_v1`) and WastewaterSCAN (`wwscan_decision_v1`), reference truth `truth_z` is the **full-sampling metagenomic panel** standardized on each site's calibration window. These analyses measure **reduced-sampling operational fidelity**—how accurately a half-cadence (`C50`) network recovers the viral trend and exceedance (`> +1.0 SD`) calls of a full-sampling metagenomic network—**not** concordance with external clinical cases or ddPCR assays.
- **Why main claims use strictly hidden `nowcast_only` cells (and NOT raw `0.97–0.99` network-mean AUROCs):** Under `C50`, the weekly/half-weekly `network_mean` averages across all observed sites, roughly half of which are physically sampled in every slot. Consequently, both `ridge_combo` and `local_level` achieve very high `network_mean` AUROCs (`0.968–0.969` vs `0.951–0.958` in TX `C50`; `0.984` vs `0.990` in WWSCAN `C50`). All primary operational comparisons therefore evaluate strictly held-out **`nowcast_only`** cells (`0%` overlap with observed values).
- **TX operational fidelity (`post-hoc descriptive`, ADR-016a Part A):** On `nowcast_only` cells, `ridge_combo` beats `local_level` in `12/12` `(campaign × scenario × view)` cells on both trend accuracy and exceedance AUROC (all plant-cluster 95% CI lows `> 0`); under `C50`, trend accuracy rises `+7 to +10 pp` (`61.7–66.0%` vs `51.6–58.7%`) and exceedance AUROC reaches `0.760–0.836` (`0.668` under 2024 `P-sentinel`). On `network_mean`, spatial borrowing nearly doubles 2024 `P-sentinel` surge F1 (`0.786` vs `0.410`). Source: `experiments/decision_metrics_v1/tables/{plant,network,per_virus}_decision_metrics.csv`.
- **WastewaterSCAN prospective replication (`preregistered`, ADR-018, commit `d703e1b`, `C50` Task B, `n = 840` hidden `(site, slot, virus)` evaluations across 14 sites × 12 eval slots × 10 human viruses; *transparency note:* drafted after B2/B3 were observed, strictly prior to running any WWSCAN `C50` deployment or operational metrics):**
  - **Headline — Primary Gate D1 (`nowcast_only` 3-slot trend-direction accuracy) did NOT replicate, and both methods stay near 50% chance:** `ridge_combo` `58.21%` vs `local_level` `56.55%` (`+1.67 pp`, site-cluster 95% CI `[−1.90, +5.60] pp`; positive on 7/10 viruses, crosses 0). Because both models achieve only `56.5–58.2%` accuracy on strictly unsampled half-week slots, short-term viral trend direction is barely above random guessing (`50%`) without physical sampling.
  - **Secondary/auxiliary evidence — Gate D2 (`nowcast_only` exceedance `z > 1.0` ranking AUROC) passes modestly (amply powered: `129 / 840` positive events across `14 / 14` sites):** `ridge_combo` **`0.7783`** vs `local_level` `0.7449` (`+0.0334 [+0.0088, +0.0588]`), improving on **9 of 10** human-virus genera (led by `Norovirus 0.805`, `Rotavirus 0.796`, `Sapovirus 0.785`, `Mamastrovirus 0.778`, `Bocaparvovirus 0.774`; only `Mastadenovirus 0.743` vs `0.751` slightly lower).
  - **Overall `C50` deployment MSE skill (context):** `+5.49%` across all 1,745 genera (`84` hidden site-slots).
  - **Replicated operational warning (raw-threshold shrinkage recall):** Applying a raw `+1.0 SD` cutoff to MSE-shrunk `nowcast_only` point predictions yields only **`19.1%`** recall in TX 2024 `C50` and **`3.88%`** (`5 / 129`; `0%` on 8/10 viruses) in WastewaterSCAN `C50` despite `0.76–0.78` ranking AUROC—proving across both cohorts that alerting on unsampled timepoints requires shrinkage-adjusted thresholds or exceedance probabilities.
  - Source: `experiments/wwscan_decision_v1/tables/{gates,deploy_summary,plant_decision_metrics,network_decision_metrics,per_virus_decision_metrics}.csv`.
- **Taxonomic borrowing-spectrum boundary (TX vs WastewaterSCAN side-by-side):**
  - **TX (`synchrony_v1` + `post-hoc` sample-level bootstraps, ADR-016 C):** At equal abundance, `Phage` (`+0.075 / +0.087`) and `Other virus` (`+0.099 / +0.069`) beat Bacteria across `genus`, `plant`, `week_block` ($b=2$), and `two_way` bootstraps in both campaigns (`Human-virus panel` passes all 4 in 2024: `+0.079`, `two_way` `[+0.021, +0.135]`). `Eukaryota` fails sample-level inference (`2022-23` `plant` `[−0.008, +0.078]`) and is excluded from robust claims. Source: `experiments/synchrony_boot_v1/tables/stratified_boot.csv`.
  - **WastewaterSCAN (preregistered B3 — FAIL):** Pooled `All virus` ($n = 159$) shows **no excess borrowing over Bacteria** (`−0.0060`, `plant` CI `[−0.0257, +0.0139]`, `two_way` `[−0.0281, +0.0156]`; `Phage −0.0020`, `Other virus −0.0125`, `Human-virus panel −0.0080`). Descriptively (**not a preregistered test**), human viruses still achieve positive absolute cross-site borrowing in WastewaterSCAN (mean $b = 0.122$, led by `Rotavirus 0.209`, `Sapovirus 0.152`, `Betacoronavirus 0.150`), comparable to Bacteria (`0.108` overall, `0.130` in tier 4). Because cohort, cadence, depth, and database shift (Aitchison ratio `1.10`) all differ simultaneously, the Texas viral excess over Bacteria is reported strictly as a **single-source, externally unreplicated finding**.
  - Source: `experiments/wwscan_val_v1/tables/{gates,b3_borrowing_boot,b3_genus}.csv`.

---

## 5. Supplement inventory (explicitly separated post-hoc, sensitivity, and audit artifacts)

- **S1 — Full preregistered decision ledger & toy gates (`Table S1`, `Table S2`):** Every ADR (`001–018`), question, rule, status (`pass / fail / withdrawn / descriptive`), readout path, and toy-gate verification.
- **S2 — Single-site & data diagnostics:** New Haven data facts, rolling-origin design, `v1` 4-component breakdown, TX 28-series inventory, TX count floor (`>= 10`) & zero cells, `ridge_combo` 7 fitted weights per fold, and why the count layer is kept outside `ridge_combo`.
- **S3 — Reduced-sampling sensitivity, MDE & calibration details:** `post-hoc` prospective $\text{MDE}_{80}$ curves & `target_only` sensitivity (`sentinel_power_v1`, ADR-016a Part B), `S+D` weekly recalibration path (`path_2024.csv`), `sentinel_gcal_v1` empirical-Bayes genus calibration near miss (`0.7019` vs `<= 0.70`), and `sentinel_online_v1` point-weight staleness bound.
- **S4 — WastewaterSCAN & TX-bridge full tables:** Full 10-run bridge metrics, B1 tier ladder, B4 full cell flags, and full ADR-018 `all_eval` / `network_mean` / per-virus tables (explicitly explaining the `network_mean` partial-observation overlap).
- **S5 — TX borrowing-spectrum sample-level bootstrap forest & factor-1 loadings:** `synchrony_boot_v1` 4-scheme forest plot (confirming TX viral robustness and Eukaryota non-robustness) and `factor_loadings_v1` (S-B4).
- **Cited by path only (not drawn):** Paper-2 probe archive (ADR-009).

---

## 6. Execution plan after advisor sign-off on this outline

1. **Stop here for advisor review** of `docs/paper1/outline.md` and `docs/paper1/figure_plan.md`.
2. Once approved, rebuild/update figure notebooks in `notebooks/paper1/` (inline plotting code; PNG + PDF exported to `docs/paper1/figures/`).
3. Rewrite `docs/paper1/paper1_manuscript_skeleton.tex` to match this exact 6-figure / 3-table structure.
4. Write and run an automated manuscript-to-table verifier (`scripts/audit_manuscript_numbers.py`) extracting numeric claims from `.tex` and checking them programmatically against `experiments/**/tables/*.csv`.
