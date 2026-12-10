# Paper 1 — figure plan, panel allocation, and selection rules (method-first 6-figure architecture, 2026-12-07)

> **Review checkpoint.** Companion to [outline.md](outline.md). Fixes every main-figure panel, input CSV/NPZ,
> example-selection rule, and preregistered-vs-post-hoc badge **before** redrawing figures.

## Global rules

1. **Read-only table provenance.** Figure notebooks under `notebooks/paper1/` read only committed tables/predictions
   (plus read-only data/mask loaders for Fig 1 cohort schematics, asserting all displayed counts against committed
   `panels.csv` / `panel_facts.csv`). They fit no new models and invent no numbers not backed by a committed table.
   Any derived quantity (e.g., percent CI conversion or nats/slot = nats/genus × $G$) is computed inline with explicit
   arithmetic.
2. **Inline plotting code.** All figure code lives inline in `notebooks/paper1/*.ipynb`, exporting matching PNG and PDF
   files to `docs/paper1/figures/`. No standalone figure-builder scripts are left behind.
3. **Explicit epistemic badges.** Every panel or sub-block that shows a post-hoc, exploratory, or descriptive analysis
   carries a visible badge in its title/legend (`post-hoc`, `exploratory`, or `descriptive`), visually separated from
   preregistered confirmatory gates (`preregistered`).
4. **Unified colourblind-safe palette** (verified worst adjacent protan $\Delta E = 12.1$):
   - observed / truth: black `#111111`;
   - Last value / carry / reference ink: grey `#8c8c8c`;
   - SES / `local_level`: blue `#3b6ea8`;
   - `v1 (4-way)` / `ridge_combo`: orange `#d6862a`;
   - `LocalLevelPLN` / WastewaterSCAN highlight: teal `#2a9d8f`;
   - `gt_impute` / secondary model: purple `#8a5ab0`.

---

## Fig 1 — The `wwdl` framework, three cohorts, and calibrate-then-deploy design

**Notebook:** `notebooks/paper1/F1_framework_and_cohorts.ipynb` → `docs/paper1/figures/fig1.{png,pdf}`

| Panel | Content | Source |
|---|---|---|
| **a** | End-to-end `wwdl` workflow schematic: multi-site CLR panel → (1) same-week linear borrowing (`ridge_combo`) + static low-rank Student-$t$ residual covariance, (2) `S+D` online conformal calibration, (3) exact orthogonal Mahalanobis QC ($\delta_\parallel^2 + \delta_\perp^2$), packaged into `wwdl forecast` and `wwdl qc` CLI | Schematic |
| **b** | Three-cohort observation grids: New Haven strip (42 samples, 25 one-step targets), TX panels (`2022-23` 10 × 40 with sentinel start at wk 6; `2024` 21 × 22), and **WastewaterSCAN network** (11 U.S. states, 14 sites × 22 half-week slots, 287/308 observed, 426 runs, `cal_end = 10`) | `third_party/microbe_quant/outputs/dataset/series.npz`, `data_facts_v1/tables/panels.csv`, `wwscan_val_v1/tables/panel_facts.csv`, read-only panel loaders |
| **c** | Calibrate-then-deploy timeline (warm-up half, replay half, frozen deployment window) and the 4 TX 2024 deployment visibility masks (`C50`, `C33`, `P-sentinel`, `P-random` draw 0) | `sentinel_v1/config.yaml`, `wwdl.sentinel_masks` (committed seed `20261203`) |

No data-driven example selection is needed in Fig 1.

---

## Fig 2 — Why `wwdl` is designed this way: single-site saturation across three cohorts and cross-site borrowing

**Notebook:** `notebooks/paper1/F2_design_rationale.ipynb` → `docs/paper1/figures/fig2.{png,pdf}`
*(Pairs directly with Table 1 Predictability & Structure Bounds. Uses a 4-panel layout so the single-site and
cross-site evidence stays uncluttered.)*

| Panel | Content | Source |
|---|---|---|
| **a** | Single-site one-step MSE reduction of `v1 (4-way)` vs comparators (`Last value`, `Projected Taxon AR`, `Nested history mean`, `SES`, `LocalLevelPLN`, plus frozen `AutoARIMA` & `TimesFM 3.0` on New Haven) across **all 3 cohorts side-by-side**: New Haven (`development`), TX (`external`, 28 series), and **WastewaterSCAN B1 (`external`, 14 sites)** | `mq_reference/tables/{new_haven/paired_vs_v1,texas/v1_vs_comparators}.csv` (single unified source for NHV/TX; caption notes parity $\le 10^{-12}$ with `wwdl.single_site`, ADR-015), `wwscan_val_v1/tables/b1_single_site_comparisons.csv` |
| **b** | Abundance-tier MSE reduction ladder (`PLN` / `v1` vs `SES` and `Projected Taxon AR`) on New Haven, TX, and WastewaterSCAN B1 (plus MAE contrast annotated so the MSE-only scope is visible) | `mq_reference/tables/{new_haven/paired_vs_v1,texas/tier_reduction}.csv`, `wwscan_val_v1/tables/b1_tier_reduction_pln.csv` |
| **c** | TX multi-site temporal baselines (`baseline_v2`: pooled AR, cross-plant AR, Chronos-Bolt, Chronos-2 vs EWMA — none positive) | `baseline_v2/tables/decision.csv` |
| **d** | TX same-week cross-site borrowing (`impute_v1a` Task B per-plant MSE: `local_level` → `ridge_combo` [10/10, 21/21 plants] → `gt_impute` [≤ 0.15% gain]) | `impute_v1a/real/tables/{gates,per_plant_mse}.csv` |

**Unified single-site provenance rule:** New Haven and TX single-site panels read exclusively from `experiments/mq_reference/tables/` (which holds the frozen `AutoARIMA` and `TimesFM 3.0` benchmarks alongside all active comparators), and the caption notes exact equivalence ($\max |\Delta| \le 10^{-12}$) with native `wwdl.single_site` (ADR-015). Representative one-step single-site trajectories from earlier Fig 2a move to Supplement S-A3.

---

## Fig 3 — External reliability on WastewaterSCAN and cross-database portability limits

**Notebook:** `notebooks/paper1/F3_external_replication.ipynb` → `docs/paper1/figures/fig3.{png,pdf}`

| Panel | Content | Source |
|---|---|---|
| **a** | **Side-by-side residual headroom ladder** (single y-axis unit: nats/genus over `indep`; bars annotated with derived nats/slot): `gauss_lr`, `t_lr`, and best conditional factor model (`t_lr_cscale` / `t_lr_cmean`) for **TX 2022–23**, **TX 2024**, and **WastewaterSCAN (`preregistered B2b / B2c PASS`)** | `headroom_v3/tables/ladder.csv`, `wwscan_val_v1/tables/{b2_headroom_ladder,gates}.csv` |
| **b** | WastewaterSCAN **`preregistered B2a PASS`**: per-site Task B MSE (`local_level` → `ridge_combo`) across all 14 sites in 11 U.S. states (`+10.55% [+7.09%, +14.0%]`, 13/14 sites improved, annotated with state codes) | `wwscan_val_v1/tables/{b2_per_plant_mse,gates}.csv` |
| **c** | **10-run TX pipeline bridge (portability limit, ADR-017a):** per-run Aitchison shift ratio $d_A(\text{orig}, \text{reproc}) / \text{median weekly } d_A$ (dashed benchmark line at `1.0`; median `1.10`, `6/10 > 1.0`, `5/5` in 2024 `1.12–1.22`) paired with genus recall (`78.2%`), union-genus Spearman (`0.511`), and shared-genus Spearman (`0.822`) | `wwscan_val_v1/tx_bridge/tables/{bridge_metrics,bridge_summary}.csv` |

**Mandatory paired caption message:** Structure replicates (`3/3` preregistered B2 gates pass), but cross-database numeric values are **not** directly portable because reclassification shift (`1.10×`) is on the same order as routine weekly change.

---

## Fig 4 — Downstream 1: Reduced-sampling design and `S+D` online calibration

**Notebook:** `notebooks/paper1/F4_reduced_sampling_and_calib.ipynb` → `docs/paper1/figures/fig4.{png,pdf}`
*(All 4 main panels are preregistered; `post-hoc` prospective $\text{MDE}_{80}$ curves and `target_only` sensitivity live in Supplement S3, with the unequal sampling-budget disclosure and one-sentence post-hoc network-sizing note in the main text.)*

| Panel | Content | Source |
|---|---|---|
| **a** | TX `sentinel_v1` Task B skill vs `local_level` across all 6 scenarios (with 95% CIs) paired with a narrow preregistered strip of **`P-sentinel` vs 50 `P-random` draws** (full-window `ridge_combo` MSE, ADR-007 rule 3, 26 of 50; unequal `C50` 51.0% vs `P-sentinel` 57.8% budgets noted in text/caption) | `sentinel_v1/real/tables/{gates,summary,plant_metrics_2024}.csv` |
| **b** | Representative TX 2024 virus trajectories (`HOU B9`, pre-fixed median-`r` dropped plant; 4 rule-selected viruses: `Betacoronavirus`, `Betapolyomavirus`, `Mamastrovirus`, `Norovirus`) under `C50` and `P-sentinel`, showing observed dots, hidden open circles, `ridge_combo`, `local_level` dashed, and `S+D` 80%/95% bands | `sentinel_v1/real/tables/trajectories_2024.csv`, `sentinel_bands_v1/tables/bands_2024.csv` |
| **c** | `S+D` online conformal calibration: `80%` and `95%` coverage across 6 scenarios × 4 variants (`frozen`, `S`, `D`, `S+D`, restoring 6/6 scenarios to target bands) | `sentinel_calib_v1/real/tables/summary.csv` |
| **d** | Pooled-calibration limit: per-genus `95%` coverage histogram (scenarios pooled excluding `P-random`, showing `42–52%` of genera outside `[0.92, 0.98]`) plus campaign-specific panel-virus dots (not pooled across `P-random`) | `sentinel_calib_v1/real/tables/genus_*.csv` |

*(Fixed selection rules for panel b are preserved unchanged from 2026-12-05: viruses ranked #1, #2, #5, #10 by TX excess borrowing; plant = lower-median dropped plant `HOU B9`. Prospective $\text{MDE}_{80}$ curves [`post-hoc`, ADR-016a Part B] and the weekly `S+D` recalibration path move to Supplement S3.)*

---

## Fig 5 — Downstream 2: Unsupervised sample quality control (`wwdl qc`)

**Notebook:** `notebooks/paper1/F5_sample_qc.ipynb` → `docs/paper1/figures/fig5.{png,pdf}`

| Panel | Content | Source |
|---|---|---|
| **a** | Within-site Spearman association forest for $\delta_\parallel^2$ and $\delta_\perp^2$ against the 4 centred covariates (`|log10_depth|`, `zero_frac`, `virus_share`, `|euk_share|`): TX 2022–23, TX 2024, and **WastewaterSCAN (`descriptive B4`)** with plant-cluster 95% CIs (dashed `±0.25` reference lines showing WWSCAN depth CI `[−0.006, +0.243]` excludes `|ρ| >= 0.25`) | `qc_decomp_v1/real/tables/assoc.csv`, `wwscan_val_v1/tables/b4_qc_assoc.csv` |
| **b** | Dual-cohort flagged sample profiles ($\delta_\parallel^2$, $\delta_\perp^2$, centred depth / zero fraction / Eukaryota share, and site trajectory of $q/G$): 3 pre-fixed TX cases (`BRSV_TX1 2024-07-01` normal-depth anomaly, `EPS J3 2024-03-25` low-depth dropout, `HOU Z9 2022-07-04` high-Eukaryota) + **WWSCAN normal-depth compositional outlier (`CA_Los_Angeles 2026-02-12`: `q/G = 5.36`, $\delta_\parallel^2 = 5.19$, $\delta_\perp^2 = 5.36$, depth `−0.11 log10`)** | `qc_decomp_v1/real/tables/{flags,cells_*}.csv`, `wwscan_val_v1/tables/b4_qc_cells.csv` |

**Caption scope (fixed by ADR-019):** `wwdl qc` flags candidate genus-specific (correlation-breaking) compositional anomalies and strong cross-site mixing (WWSCAN α ≥ 0.25; undetectable in TX) and is used together with depth QC; it is down-weighted for host/Eukaryota increases and blind to failed libraries (Supplement S-D1; Q1 0/3). Real-data flags are "candidate anomalies".

**Selection rule for the added WWSCAN case (fixed here from committed `b4_qc_cells.csv`):** Among flagged WastewaterSCAN cells (`flagged == True`, 7 cells), the flagged cell with the highest `q_per_genus` whose centred `|log10_depth| <= 0.15` (normal depth): **`CA_Los_Angeles 2026-02-12`** (`q/G = 5.36`, `d_par = 5.19`, `d_perp = 5.36`, `log10_depth = −0.11`).

---

## Fig 6 — Downstream 3: Operational viral surveillance fidelity and the cross-cohort borrowing boundary

**Notebook:** `notebooks/paper1/F6_operational_and_borrowing.ipynb` → `docs/paper1/figures/fig6.{png,pdf}`

| Panel | Content | Source |
|---|---|---|
| **a (Left 1)** | Strictly unsampled **`nowcast_only`** operational fidelity on the 10 human-virus genera under `C50` (`ridge_combo` vs `local_level`, reference truth = full-sampling metagenomic panel): TX 2022–23 & 2024 (**`post-hoc`**) side-by-side with **WastewaterSCAN (`preregistered ADR-018`)**. **Headline:** primary trend-direction endpoint **D1 did not replicate** (`58.2%` vs `56.5%`, `+1.67 pp [-1.90, +5.60]`), and **both methods sit near the 50% random baseline** (dashed reference line at `0.50`). **Secondary evidence:** modest exceedance-ranking AUROC gain (**D2**: `0.778` vs `0.745`, `+0.0334 [+0.0088, +0.0588]`, `129/840` events across `14/14` sites) | `decision_metrics_v1/tables/plant_decision_metrics.csv`, `wwscan_decision_v1/tables/{gates,plant_decision_metrics}.csv` |
| **b (Left 2)** | WastewaterSCAN secondary per-virus `nowcast_only` exceedance AUROC (`9/10` human-virus genera modestly improved by `ridge_combo`) contrasted with raw `+1.0 SD` threshold recall (`3.88%` overall; `0%` on 8/10 viruses), visually demonstrating the replicated shrinkage under-alerting limit (alongside TX 2024 `19.1%` recall annotation) | `wwscan_decision_v1/tables/per_virus_decision_metrics.csv`, `decision_metrics_v1/tables/plant_decision_metrics.csv` |
| **c (Right)** | **Side-by-side taxonomic borrowing spectrum (TX vs WastewaterSCAN):** abundance-quintile borrowing gain over Bacteria for `Phage`, `Other virus`, `Human-virus panel`, and `Eukaryota` (`plant` / `two_way` 95% CIs), showing TX viral excess (**`post-hoc` sample-level bootstraps, ADR-016 C**; Eukaryota non-robust) directly next to **WastewaterSCAN `preregistered B3 FAIL`** (`All virus −0.0060 [−0.0257, +0.0139]`, unreplicated), with an inset/annotation noting positive absolute borrowing of human viruses on WWSCAN (`mean b = 0.122`) explicitly badged as **`descriptive` (not a preregistered test)** | `synchrony_boot_v1/tables/stratified_boot.csv`, `synchrony_v1/tables/{quintile,virus}.csv`, `wwscan_val_v1/tables/{gates,b3_borrowing_boot,b3_genus}.csv` |

**Mandatory caption disclosures for Fig 6:**
1. Operational metrics in panels **a–b** evaluate **reduced-sampling metagenomic fidelity** against the full-sampling metagenomic panel (`truth_z`), not clinical cases or ddPCR assays; `network_mean` AUROCs (`0.95–0.99`) reflect ~50% observed-site overlap under `C50` and are placed in Supplement S4 rather than claimed as pure prediction.
2. In panel **a**, the headline outcome on WastewaterSCAN is that **primary endpoint D1 failed to replicate and both methods achieve only `56.5–58.2%` trend accuracy (near the 50% random baseline)**; D2 exceedance AUROC (`+0.033`) is explicitly framed as modest secondary evidence.
3. In panel **c**, TX sample-level bootstraps (ADR-016 C) are labeled **`post-hoc`**; TX viral excess over Bacteria is reported as **single-source and externally unreplicated** (`B3 fail`); and the positive absolute borrowing of human viruses on WastewaterSCAN is explicitly labeled **`descriptive` (not a preregistered test)**.

---

## Supplement figures & tables (generated after advisor sign-off)

- **Table S1:** Complete preregistered decision ledger (ADR-001 through ADR-019, including all failed and withdrawn gates).
- **Table S2:** Complete toy-gate verification ledger (`docs/paper1/tables/tableS2_toy_gates.csv`).
- **S-A1 to S-A4:** New Haven facts, rolling-origin design, `v1` 4-component trajectories (earlier Fig 2a), TX 28-series inventory.
- **S-B1 to S-B4:** TX count floor (`>= 10`), `ridge_combo` 7 fitted weights, `post-hoc` prospective $\text{MDE}_{80}$ curves & `target_only` sensitivity (`sentinel_power_v1`, ADR-016a Part B) + `S+D` weekly recalibration path (`path_2024.csv`), factor-1 loadings.
- **S-C1 to S-C3:** TX 4-scheme sample-level bootstrap forest (`synchrony_boot_v1`, `post-hoc`), full WWSCAN `network_mean` / `all_eval` operational comparison (showing why `network_mean` AUROC is `0.98–0.99` for both models), and full 10-run TX bridge scatterplots.
- **S-D1 (Supplement S6):** Semi-synthetic QC detection limits (`qc_injection_v1`, ADR-019, `notebooks/19_qc_injection_detection_limits.ipynb`): T1–T4 detection-limit curves (`wwdl qc` vs `ridge_diag`, CLR PCA, depth, zero fraction; preregistered Q1 strengths marked, 0/3 pass) and Q2 sanity check. Source: `experiments/qc_injection_v1/tables/{gates,curves,q2_sanity}.csv`.
