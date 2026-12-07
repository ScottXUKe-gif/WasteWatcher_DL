# Paper 1 — Manuscript Blueprint, Narrative Takeaways, and Claim Provenance

> **Target venues:** *Nature Communications* / *Genome Biology* (Method + Predictability Bounds + Community Toolkit).
> **Review checkpoint (2026-12-07):** This outline and its companion [figure_plan.md](figure_plan.md) fix the paper's
> biological/surveillance narrative, 6-figure allocation, preregistered-vs-post-hoc boundaries, and exact table
> provenance **before** redrawing figures or rewriting `paper1_manuscript_skeleton.tex`. Every cited number traces to a
> committed CSV/readout in this repository (to be verified automatically by `scripts/audit_manuscript_numbers.py`).

---

## Working Title & Draft Abstract

**Working title.** *Predictability geometry, calibrated cross-site reconstruction, and operational boundaries of
wastewater metagenomic surveillance*

**Draft abstract (~195 words).**
Wastewater metagenomics promises broad, pathogen-agnostic epidemic surveillance, yet fundamental questions remain
unresolved: whether complex deep or foundation models extract nonlinear temporal dynamics from sewage time series,
whether cross-site imputation can safely reduce sampling budgets, and which statistical properties generalize across
independent surveillance networks. Across three cohorts—New Haven (single-site development), Texas (21 wastewater
plants across two campaigns), and a preregistered national validation across 11 U.S. states (WastewaterSCAN, 14 sites,
426 paired-end metagenomes)—we show that single-site temporal forecasting saturates near simple exponential smoothing,
consistent with municipal sewage acting as a short-memory, continuously flushed mixed fluid. Learnable community-level
signal instead splits cleanly into two components: linear same-week cross-site coupling (`+10.55%` MSE skill on 13/14
national sites) and static, heavy-tailed, low-rank sample covariance (`+179` to `+442` nats per sample), with deep and
conditional factor models adding `<= 0.15%` MSE or `<= 0.0005` nats/genus. Exploiting this geometry, we introduce
`wwdl`, a lightweight calibrated framework and CLI for cross-site reconstruction, online conformal uncertainty
recalibration (`S+D`), and unsupervised sample quality control (`wwdl qc`) that catches normal-depth compositional
anomalies missed by read-depth filtering. Finally, preregistered external testing establishes four operational
boundaries: cross-site structure replicates nationally while database reclassification (`1.10×` weekly variation) bars
direct cross-pipeline numeric pooling; unsampled short-term viral trend direction remains near chance (`56.5–58.2%`)
even as exceedance ranking improves (`AUROC 0.778 vs 0.745`, 9/10 viruses); raw point-estimate cutoffs severely
under-alert under shrinkage (`3.9–19.1%` recall); and Texas excess viral borrowing over bacteria fails to replicate
nationally.

---

## 1. Four Core Takeaways (Biological, Ecological, and Surveillance Interpretation)

Rather than a benchmark catalog, the manuscript is structured around **four overarching insights** about urban
wastewater microbiomes and genomic surveillance:

1. **Urban sewage is a short-memory mixed fluid on weekly timescales—explaining why single-site deep and foundation
   models hit a hard predictability ceiling (Fig 2, Table 1).**
   Unlike host gut microbiomes or bioreactors with slow ecological succession, municipal wastewater is a short-residence,
   continuously flushed population-scale aggregate dominated by stochastic mixing, catchment inflow, and sampling noise.
   Across three independent cohorts (New Haven, Texas, and national WastewaterSCAN), single-site one-step forecasting
   saturates near exponential smoothing (`SES` / 2-parameter `LocalLevelPLN`), while AR, AutoARIMA, TimesFM 3.0, and
   Chronos add no gain.
2. **Learnable multi-site metagenomic signal separates into a linear spatial-synchrony layer and a static, bursty
   (heavy-tailed) low-rank sample layer (Figs 2–3, Table 1).**
   Same-week linear borrowing (`ridge_combo`) outperforms single-site smoothing on every Texas plant (`10/10`, `21/21`)
   and replicates prospectively on `13/14` national WastewaterSCAN sites (`+10.55%`), whereas deep imputation
   (`gt_impute`) adds `<= 0.15%`. Virtually all remaining joint structure across 1,154–1,745 genera resides in static
   low-rank Student-$t$ sample covariance (`+179 / +361 / +442` nats per sample), while cross-site conditional nonlinear
   factors add `<= 0.0005` nats/genus (TX) and `7.9e-6` (WWSCAN). This empirical geometry explains why a compact,
   interpretable framework (`wwdl`) already approaches the learnable information ceiling.
3. **Background community covariance acts as an intrinsic, depth-independent quality sensor (`wwdl qc`, Fig 5).**
   Exact orthogonal decomposition of each sample's residual Mahalanobis distance ($\delta_\parallel^2 + \delta_\perp^2$)
   separates coherent multi-taxon shifts from genus-specific library sparsity across both Texas and WastewaterSCAN.
   Sequencing depth is not the primary driver of global community anomalies (TX `ρ = 0.03–0.06`; WWSCAN 95% CI excludes
   `|ρ| >= 0.25`), whereas within-site host/Eukaryota read shifts track coherent community perturbations ($\delta_\parallel^2$)
   and zero fraction tracks taxon-specific noise ($\delta_\perp^2$). Routine depth QC misses severe normal-depth
   compositional outliers (`BRSV_TX1` in TX; `CA_Los_Angeles 2026-02-12` in WWSCAN) that `wwdl qc` flags unsupervised.
4. **Four empirical operating boundaries govern real-world genomic wastewater surveillance (Figs 3c, 4, 6).**
   - *Operational viral fidelity (strictly unsampled cells):* Spatial borrowing modestly improves relative exceedance
     ranking (`AUROC 0.778 vs 0.745`, 9/10 human viruses; secondary gate D2 pass), **but** short-term trend direction on
     unsampled half-week slots sits near random chance (`56.5–58.2%`, primary gate D1 fail), and raw `+1.0 SD` cutoffs
     on MSE-shrunk predictions severely under-alert (`19.1%` TX 2024; `3.88%` WWSCAN). Alerting therefore requires
     shrinkage-adjusted thresholds or calibrated exceedance probabilities rather than raw point estimates.
   - *Network design & calibration:* Heuristic coverage-based sentinel selection does not beat random site selection
     (`P-sentinel / P-random = 0.977`, 26/50 draws); frozen intervals drift (`5/6` scenarios) until restored by `S+D`
     online conformal recalibration (`6/6`), though pooled calibration still leaves single-genus heterogeneity (`42–52%`
     outside band); and post-hoc MDE sensitivity (Supplement S3) shows that **spatial breadth (number of sites), not
     duration**, governs power to separate sampling strategies.
   - *Structural replication vs numeric portability:* All `3/3` structural gates replicate from Texas to 11 U.S. states,
     yet reclassifying 10 TX runs with an updated Kraken2/Bracken database shifts composition by **`1.10×` a routine
     weekly change** (union-genus `ρ = 0.511`, `78.2%` genus recall). Multi-network surveillance can transfer statistical
     architecture across cohorts, but cannot pool absolute abundances across unharmonized reference databases.
   - *Taxonomic synchrony is not guaranteed to generalize:* Texas's excess borrowing of phages and other viruses over
     abundance-matched bacteria (robust to `post-hoc` sample-level bootstraps in TX; Eukaryota withdrawn) **failed to
     replicate** on the national winter WastewaterSCAN cohort (`B3 fail: −0.0060`), underscoring that single-region
     ecological contrasts require external replication before generalization.

---

## 2. Manuscript Section-by-Section Flow

1. **Introduction**
   - Promise vs open questions in wastewater metagenomic surveillance: temporal predictability, reduced-sampling
     network design, uncertainty calibration, unsupervised sample QC, and cross-network generalization.
   - Framing the deliverable: `wwdl` as a lightweight, calibrated framework grounded in empirical predictability bounds
     and verified by preregistered external validation.
2. **Results** (six sections aligned 1-to-1 with Figures 1–6)
   - **§2.1 The `wwdl` framework and three-cohort study architecture (Fig 1).** Unified architecture (`ridge_combo` +
     static low-rank $t$ covariance + `S+D` online calibration + orthogonal Mahalanobis QC + `wwdl forecast` / `wwdl qc`
     CLI); three cohorts (New Haven development, TX 2022–23 & 2024 primary multi-site, WastewaterSCAN 11-state national
     validation); calibrate-then-deploy protocol. Explicit upfront note that cohorts differ simultaneously in rank,
     capture protocol, depth, cadence, and database (no causal cross-cohort attribution).
   - **§2.2 Why `wwdl` is designed this way: short-memory single-site saturation and cross-site borrowing bounds
     (Fig 2, Table 1).** Three-cohort single-site saturation (New Haven dev, TX external, WastewaterSCAN B1 external; AR,
     AutoARIMA, TimesFM 3.0, Chronos fail to beat simple smoothers); same-week cross-site `ridge_combo` beats
     single-site smoothing on `10/10` and `21/21` TX plants while deep `gt_impute` adds `<= 0.15%`. **Table 1 (Bounds)**
     synthesizes why the lightweight design already approaches the learnable ceiling.
   - **§2.3 National structural replication and cross-database portability limits (Fig 3, Table 2).** Side-by-side TX and
     WastewaterSCAN residual headroom ladders (`indep → gauss_lr → t_lr → conditional`, `B2b/B2c` pass); WastewaterSCAN
     `B2a` per-site skill (`+10.55%`, 13/14 sites); paired with the 10-run TX pipeline bridge (Aitchison shift ratio
     `1.10`, union `ρ = 0.511`), establishing *structural replication without direct cross-database numeric portability*.
   - **§2.4 Downstream 1 — Reduced-sampling network design and `S+D` online uncertainty calibration (Fig 4, Table 3).**
     TX `sentinel_v1` borrowing across 6 scenarios; preregistered `P-sentinel` vs 50 `P-random` comparison (`26/50`);
     explicit main-text disclosure of unequal hidden-cell budgets (`C50` `51.0%` vs `P-sentinel` `57.8%`, `target_only`
     ratio `0.875 [0.644, 1.187]`); representative virus trajectories with `S+D` bands; `S+D` coverage recovery (`6/6`)
     and pooled-only genus/virus heterogeneity limit; one-sentence `post-hoc` note pointing to Supplement S3 that spatial
     breadth (sites), not duration, governs MDE sensitivity.
   - **§2.5 Downstream 2 — Unsupervised sample quality control via orthogonal community decomposition (Fig 5).** Exact
     Mahalanobis split ($\delta_\parallel^2 + \delta_\perp^2$); TX and WastewaterSCAN (`descriptive B4`, CI excluding
     `|ρ| >= 0.25`) covariate associations; dual-cohort normal-depth compositional outlier cases (`BRSV_TX1` and
     `CA_Los_Angeles 2026-02-12`) alongside low-depth dropouts; leak-free `wwdl qc` CLI workflow.
   - **§2.6 Downstream 3 — Operational viral surveillance fidelity and the cross-cohort borrowing boundary (Fig 6,
     Table 3).** Explicit non-circular ground-truth definition (full-sampling metagenomic panel = operational fidelity,
     not clinical truth; strictly hidden `nowcast_only` primary view). TX exploratory baseline paired with preregistered
     WastewaterSCAN replication (ADR-018): **headline**—primary trend-direction endpoint D1 did not replicate and both
     methods remain near 50% chance (`56.5–58.2%`); **secondary evidence**—modest exceedance-AUROC gain (`0.778 vs
     0.745`, 9/10 viruses, D2 pass) alongside replicated raw-threshold shrinkage under-alerting (`19.1%` TX 2024; `3.88%`
     WWSCAN). Side-by-side TX (`post-hoc` sample-level bootstraps; Eukaryota dropped) vs WastewaterSCAN (`preregistered
     B3 fail`) borrowing spectrum, noting positive absolute human-virus borrowing on WWSCAN (`0.122`) strictly as
     `descriptive`.
3. **Discussion**
   - Physical/ecological synthesis of the four takeaways and guidance for public-health surveillance deployments.
   - Explicit limitations: non-clinical reference truth (clinical/ddPCR linkage deferred to follow-up/revision), 10.5-week
     winter national window with 9 single-site states, pooled-only calibration, 2024 point-weight staleness (`2.1–5.4%`),
     and unharmonized taxonomic databases.
   - Why a count-layer model is kept outside `ridge_combo` (TX reporting floor `>= 10`, high median panel counts ~170,
     `<= 1%` single-site temporal gain).
4. **Methods & Code Availability**
   - Unified `wwdl` formulation (CLR, LOO normalization, shrunk-variance standardization, `ridge_combo`, shrunk low-rank
     Student-$t$ covariance, calibrate-then-deploy, `S+D` conformal calibration, orthogonal QC, `wwdl` CLI).
   - **Single-site module attribution:** Explicitly credits `microbe-quant` as the origin of the single-site baseline
     formulation and frozen external benchmarks (`AutoARIMA`, `TimesFM 3.0`), archived verbatim in
     `experiments/mq_reference/tables/` and vendored read-only in `third_party/microbe_quant/`, and documents exact
     numerical equivalence ($\max |\Delta| \le 10^{-12}$, ADR-015) of native `wwdl.single_site`.
   - Preregistration discipline (ADRs 001–018, toy checks, no-leakage tests; main text stays de-ADR'd while Supplement
     Table S1 provides the complete pass/fail/withdrawn ledger).

---

## 3. Main Figures (6) and Main Tables (3)

| Fig | Section & Narrative Role | Panels & Core Content | Epistemic Badges & Boundaries |
|---|---|---|---|
| **Fig 1** | **Framework & cohorts** | **a** `wwdl` end-to-end schematic & CLI (`wwdl forecast`, `wwdl qc`); **b** 3 cohorts: New Haven (42 samples, 25 targets), TX (`10 × 40` / `21 × 22`), WastewaterSCAN (11 states, 14 sites × 22 half-week slots, 426 runs); **c** calibrate-then-deploy timeline & 4 visibility masks | Cross-cohort differences declared up front; no causal attribution |
| **Fig 2** | **Why this design** | **a** 3-cohort single-site MSE saturation (NHV dev, TX ext, **WWSCAN B1 ext**); **b** abundance-tier ladder (+ MAE contrast); **c** TX `baseline_v2` AR/Chronos failure; **d** TX cross-site `local_level` → `ridge_combo` (10/10, 21/21) → `gt_impute` (≤ 0.15%) | NHV/TX single-site read exclusively from `mq_reference/tables/` (parity $\le 10^{-12}$ with `wwdl.single_site`); pairs with **Table 1** |
| **Fig 3** | **External reliability & portability** | **a** Side-by-side residual headroom ladder (**TX 2022–23, TX 2024, WWSCAN B2b/B2c**); **b** WWSCAN **B2a** per-site Task B skill (`+10.55%`, 13/14 sites); **c** 10-run TX pipeline bridge (Aitchison shift ratio `1.10`, union `ρ = 0.511`, recall `78.2%`) | Paired claim: **structure replicates (3/3 B2 gates pass), cross-database numeric values are not directly portable** |
| **Fig 4** | **Downstream 1: Reduced sampling & `S+D` calibration** | **a** TX `sentinel_v1` skill (6 scenarios) + **preregistered `P-sentinel` vs 50 `P-random` strip** (26/50); **b** representative virus trajectories (`HOU B9`, 4 viruses) with `S+D` bands; **c** `S+D` coverage recovery (`6/6`); **d** per-genus & virus 95% coverage heterogeneity limit | All 4 main panels **preregistered**; unequal budgets (`51.0%` vs `57.8%`, `target_only` `0.875`) in main text; `post-hoc` MDE curves in **Supplement S3** |
| **Fig 5** | **Downstream 2: Unsupervised sample QC (`wwdl qc`)** | **a** Within-site covariate association forest ($\delta_\parallel^2$, $\delta_\perp^2$): TX + WWSCAN (**`descriptive` B4**); **b** dual-cohort flagged profiles: 3 TX cases + **WWSCAN normal-depth outlier (`CA_Los_Angeles 2026-02-12`)** | WWSCAN B4 badged **`descriptive`**; depth wording strictly "95% CI excludes $|\rho| \ge 0.25$" |
| **Fig 6** | **Downstream 3: Operational viral fidelity & borrowing boundary** | **a–b (Left)** Strictly unsampled `nowcast_only` viral fidelity (`C50`, 10 human viruses): TX (`post-hoc`) + **WWSCAN preregistered ADR-018** (**headline: primary D1 fail, both models `56.5–58.2%` near 50% chance**; **secondary:** D2 AUROC `0.778 vs 0.745`, 9/10 viruses + replicated raw-threshold recall limit `3.88%`); **c (Right)** TX (`post-hoc` sample bootstraps, Eukaryota dropped) vs **WWSCAN `preregistered B3 FAIL`** side-by-side | Truth explicitly defined as **full-sampling metagenomic panel** (not clinical truth); TX bootstraps badged **`post-hoc`**; WWSCAN positive human-virus borrowing (`0.122`) badged **`descriptive`** |

| Table | Content | Source files |
|---|---|---|
| **Table 1** | **Predictability & structure bounds**: 3-cohort single-site ceiling, linear cross-site gain, deep-model bound (`<= 0.15%`), static low-rank $t$ vs conditional factor headroom (TX + WWSCAN), point-weight staleness bound (`<= 1.3%` / `2.1–5.4%`), genus-calibration oracle floor | `mq_reference/tables/`, `wwscan_val_v1/tables/b1_*`, `impute_v1a/real/tables/gates.csv`, `headroom_v3/tables/ladder.csv`, `wwscan_val_v1/tables/gates.csv`, `sentinel_online_v1/real/step0_readout.md`, `sentinel_gcal_v1/toy/tables/diag_oracle_floor.csv` |
| **Table 2** | **Cross-cohort single-site & structural replication summary**: New Haven (dev), TX (2022–23, 2024), WastewaterSCAN (B1, B2a/b/c, B3, TX bridge) | `mq_reference/tables/` (parity $\le 10^{-12}$ with `wwdl.single_site`, ADR-015), `impute_v1a/real/tables/gates.csv`, `headroom_v3/tables/ladder.csv`, `wwscan_val_v1/tables/gates.csv`, `wwscan_val_v1/tx_bridge/tables/bridge_summary.csv` |
| **Table 3** | **Operational deployment, calibration & viral fidelity summary**: TX `sentinel_v1` / `sentinel_calib_v1` / `sentinel_power_v1` (`target_only`) + `decision_metrics_v1` (`post-hoc`) + WWSCAN `wwscan_decision_v1` (preregistered ADR-018 D1/D2) | `sentinel_v1/real/tables/gates.csv`, `sentinel_calib_v1/real/tables/gates.csv`, `sentinel_power_v1/tables/target_only_comparison.csv`, `decision_metrics_v1/tables/plant_decision_metrics.csv`, `wwscan_decision_v1/tables/gates.csv` |

---

## 4. Verified Quantitative Claims and Exact CSV Provenance

### 4.1 Datasets
- **New Haven (single-site development):** 42 site samples (`2022-09-07` to `2023-06-28`), 25 one-step target dates, 14,229 reference units, zero fraction `0.327`. Source: `third_party/microbe_quant/outputs/dataset/summary.json`, `experiments/mq_reference/tables/new_haven/`.
- **Texas (multi-site primary):** 826 raw samples, 4,448 genera, 2.0–72.9 M reads/sample (median 14.3 M), 21 distinct plants across 2 campaigns:
  - `2022-23`: 10 plants in 2 cities × 40 weeks (342 observed; sentinel start at week index 6 leaving 34 weeks, 331 observed; 1,154 panel genera; 11.1% zero cells).
  - `2024`: 21 plants in 9 cities × 22 weeks (409 observed; 1,478 panel genera; 8.0% zero cells).
  - Raw count floor: smallest positive raw count is `10`; per-genus median counts `165 / 185`.
  - Source: `experiments/data_facts_v1/tables/{plants,panels,count_floor,count_floor_genus}.csv`, `experiments/baseline_v2/decision_readout.md`.
- **WastewaterSCAN (`PRJNA1438722`, national external validation):** 426 paired-end Twist viral hybrid-capture runs processed cleanly (`0` missing) via `SRA-Toolkit 3.1.1` → `Kraken2 2.1.3` (`k2_standard_20240904`) → `Bracken v3.0 (-l G -t 10)`.
  - Panel: 14 sites across 11 U.S. states × 22 consecutive half-week slots (`2026-01-08` to `2026-03-23`), 287 / 308 observed site-slots (`93.2%` occupancy), **1,745 panel genera** (≥ 50% prevalence in first 10 slots), all 10 human-virus panel genera present.
  - Raw-date single-site series (B1): 14 site series, 27–33 dates each.
  - Source: `experiments/wwscan_val_v1/tables/{panel_facts,b1_series}.csv`.

### 4.2 Single-site saturation & cross-site borrowing (Fig 2 + Table 1)
- **New Haven (dev, 25 dates):** `v1 (4-way)` MSE reduction vs `SES +4.65%`, `Nested history mean +4.63%`, `Projected Taxon AR +3.26%`, `TimesFM 3.0 +6.57%`, `AutoARIMA +17.90%`, `LocalLevelPLN +0.87%` (15/25 dates; derived CI `[−1.0%, +2.1%]`). On MAE, `v1` loses to `TimesFM 3.0` (`−3.3%`). Source: `experiments/mq_reference/tables/new_haven/paired_vs_v1.csv` (parity `<= 1.39e-13` / `9.56e-13` with native `wwdl.single_site`, ADR-015).
- **Texas (external, 28 series, 247 targets):** `v1` beats `Projected Taxon AR` (`+6.7% [+5.0, +8.3]`, 28/28), `Nested history mean` (`+2.4%`), and `SES` (`+1.0% [+0.1, +1.8]`, Holm `p = 0.0345`; `+0.03% [−0.8, +0.8]` in `2022-23`), while simpler `LocalLevelPLN` is at least as good overall (`v1 vs PLN −0.7% [−1.7, +0.6]`) and in all 6 abundance tiers (`−0.2%` to `−3.8%`). On MAE, `v1` loses to `SES` (`−1.0%`) and `PLN` (`−1.1%`). Source: `experiments/mq_reference/tables/texas/{v1_vs_comparators,tier_reduction}.csv`.
- **Texas multi-site temporal baselines (`baseline_v2`):** Pooled AR, cross-plant AR, Chronos-Bolt, and Chronos-2 do not beat EWMA (e.g., Chronos-2 `−0.014 [−0.058, +0.029]` in 2022–23; `−0.073 [−0.196, −0.008]` in 2024). Source: `experiments/baseline_v2/tables/decision.csv`.
- **WastewaterSCAN (external B1, 14 site series):** `v1 (4-way)` beats `Last value` (`+34.6%`, 14/14), `Projected Taxon AR` (`+3.86% [+2.87%, +5.03%]`, 14/14, Holm `p < 0.001`), and `Nested history mean` (`+4.46%`, Holm `p < 0.001`), but is indistinguishable from `SES` (`+0.86% [−0.66%, +2.33%]`, 9/14, Holm `p = 0.15`, MAE `−0.59%`); `LocalLevelPLN` is indistinguishable from `SES` (`−1.82% [−5.07%, +1.30%]`). Source: `experiments/wwscan_val_v1/tables/b1_single_site_comparisons.csv`.
- **Cross-site borrowing & deep-model bound (TX):** `ridge_combo` vs `local_level` (fold $z$ scale): Task A impute `+6.4% / +6.6%` (`2022-23 / 2024`), Task B nowcast `+16.8% / +13.6%`, beating `local_level` on `10/10` and `21/21` plants. Deep `gt_impute` adds `<= 0.15%`. Source: `experiments/impute_v1a/real/tables/{gates,per_plant_mse}.csv`.

### 4.3 External reliability & portability limits (Fig 3)
- **TX residual headroom ladder:** Low-rank Gaussian gains `+0.126 to +0.176` nats/genus; Student-$t$ tails add `+0.028 to +0.068` (Task B total `+0.155 / +0.244` nats/genus, derived `≈ 179 / 361` nats/plant-week); conditional factor models add `<= 0.0005` nats/genus (`<= 0.6 / 0.7` nats/plant-week). Source: `experiments/headroom_v3/tables/ladder.csv`.
- **WastewaterSCAN preregistered B2 (3/3 gates PASS):**
  - **B2a:** `ridge_combo` vs `local_level` Task B skill **`+10.55%`** (`[+7.09%, +14.0%]`, **13/14 sites**, range `−0.2%` Las Vegas NV to `+21.8%` Rochester MN).
  - **B2b:** `t_lr` NLL gain over `indep` **`+0.2533`** nats/genus (`gauss_lr +0.2123`, $t$ tail `+0.041`; derived `≈ 442` nats/site-slot).
  - **B2c:** Best conditional factor gain over `t_lr` **`+0.000008`** nats/genus (`t_lr_cscale +7.9e-6`, `t_lr_cmean −3.4e-5`).
  - Source: `experiments/wwscan_val_v1/tables/{gates,b2_per_plant_mse,b2_headroom_ladder}.csv`.
- **TX 10-run pipeline bridge (portability limit):** Shared-genus CLR `r = 0.873`, `ρ = 0.822`, `100%` human-virus panel overlap (`10/10` runs), **but** `78.2%` original-genus recall (`>= 10` reads), union-genus Spearman **`0.511`**, and median Aitchison shift ratio **`1.10`** (`0.94–1.22`; `6/10 > 1.0`, all `5/5` 2024 runs `1.12–1.22`). Database shift did not meet the `< 1.0` smaller-than-weekly-variation criterion → claim restricted to **structural replication**, not direct cross-database numeric portability. Source: `experiments/wwscan_val_v1/tx_bridge/tables/{bridge_summary,bridge_metrics}.csv`.

### 4.4 Downstream 1 — Reduced-sampling design & `S+D` calibration (Fig 4; MDE in Supplement S3)
- **Borrowing under reduced sampling (TX `sentinel_v1`, Task B):** Passes skill gate (`> 3%`, CI low `> 0`) in 4/6 scenarios (`2022-23 C50 +0.079`, `C33 +0.069`; `2024 P-sentinel +0.095`, `P-random +0.086`); fails in `2024 C50 +0.047 [−0.009, +0.099]` and `C33 +0.020`. Coverage-based sentinel selection is no better than chance (`P-sentinel / P-random = 0.977 [0.558, 1.375]`, 26 of 50 draws). 2024 virus trajectory `r`: full `0.71 [0.67, 0.74]` (`C50`) vs `0.61 [0.46, 0.76]` (`P-sentinel`); `nowcast_only` `0.26–0.42`. Source: `experiments/sentinel_v1/real/tables/{gates,plant_metrics_2024,trajectory_r_views}.csv`.
- **Unequal hidden-cell budget disclosure & `target_only` sensitivity (`post-hoc`, ADR-016a Part B — in main text):** `C50` and `P-sentinel` hide `51.0%` vs `57.8%` of evaluation cells (`0.510 / 0.578 ≈ 0.882`). Under `full_window`, `C50 / P-sentinel` MSE ratio is `0.772 [0.534, 1.345]` (9 zero-error kept plants inflate between-plant variance `11.6×`: `0.245` vs `0.021`). On strictly hidden cells (`target_only`, `0.882 × 0.875 ≈ 0.772`), the ratio is **`0.875 [0.644, 1.187]`** (between-plant variance `0.116` vs `0.138`)—roughly half of `C50`'s full-window log-scale advantage stems from sampling `6.8` pp more cells, and the contrast remains inconclusive. Source: `experiments/sentinel_power_v1/tables/target_only_comparison.csv`.
- **Online conformal recalibration (`S+D`, TX `sentinel_calib_v1`):** Frozen intervals drift out of `[0.92, 0.98]` in 5/6 scenarios (`95%` coverage `0.889–0.925`); `S+D` restores `95%` (`0.926–0.939`) and `80%` (`0.772–0.790`) bands in **6/6 scenarios** (`ΔNLL −0.0001` to `−0.0006` nats/genus). Limit: `42–52%` of genera fall outside `[0.92, 0.98]` (excluding `P-random`), and virus miscalibration flips across campaigns (Enterovirus `0.878 / 0.700` in 2024 vs `0.976 / 0.885` in 2022–23; Betacoronavirus `0.909 / 0.750` in 2022–23 vs `0.989 / 0.903` in 2024). Source: `experiments/sentinel_calib_v1/real/tables/{gates,summary,genus_*}.csv`.
- **Prospective $\text{MDE}_{80}$ network sizing (`post-hoc`, ADR-016a Part B — Supplement S3; one sentence in main text):** Plants—not weeks—govern sensitivity (`12w → 52w` shifts $\text{MDE}_{80}$ by `<= 2.5 pp`). Under `target_only` (`full_window` in parentheses): `P = 21` resolves `32.3–32.5%` (`> 45%`); `P = 80` resolves `18.8–20.1%` (`25–26%`); `P = 120` resolves `14.9–17.4%` (`20–22%`). Source: `experiments/sentinel_power_v1/tables/{mde_summary,mde_power_curves}.csv`.

### 4.5 Downstream 2 — Unsupervised sample QC & `wwdl qc` CLI (Fig 5)
- **TX `qc_decomp_v1`:** $\delta_\parallel^2$ shows near-zero depth correlation (`ρ = 0.03 / 0.06`), tracks within-plant Eukaryota share (`0.22 / 0.28`, as does $\delta_\perp^2$ `0.25 / 0.25`; Factor 1 `|ρ| = 0.49`), while zero fraction tracks $\delta_\perp^2$ (`0.37 / 0.33`). 15 flagged plant-weeks (`8 / 7`), including normal-depth (`BRSV_TX1 2024-07-01`: $\delta_\parallel^2 = 11.1$, $\delta_\perp^2 = 10.3$, depth `+0.16`), low-depth (`EPS J3 2024-03-25`: depth `−0.66`, zero fraction `+0.36`), and high-Eukaryota (`HOU Z9 2022-07-04`: Euk `+0.58`) cases. Source: `experiments/qc_decomp_v1/real/tables/{assoc,flags,cells_*}.csv`.
- **WastewaterSCAN B4 (`descriptive` only, not gated):** Across 259 scored site-slots, `|log10_depth|` vs $\delta_\parallel^2$ has `ρ = 0.112 [−0.006, +0.243]` (**95% CI excludes `|ρ| >= 0.25`**), `zero_frac` tracks $\delta_\perp^2$ (`+0.462 [+0.309, +0.619]` vs $\delta_\parallel^2$ `+0.058`), and `|euk_share|` (primarily host/human under `k2_standard`) tracks $\delta_\parallel^2$ (`+0.291 [+0.158, +0.410]`) and $\delta_\perp^2$ (`+0.178`). 7/259 cells (`2.7%`) flagged, including normal-depth compositional outliers (`CA_Los_Angeles 2026-02-12`: `q/G = 5.36`, $\delta_\parallel^2 = 5.19$, $\delta_\perp^2 = 5.36$, depth `−0.11`; `TX_Garland 2026-01-26`: `q/G = 2.43`, depth `+0.05`) alongside low-depth dropouts (`TX_Laredo 2026-02-16`: depth `−0.74`). Source: `experiments/wwscan_val_v1/tables/{b4_qc_assoc,b4_qc_cells}.csv`.
- **Tool deliverable:** Fold-internal leak-free implementation packaged as `wwdl qc` (`src/wwdl/qc_tool.py`, `src/wwdl/cli.py`), paired with `wwdl forecast`.

### 4.6 Downstream 3 — Operational viral fidelity & borrowing-spectrum boundary (Fig 6)
- **Non-circular ground-truth scope:** Reference `truth_z` is the **full-sampling metagenomic panel** standardized on each site's calibration window—measuring **reduced-sampling operational fidelity**, not external clinical or ddPCR truth. Because `network_mean` under `C50` averages ~50% physically observed sites, both `ridge_combo` and `local_level` reach `0.95–0.99` AUROC (`0.968–0.969` vs `0.951–0.958` TX `C50`; `0.984` vs `0.990` WWSCAN `C50`); all primary evaluations therefore use strictly hidden **`nowcast_only`** cells (`0%` overlap).
- **TX operational fidelity (`post-hoc descriptive`, ADR-016a Part A):** On `nowcast_only`, `ridge_combo` beats `local_level` in `12/12` `(campaign × scenario × view)` cells on both trend accuracy and exceedance AUROC (all plant-cluster 95% CI lows `> 0`); under `C50`, trend accuracy rises `+7 to +10 pp` (`61.7–66.0%` vs `51.6–58.7%`) and exceedance AUROC reaches `0.760–0.836` (`0.668` in 2024 `P-sentinel`). On `network_mean`, borrowing nearly doubles 2024 `P-sentinel` surge F1 (`0.786` vs `0.410`). Source: `experiments/decision_metrics_v1/tables/{plant,network,per_virus}_decision_metrics.csv`.
- **WastewaterSCAN prospective replication (`preregistered`, ADR-018, commit `d703e1b`, `C50` Task B, `n = 840` hidden evaluations across 14 sites × 12 eval slots × 10 human viruses; *transparency note:* drafted after B2/B3 were observed, strictly prior to running any WWSCAN `C50` deployment or operational metrics):**
  - **Headline — Primary Gate D1 (`nowcast_only` 3-slot trend direction) did NOT replicate, and both methods sit near 50% chance:** `ridge_combo` `58.21%` vs `local_level` `56.55%` (`+1.67 pp`, site-cluster 95% CI `[−1.90, +5.60] pp`; 7/10 viruses higher, CI crosses 0). Without physical sampling, short-term viral trend direction on half-week slots is barely above random guessing (`50%`).
  - **Secondary/auxiliary evidence — Gate D2 (`nowcast_only` exceedance `z > 1.0` AUROC) passes modestly (`129 / 840` positive events across `14 / 14` sites):** `ridge_combo` **`0.7783`** vs `local_level` `0.7449` (`+0.0334 [+0.0088, +0.0588]`), improving on **9 of 10** human-virus genera (led by `Norovirus 0.805`, `Rotavirus 0.796`, `Sapovirus 0.785`, `Mamastrovirus 0.778`, `Bocaparvovirus 0.774`; only `Mastadenovirus 0.743` vs `0.751` slightly lower).
  - **Deployment context:** Overall `C50` 1,745-genus MSE skill is `+5.49%` (`84` hidden site-slots).
  - **Replicated shrinkage warning:** Raw `+1.0 SD` cutoffs on MSE-shrunk `nowcast_only` predictions yield only **`19.1%`** recall in TX 2024 `C50` and **`3.88%`** (`5 / 129`; `0%` on 8/10 viruses) in WWSCAN `C50` despite `0.76–0.78` AUROC.
  - Source: `experiments/wwscan_decision_v1/tables/{gates,deploy_summary,plant_decision_metrics,network_decision_metrics,per_virus_decision_metrics}.csv`.
- **Taxonomic borrowing-spectrum boundary (TX vs WastewaterSCAN side-by-side):**
  - **TX (`synchrony_v1` + `post-hoc` sample-level bootstraps, ADR-016 C):** At equal abundance, `Phage` (`+0.075 / +0.087`) and `Other virus` (`+0.099 / +0.069`) exceed Bacteria across `genus`, `plant`, `week_block` ($b=2$), and `two_way` bootstraps in both campaigns (`Human-virus panel` passes all 4 in 2024: `+0.079`, `two_way` `[+0.021, +0.135]`). `Eukaryota` fails sample-level inference (`2022-23` `plant` `[−0.008, +0.078]`) and is excluded from robust claims. Source: `experiments/synchrony_boot_v1/tables/stratified_boot.csv`.
  - **WastewaterSCAN (`preregistered B3` — FAIL):** Pooled `All virus` ($n = 159$) shows **no excess borrowing over Bacteria** (`−0.0060`, `plant` CI `[−0.0257, +0.0139]`, `two_way` `[−0.0281, +0.0156]`; `Phage −0.0020`, `Other virus −0.0125`, `Human-virus panel −0.0080`). Descriptively (**not a preregistered test**), human viruses still achieve positive absolute borrowing in WWSCAN (mean $b = 0.122$, led by `Rotavirus 0.209`, `Sapovirus 0.152`, `Betacoronavirus 0.150`), comparable to Bacteria (`0.108` overall, `0.130` in tier 4). Because cohort, cadence, depth, and database shift (`1.10×`) differ simultaneously, TX viral excess over Bacteria is reported strictly as a **single-source, externally unreplicated finding**. Source: `experiments/wwscan_val_v1/tables/{gates,b3_borrowing_boot,b3_genus}.csv`.

---

## 5. Supplement Inventory & Post-Sign-Off Execution Plan

### Supplement inventory
- **Table S1 & Table S2:** Full preregistered decision ledger (ADRs 001–018, every pass / fail / withdrawn / descriptive rule) and toy-gate verification table.
- **S2 — Single-site & data diagnostics:** New Haven facts, rolling-origin design, `v1` 4-component trajectories (earlier Fig 2a), TX 28-series inventory, TX count floor (`>= 10`) & zero cells, `ridge_combo` 7 fitted weights per fold.
- **S3 — Reduced-sampling sensitivity, MDE & calibration details:** `post-hoc` prospective $\text{MDE}_{80}$ curves & `target_only` sensitivity (`sentinel_power_v1`, ADR-016a Part B), `S+D` weekly recalibration path (`path_2024.csv`), `sentinel_gcal_v1` empirical-Bayes genus calibration near miss (`0.7019` vs `<= 0.70`), and `sentinel_online_v1` point-weight staleness bound.
- **S4 — WastewaterSCAN & TX-bridge full tables:** Full 10-run bridge scatterplots/metrics, B1 tier ladder, B4 full cell flags, and full ADR-018 `all_eval` / `network_mean` / per-virus tables (explicitly explaining the `network_mean` ~50% observation overlap).
- **S5 — TX sample-level bootstrap forest & factor-1 loadings:** `synchrony_boot_v1` 4-scheme forest (`post-hoc`) and `factor_loadings_v1` (S-B4).
- **Cited by path only (not drawn):** Paper-2 probe archive (ADR-009).

### Execution plan after advisor sign-off
1. **Stop here for Mark's review** of `docs/paper1/outline.md` and `docs/paper1/figure_plan.md`.
2. Once approved, build/update `notebooks/paper1/F1..F6*.ipynb` (inline plotting code → `docs/paper1/figures/fig1..6.{png,pdf}`).
3. Rewrite `docs/paper1/paper1_manuscript_skeleton.tex` to match this blueprint.
4. Write and run `scripts/audit_manuscript_numbers.py` to extract every numeric claim from `.tex` and verify it programmatically against `experiments/**/tables/*.csv`.
