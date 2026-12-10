# Paper 1 — Manuscript Blueprint, Takeaways, and Claim Provenance

> **Target venues:** *Nature Communications* / *Genome Biology* (Method + Predictability Bounds + Community Toolkit).
> **Review checkpoint (2026-12-09):** Prepared for Mark's review **before** redrawing final composite figures or
> rewriting `paper1_manuscript_skeleton.tex`. Every cited number traces to a committed CSV/readout in this repository.

---

## Executive Brief for Mark (Half-Page Summary)

- **One-sentence positioning:** Across three wastewater metagenomic cohorts (New Haven, Texas, and an independent
  11-state WastewaterSCAN validation), we show that complex temporal/deep models add negligible accuracy over simple
  baselines, introduce **`wwdl`**—a lightweight, calibrated framework & CLI for same-week cross-site borrowing, online
  uncertainty calibration (`S+D`), and multivariate sample QC (`wwdl qc`)—and establish empirical bounds on what
  replicates across networks and what does not.
- **Six main figures in six lines:**
  1. **Fig 1 (Framework & cohorts):** End-to-end `wwdl` workflow + CLI across 3 cohorts (NHV, TX, 11-state WWSCAN) and calibrate-then-deploy masks.
  2. **Fig 2 (Why this design):** Single-site forecasting yields small or null gains over `SES` across all 3 cohorts (AR/AutoARIMA/TimesFM/Chronos do not exceed simple smoothing on MSE; the closest, TimesFM 3.0, is within a few percent and the sign flips on MAE, so the simplest baseline is preferred); same-week linear borrowing (`ridge_combo`) beats single-site smoothing on every TX plant while deep `gt_impute` adds `≤ 0.15%`. Pairs with **Table 1 (Bounds)**.
  3. **Fig 3 (National replication & portability):** Side-by-side TX and WWSCAN residual headroom ladders + WWSCAN B2a (`+10.55%`, 13/14 sites) confirm **3/3 structural gates replicate**, while a 10-run TX database bridge (`1.10×` weekly shift) shows cross-database numeric values are not directly portable.
  4. **Fig 4 (Downstream 1 — Reduced sampling & `S+D` calibration; all preregistered):** TX reduced-sampling skill, `P-sentinel` vs 50 `P-random` (`26/50`), virus trajectories with `S+D` bands, `S+D` coverage recovery (`6/6`), and per-genus coverage limits (`post-hoc` MDE stays in Supplement S3; unequal `C50` 51.0% vs `P-sentinel` 57.8% budgets disclosed in text).
  5. **Fig 5 (Downstream 2 — Unsupervised sample QC, `wwdl qc`):** Exact orthogonal Mahalanobis decomposition ($\delta_\parallel^2 + \delta_\perp^2$) across TX and WWSCAN (`descriptive B4`), flagging candidate genus-specific (correlation-breaking) compositional anomalies and strong cross-site mixing; to be paired with sequencing-depth QC. Semi-synthetic detection limits in Supplement S6 (ADR-019; Q1 0/3).
  6. **Fig 6 (Downstream 3 — Operational viral fidelity & borrowing boundary):** Strictly unsampled `nowcast_only` viral fidelity (truth = full-sampling metagenomic panel, not clinical truth) pairing TX (`post-hoc`) with preregistered WWSCAN ADR-018 (**D1 primary trend FAIL**, both models `56.5–58.2%` near 50% chance; **D2 secondary AUROC PASS** `0.778 vs 0.745`, 9/10 viruses; raw `+1 SD` recall `3.88%`), next to TX (`post-hoc` bootstraps) vs WWSCAN (`B3 FAIL`) borrowing spectrum.
- **Experiment status: all experiments are frozen.** ADR-019 (semi-synthetic QC injection) is complete and goes to
  Supplement S6 (Q1 0/3; detection limits as in Fig 5 caption). The D1 noise-ceiling estimate and calibrated exceedance
  alerting are not Paper 1 experiments; both appear only as Discussion sentences.
- **Two decisions requested before drawing final figures:**
  1. **Approve the 6-figure blueprint & target venue framing** (*Nature Communications* / *Genome Biology*).
  2. **Confirm `microbe-quant` attribution** (unified `wwdl` naming in prose; explicit origin credit in Methods & Code Availability; ADR-015 equivalence $\le 10^{-12}$; `third_party/` kept read-only).

---

## Working Title & Draft Abstract

**Working title.** *Linear cross-site borrowing approaches the empirical predictability ceiling in wastewater metagenomic surveillance*

**Draft abstract (~175 words).**
Wastewater metagenomics promises broad, pathogen-agnostic epidemic surveillance, yet it remains unclear whether deep
or foundation models extract nonlinear temporal dynamics from sewage time series, how much accuracy cross-site
imputation recovers under reduced sampling, and which statistical properties generalize across independent networks.
Across three cohorts—New Haven (single-site development), Texas (21 wastewater plants across two campaigns), and a
preregistered national validation across 11 U.S. states (WastewaterSCAN, 14 sites, 426 paired-end metagenomes)—we find
that autoregressive, deep, and foundation models do not exceed simple exponential smoothing on MSE at a single site;
the closest differences are a few percent and change sign across error metrics (e.g., MAE), so we prefer the simplest
baseline, and gains over `SES` are small or statistically indistinguishable from zero on multi-plant panels. In contrast, a
seven-weight linear model borrowing same-week signal from other sites improves reconstruction on every Texas plant and
replicates nationally (`+10.55%` MSE skill across 13/14 WastewaterSCAN sites), while static low-rank Student-$t$ sample
covariance accounts for virtually all remaining joint structure (`+0.155` to `+0.253` nats/genus, with deep and
conditional factor models adding `≤ 0.15%` MSE or `≤ 0.0005` nats/genus). Building on these bounds, we deliver **`wwdl`**,
a lightweight toolkit and CLI providing calibrated cross-site reconstruction, parameter-free online conformal
recalibration (`S+D`, restoring 80%/95% coverage in 6/6 scenarios), and orthogonal Mahalanobis sample QC (`wwdl qc`)
that flags candidate genus-specific compositional anomalies and strong cross-site mixing, to be used together with
sequencing-depth QC. External testing also defines clear
operational boundaries: cross-site structure replicates nationally even as database reclassification (`1.10×` weekly
variation) prevents direct cross-pipeline numeric pooling, unsampled viral trend direction remains near chance despite
modest exceedance-ranking gains (`AUROC 0.778`), and Texas excess viral borrowing over bacteria fails to replicate
nationally.

---

## 1. Four Statistical and Surveillance Takeaways

Rather than a benchmark catalog, the manuscript is structured around **four statistical and surveillance takeaways**
(mechanistic physical/ecological hypotheses are reserved strictly for the Discussion):

1. **Single-site temporal gains over simple smoothing are small or null across three cohorts, and complex temporal
   models do not beat `SES` (Fig 2, Table 1).**
   Across New Haven (development; `v1` vs `SES +4.65%`), Texas (`+1.0%` overall, driven by short 2024 series; `+0.03%`
   in 2022–23), and national WastewaterSCAN (`+0.86%`, Holm `p = 0.15`), single-site forecasting yields at most modest
   MSE improvements over `SES` (and loses on MAE), while AR, AutoARIMA, TimesFM 3.0, and Chronos do not exceed simple
   smoothers on MSE (AutoARIMA MSE `17.9%` above `v1`; the closest, TimesFM 3.0, MSE `6.6%` above `v1` but MAE `3.3%`
   below), so the gaps are metric-dependent and the simplest adequate baseline is preferred. Possible physical mechanisms (such as short hydraulic residence times and stochastic catchment mixing) are
   discussed strictly as untested hypotheses in the Discussion.
2. **Learnable multi-site metagenomic signal separates into a linear spatial-borrowing layer and a static, heavy-tailed
   low-rank sample covariance layer (Figs 2–3, Table 1).**
   Same-week linear borrowing (`ridge_combo`) outperforms single-site smoothing on every Texas plant (`10/10`, `21/21`)
   and replicates prospectively on `13/14` national WastewaterSCAN sites (`+10.55%`), whereas deep imputation
   (`gt_impute`) adds `<= 0.15%`. Virtually all remaining joint structure across 1,154–1,745 genera resides in static
   low-rank Student-$t$ sample covariance (`+0.155` to `+0.253` nats/genus across TX and WWSCAN), while cross-site
   conditional nonlinear factors add `<= 0.0005` nats/genus (TX) and `7.9e-6` (WWSCAN). This empirical structure explains
   why a compact, interpretable framework (`wwdl`) already approaches the learnable information ceiling.
3. **Orthogonal low-rank covariance decomposition provides an unsupervised sample QC score not primarily driven by
   sequencing depth (`wwdl qc`, Fig 5).**
   Exact decomposition of each sample's residual Mahalanobis distance ($\delta_\parallel^2 + \delta_\perp^2$) separates
   coherent multi-taxon shifts from genus-specific library sparsity across both Texas and WastewaterSCAN. Sequencing
   depth is not the dominant driver of shared anomalies (TX `ρ = 0.03–0.06`; WWSCAN 95% CI `[−0.006, +0.243]` excludes
   `|ρ| >= 0.25`), whereas within-site host/Eukaryota read shifts track $\delta_\parallel^2$ and zero fraction tracks
   $\delta_\perp^2$. `wwdl qc` flags **candidate** genus-specific (correlation-breaking) compositional anomalies and
   strong cross-site mixing (`BRSV_TX1` in TX; `CA_Los_Angeles 2026-02-12` in WWSCAN, both at normal depth) and must be
   paired with sequencing-depth QC. Raw-count injection gives its semi-synthetic detection limits (Supplement S6, ADR-019): the 3 preregistered weak-shift gate cells fail (Q1 0/3; no score detects them); across strengths the low-rank $t$ covariance leads on genus-specific anomalies (PR-AUC `+0.23–0.27` over the diagonal ablation, 20/20 seeds, both cohorts), is down-weighted for host/Eukaryota increases that lie along a background factor (TX, `0/20` seeds at `m = 6, 12`), and misses failed libraries, which depth alone catches (PR-AUC `0.66–1.00`).
4. **Four empirical operating boundaries govern genomic wastewater surveillance (Figs 3c, 4, 6).**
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
   - *Taxonomic borrowing contrasts are confounded and did not generalize:* Texas's excess borrowing of phages and other
     viruses over abundance-matched bacteria (robust to `post-hoc` sample-level bootstraps in TX; Eukaryota withdrawn)
     **failed to replicate** on the national winter WastewaterSCAN cohort (`B3 fail: −0.0060`). Crucially, both TX and
     WWSCAN use **Twist viral hybrid-capture enrichment**, placing probe-enriched viruses and unenriched off-target
     bacteria on unequal measurement baselines alongside differences in geography, cadence, sequencing depth, and
     database version.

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
   - **§2.2 Why `wwdl` is designed this way: single-site ceiling and cross-site borrowing bounds
     (Fig 2, Table 1).** Three-cohort single-site evaluation (New Haven dev `+4.65%`, TX ext `+1.0%` overall / `+0.03%`
     in 2022–23, WastewaterSCAN B1 ext `+0.86%` Holm `p = 0.15`; AR, AutoARIMA, TimesFM 3.0, Chronos do not exceed simple
     smoothers on MSE; the closest gap, TimesFM 3.0, is a few percent and flips sign on MAE, so the simplest baseline is
     preferred); same-week cross-site `ridge_combo` beats single-site smoothing on `10/10` and `21/21` TX plants while
     deep `gt_impute` adds `<= 0.15%`. **Table 1 (Bounds)** synthesizes why the lightweight design approaches the
     learnable ceiling.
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
     `|ρ| >= 0.25`) covariate associations; dual-cohort candidate normal-depth compositional anomalies (`BRSV_TX1` and
     `CA_Los_Angeles 2026-02-12`) alongside low-depth dropouts; leak-free `wwdl qc` CLI workflow. Scope stated as
     candidate genus-specific (correlation-breaking) anomalies and strong cross-site mixing, used with depth QC, citing
     semi-synthetic detection limits (Supplement S6, ADR-019): the 3 preregistered weak-shift gate cells fail (Q1 0/3; no score detects them); across strengths the low-rank $t$ covariance leads on genus-specific anomalies (PR-AUC `+0.23–0.27` over the diagonal ablation, 20/20 seeds, both cohorts), is down-weighted for host/Eukaryota increases that lie along a background factor (TX, `0/20` seeds at `m = 6, 12`), and misses failed libraries, which depth alone catches (PR-AUC `0.66–1.00`).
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
   - Synthesis of the four statistical/surveillance takeaways, plus clearly labeled **untested mechanistic hypotheses**
     for why single-site predictability is limited (short municipal hydraulic residence time, rainfall/inflow dilution,
     and stochastic catchment mixing compared with slower-turnover ecological systems) and why viral hybrid-capture
     enrichment places enriched viruses and unenriched background bacteria on unequal baselines.
   - Explicit limitations: non-clinical reference truth (clinical/ddPCR linkage deferred to follow-up/revision), lack of
     ground-truth lab-failure labels for QC flags (semi-synthetic detection limits only, Supplement S6: Q1 0/3; weak
     whole-sample shifts undetectable; host-DNA increases down-weighted; depth QC still required), 10.5-week
     winter national window with 9 single-site states, pooled-only calibration, 2024 point-weight staleness (`2.1–5.4%`),
     and unharmonized taxonomic databases.
   - Not tested in Paper 1 (one sentence each): (i) whether the near-chance unsampled trend accuracy (`56.5–58.2%`) sits
     at a measurement-noise ceiling (e.g., read-resampling reproducibility of half-weekly trends); (ii) calibrated
     exceedance probabilities from the `S+D` predictive distribution as a remedy for shrinkage under-alerting
     (`3.88%` raw-threshold recall), which needs a cohort not used to identify the problem.
   - Why a count-layer model is kept outside `ridge_combo` (TX reporting floor `>= 10`, high median panel counts ~170,
     `<= 1%` single-site temporal gain).
4. **Methods & Code Availability**
   - Unified `wwdl` formulation (CLR, LOO normalization, shrunk-variance standardization, `ridge_combo`, shrunk low-rank
     Student-$t$ covariance, calibrate-then-deploy, `S+D` conformal calibration, orthogonal QC, `wwdl` CLI).
   - **Single-site module attribution:** Explicitly credits `microbe-quant` as the origin of the single-site baseline
     formulation and frozen external benchmarks (`AutoARIMA`, `TimesFM 3.0`), archived verbatim in
     `experiments/mq_reference/tables/` and vendored read-only in `third_party/microbe_quant/`, and documents exact
     numerical equivalence ($\max |\Delta| \le 10^{-12}$, ADR-015) of native `wwdl.single_site`.
   - Preregistration discipline (ADRs 001–019, toy checks, no-leakage tests; main text stays de-ADR'd while Supplement
     Table S1 provides the complete pass/fail/withdrawn ledger).

---

## 3. Main Tables (Embedded Full Drafts) & Main Figures (Embedded Previews)

### Table 1 — Predictability and structure bounds across cohorts

| Information / Modeling Layer | Quantitative Bound or Gain | Scope & Interpretation | Committed Source |
|---|---:|---|---|
| **Single-site temporal ceiling (New Haven, dev)** | `v1` vs `SES`: **+4.65%** MSE (`TimesFM 3.0 +6.57%`, `AutoARIMA +17.90%`, `PLN +0.87%`) | Development set (25 targets); `v1` loses to `TimesFM 3.0` on MAE (`−3.3%`) | `experiments/mq_reference/tables/new_haven/paired_vs_v1.csv` |
| **Single-site temporal ceiling (Texas, ext.)** | `v1` vs `SES`: **+1.0%** `[+0.1, +1.8]` (`+0.03%` in 2022–23); `v1` vs `PLN`: `−0.7% [−1.7, +0.6]` | 28 series, 247 targets; `v1` loses to `SES`/`PLN` on MAE (`−1.0%`/`−1.1%`); `baseline_v2` AR & Chronos-2 ≤ 0 | `experiments/mq_reference/tables/texas/v1_vs_comparators.csv`, `experiments/baseline_v2/tables/decision.csv` |
| **Single-site temporal ceiling (WWSCAN B1, ext.)** | `v1` vs `SES`: **+0.86%** `[−0.66, +2.33]` (Holm `p = 0.15`); `PLN` vs `SES`: `−1.82% [−5.07, +1.30]` | 14 national sites; single-site forecasting saturates near `SES` across all 3 cohorts | `experiments/wwscan_val_v1/tables/b1_single_site_comparisons.csv` |
| **Same-week linear cross-site borrowing (`ridge_combo`)** | TX Task B: **+16.8% / +13.6%** (10/10, 21/21 plants); WWSCAN B2a: **+10.55%** `[+7.09, +14.0]` (13/14 sites) | Primary learnable signal; replicates prospectively across 11 U.S. states | `experiments/impute_v1a/real/tables/gates.csv`, `experiments/wwscan_val_v1/tables/gates.csv` |
| **Deep nonlinear imputation (`gt_impute` over `ridge_combo`)** | **≤ 0.15%** MSE gain | Negligible gain over 7-weight linear borrowing | `experiments/impute_v1a/real/tables/gates.csv` |
| **Static low-rank Student-$t$ residual covariance (`t_lr`)** | TX Task B: **+0.155 / +0.244** nats/genus (≈ 179 / 361 nats/slot); WWSCAN B2b: **+0.2533** nats/genus (≈ 442 nats/slot) | Nearly all joint multi-taxon structure is static, low-rank, and heavy-tailed | `experiments/headroom_v3/tables/ladder.csv`, `experiments/wwscan_val_v1/tables/b2_headroom_ladder.csv` |
| **Cross-site conditional nonlinear factors (over `t_lr`)** | TX: **≤ 0.0005** nats/genus (≤ 0.6–0.7 nats/slot); WWSCAN B2c: **+0.000008** nats/genus | Remaining cross-site nonlinear/conditional headroom is effectively zero | `experiments/headroom_v3/tables/ladder.csv`, `experiments/wwscan_val_v1/tables/gates.csv` |
| **Point-model weight staleness (oracle refit of 7 weights)** | TX 2022–23: **≤ 1.3%**; TX 2024: **2.1–5.4%** CLR MSE (6–8% in second half) | Upper bound on gains from online re-fitting of point weights | `experiments/sentinel_online_v1/real/step0_readout.md` |
| **Genus-level uncertainty recalibration (oracle $\tau$)** | Toy $\Delta$ ratio **0.53** (EB `Sg+D` missed gate: `0.7019` vs `≤ 0.70`) | Pooled `S+D` fixes global drift; per-genus calibration remains open | `experiments/sentinel_gcal_v1/toy/tables/diag_oracle_floor.csv` |

---

### Table 2 — Cross-cohort single-site, structural replication, and portability summary

| Cohort / Validation Step | Design & Size | Key Metric | Observed Value (95% CI) | Status / Scope | Committed Source |
|---|---|---|---:|---|---|
| **New Haven** (dev) | 1 site, 42 samples, 25 targets | `v1` vs `SES` / `TimesFM 3.0` MSE | **+4.65%** / **+6.57%** | Development benchmark (`mq_reference`; ADR-015 parity $\le 10^{-12}$) | `experiments/mq_reference/tables/new_haven/paired_vs_v1.csv` |
| **Texas** (primary) | 21 plants (10 in 22–23; 21 in 24), 1,154 / 1,478 genera | `ridge_combo` Task B skill; `t_lr` NLL gain; cond. gain | **+16.8% / +13.6%**; **+0.155 / +0.244**; **≤ 0.0005** | Primary multi-site cohort (`10/10`, `21/21` plants) | `experiments/impute_v1a/real/tables/gates.csv`, `experiments/headroom_v3/tables/ladder.csv` |
| **WWSCAN B1** (ext. single-site) | 14 sites (11 states), 27–33 raw dates/site | `v1` vs `SES` / `Proj. AR` MSE | **+0.86%** `[−0.66, +2.33]` / **+3.86%** `[+2.87, +5.03]` | External single-site saturation (Holm `p = 0.15` vs `SES`) | `experiments/wwscan_val_v1/tables/b1_single_site_comparisons.csv` |
| **WWSCAN B2a** (ext. borrowing) | 14 sites × 22 half-week slots, 1,745 genera | `ridge_combo` vs `local_level` Task B skill | **+10.55%** `[+7.09, +14.0]` (**13/14 sites**) | **Preregistered PASS** (ADR-017a) | `experiments/wwscan_val_v1/tables/gates.csv` |
| **WWSCAN B2b** (ext. residual) | 14 sites × 22 slots, 1,745 genera | `t_lr` NLL gain over `indep` | **+0.2533** nats/genus (`≈ 442` nats/slot) | **Preregistered PASS** (ADR-017a) | `experiments/wwscan_val_v1/tables/gates.csv` |
| **WWSCAN B2c** (ext. headroom) | 14 sites × 22 slots, 1,745 genera | Best conditional factor gain over `t_lr` | **+0.000008** nats/genus | **Preregistered PASS** (ADR-017a) | `experiments/wwscan_val_v1/tables/gates.csv` |
| **WWSCAN B3** (ext. virus excess) | 159 viral genera vs Bacteria (quintile-matched) | Pooled `All virus` $\Delta$ borrowing (`plant` CI) | **−0.0060** `[−0.0257, +0.0139]` | **Preregistered FAIL** (TX viral excess unreplicated) | `experiments/wwscan_val_v1/tables/gates.csv` |
| **TX 10-run Bridge** (portability) | 10 TX runs reprocessed via `k2_standard_20240904` | Genus recall / union $\rho$ / shared $\rho$ / Aitchison shift ratio | **78.2%** / **0.511** / **0.822** / **1.10** (`6/10 > 1.0`) | **Did not meet `< 1.0` benchmark** → structural replication only, not numeric portability | `experiments/wwscan_val_v1/tx_bridge/tables/bridge_summary.csv` |

---

### Table 3 — Operational deployment, uncertainty calibration, and viral surveillance fidelity

| Downstream Task | Cohort & Scenario | Metric & View | Observed Value (95% CI) | Status / Key Boundary | Committed Source |
|---|---|---|---:|---|---|
| **Reduced-sampling borrowing** | TX `sentinel_v1` (6 scenarios, Task B) | `ridge_combo` skill vs `local_level` | **+6.9% to +9.5%** (4/6 pass); 2024 `C50` `+4.7%` `[−0.9, +9.9]` | Passes 4/6; `P-sentinel / P-random = 0.977` (`26/50`) | `experiments/sentinel_v1/real/tables/gates.csv` |
| **Cadence vs site dropping** | TX 2024 `C50` vs `P-sentinel` | MSE ratio: `full_window` vs `target_only` | **0.772** `[0.534, 1.345]` vs **0.875** `[0.644, 1.187]` | `post-hoc`: unequal hidden budgets (`51.0%` vs `57.8%`) account for ~half of log gap; inconclusive | `experiments/sentinel_power_v1/tables/target_only_comparison.csv` |
| **Online calibration (`S+D`)** | TX `sentinel_calib_v1` (6 scenarios) | 95% / 80% pooled coverage (`frozen` → `S+D`) | `0.889–0.925` → **0.926–0.939** / **0.772–0.790** | **Preregistered PASS 6/6**; limit: `42–52%` of genera outside `[0.92, 0.98]` | `experiments/sentinel_calib_v1/real/tables/gates.csv` |
| **Operational viral fidelity (TX)** | TX `C50` (`nowcast_only`, 10 human viruses) | Trend acc. / exceedance AUROC / raw `+1 SD` recall | **61.7–66.0%** / **0.760–0.836** / **19.1%** (2024) | `post-hoc` exploratory; beats `local_level` in `12/12` cells; raw threshold under-alerts | `experiments/decision_metrics_v1/tables/plant_decision_metrics.csv` |
| **Operational viral fidelity (WWSCAN D1)** | WWSCAN `C50` (`nowcast_only`, `n = 840`) | Causal 3-slot trend acc. (`ridge_combo` vs `local_level`) | **58.21%** vs `56.55%` (**+1.67 pp** `[−1.90, +5.60]`) | **Preregistered PRIMARY FAIL** (ADR-018); both models near 50% random chance | `experiments/wwscan_decision_v1/tables/gates.csv` |
| **Operational viral fidelity (WWSCAN D2)** | WWSCAN `C50` (`nowcast_only`, `129` pos / `14` sites) | Exceedance (`z > 1.0`) AUROC / raw `+1 SD` recall | **0.7783** vs `0.7449` (**+0.0334** `[+0.0088, +0.0588]`) / **3.88%** | **Preregistered SECONDARY PASS** (`9/10` viruses improved); shrinkage under-alerting replicates | `experiments/wwscan_decision_v1/tables/gates.csv`, `plant_decision_metrics.csv` |

---

### Embedded Main-Figure Previews (6 Figures — Existing Panels + Notebook Previews)

> *Note for advisor review:* Images below embed the existing committed panels in `docs/paper1/figures/` alongside
> rendered previews extracted from executed `notebooks/17_wwscan_external_validation.ipynb` and
> `notebooks/18_wwscan_decision_metrics.ipynb`. After sign-off on this outline, each figure will be assembled into a
> single unified multi-panel canvas (`fig1..fig6.{png,pdf}`) per [figure_plan.md](figure_plan.md).

#### Fig 1 — The `wwdl` framework, three cohorts, and calibrate-then-deploy design
*Planned final canvas:* update schematic (`1e`) to unified `wwdl` + CLI and add the WastewaterSCAN 11-state 14-site grid alongside New Haven (`1a`) and TX (`1b`), keeping calibrate-then-deploy (`1c`) and deployment masks (`1d`).

| Framework schematic (to update to `wwdl` + CLI) | Calibrate-then-deploy timeline & visibility masks |
|---|---|
| ![Fig 1 schematic preview](figures/fig1e_modules.png) | ![Fig 1c timeline](figures/fig1c_calibrate_deploy.png) |
| ![Fig 1a New Haven](figures/fig1a_new_haven.png) | ![Fig 1b TX panels](figures/fig1b_tx_panels.png) |

![Fig 1d deployment scenario masks](figures/fig1d_scenario_masks.png)

---

#### Fig 2 — Why `wwdl` is designed this way: three-cohort single-site saturation and cross-site borrowing
*Planned final canvas (4 panels):* add WastewaterSCAN B1 bars into panel `a` (NHV/TX read exclusively from `mq_reference/tables/`, ADR-015 parity $\le 10^{-12}$), pair with abundance-tier ladder (`b`), TX `baseline_v2` AR/Chronos failure (`c`), and TX per-plant cross-site `local_level → ridge_combo → gt_impute` (`d`).

| Single-site saturation (NHV + TX; + WWSCAN B1 to add) | Abundance-tier ladder |
|---|---|
| ![Fig 2a single-site comparators](figures/fig2bc_v1_vs_comparators.png) | ![Fig 2b tier ladder](figures/fig2d_tier_ladder.png) |
| **TX `baseline_v2` AR & Chronos failure** | **TX cross-site `ridge_combo` & `gt_impute` bound** |
| ![Fig 2c baseline_v2 negative control](../../experiments/baseline_v2/figures/01_skill_ci_h1.png) | ![Fig 2d per-plant cross-site borrowing](figures/fig3a_per_plant.png) |

---

#### Fig 3 — National structural replication on WastewaterSCAN and cross-database portability limits
*Planned final canvas (3 panels):* merge TX and WastewaterSCAN residual headroom ladders side-by-side (`a`), pair with WWSCAN B2a per-site skill (`b`) and the 10-run TX pipeline bridge (`c`, median Aitchison shift ratio `1.10`).

| TX residual headroom ladder | WWSCAN preregistered B2a (13/14 sites) & B2b/B2c ladder |
|---|---|
| ![Fig 3a TX headroom ladder](figures/fig3b_headroom_ladder.png) | ![Fig 3ab WWSCAN B2 external replication](../../experiments/wwscan_val_v1/figures/b2_external_replication.png) |

![Fig 3c TX 10-run pipeline bridge portability limit](../../experiments/wwscan_val_v1/figures/tx_bridge_summary.png)

---

#### Fig 4 — Downstream 1: Reduced-sampling design and `S+D` online calibration (all 4 panels preregistered)
*Planned final canvas (4 panels):* TX `sentinel_v1` skill + narrow preregistered `P-sentinel` vs 50 `P-random` strip (`a`), `HOU B9` 4-virus trajectories with `S+D` bands (`b`), `S+D` coverage recovery (`c`), and per-genus/virus coverage limit (`d`). Unequal budgets (`51.0%` vs `57.8%`) are stated in main text; `post-hoc` MDE curves stay in Supplement S3.

| Skill across 6 scenarios | Preregistered `P-sentinel` vs 50 `P-random` draws |
|---|---|
| ![Fig 4a skill by scenario](figures/fig4a_skill_by_scenario.png) | ![Fig 4a strip sentinel vs random](figures/fig4b_sentinel_vs_random.png) |
| **`S+D` online calibration recovery (6/6)** | **Per-genus & virus 95% coverage limit** |
| ![Fig 4c S+D coverage recovery](figures/fig5a_coverage.png) | ![Fig 4d per-genus coverage limit](figures/fig5c_genus_coverage.png) |

![Fig 4b representative virus trajectories with S+D bands](figures/fig4c_virus_trajectories.png)

---

#### Fig 5 — Downstream 2: Unsupervised sample quality control (`wwdl qc`)
*Planned final canvas (2 panels):* combined TX + WWSCAN (`descriptive B4`, CI excluding $|\rho| \ge 0.25$) covariate association forest (`a`) and dual-cohort flagged profiles including normal-depth outliers in TX (`BRSV_TX1`) and WWSCAN (`CA_Los_Angeles 2026-02-12`) (`b`). Caption scope: candidate genus-specific (correlation-breaking) anomalies and strong cross-site mixing, paired with depth QC; semi-synthetic detection limits in Supplement S6 (ADR-019, Q1 0/3).

| TX orthogonal QC covariate forest | TX flagged profiles (normal-depth & dropout) |
|---|---|
| ![Fig 5a TX QC associations](figures/fig6a_qc_assoc.png) | ![Fig 5b TX QC cases](figures/fig6b_qc_cases.png) |

![Fig 5ab WWSCAN descriptive B4 QC associations and normal-depth outliers](../../experiments/wwscan_val_v1/figures/b4_qc_descriptive.png)

---

#### Fig 6 — Downstream 3: Operational viral surveillance fidelity and the cross-cohort borrowing boundary
*Planned final canvas (3 panels):* Left (`a–b`) shows strictly hidden `nowcast_only` viral fidelity (truth = full-sampling metagenomic panel, not clinical truth) with **primary D1 fail (`56.5–58.2%`, near 50% chance)** as headline, **secondary D2 AUROC pass (`+0.033`, 9/10 viruses)** as auxiliary evidence, and replicated raw `+1.0 SD` shrinkage recall limit (`3.88%`). Right (`c`) plots TX (`post-hoc` sample-level bootstraps; Eukaryota dropped) directly next to **WWSCAN `preregistered B3 FAIL`** (`−0.0060`), noting WWSCAN positive human-virus borrowing (`0.122`) strictly as **`descriptive`**.

| Strictly unsampled `nowcast_only` fidelity (TX `post-hoc` + WWSCAN ADR-018) | Replicated raw-threshold recall limit & `network_mean` overlap diagnostic |
|---|---|
| ![Fig 6ab ADR-018 nowcast fidelity](../../experiments/wwscan_decision_v1/figures/adr018_nowcast_fidelity.png) | ![Fig 6b recall and overlap](../../experiments/wwscan_decision_v1/figures/adr018_recall_and_overlap.png) |
| **TX borrowing spectrum (to pair side-by-side with WWSCAN B3 FAIL)** | **TX `post-hoc` sample-level bootstrap forest (ADR-016 C; Eukaryota dropped)** |
| ![Fig 6c TX borrowing spectrum](figures/fig6c_borrowing_spectrum.png) | ![Fig 6c TX sample bootstrap forest](../../experiments/synchrony_boot_v1/figures/borrowing_boot_forest.png) |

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
- **Semi-synthetic detection limits (ADR-019, Supplement S6):** Raw-count injection into TX 2024 (367 cells) and WWSCAN (261 cells), 20 seeds, every cell redrawn with the 10-read floor. Q1 **fails 0/3** (T1 `α = 0.10` both cohorts, T2 `m = 3` TX): all scores PR-AUC `0.05–0.08` vs base rate `0.05`. T3 (5% of genera zeroed / ×m): `wwdl qc` `0.72–0.76` (TX) / `0.69–0.77` (WWSCAN), `+0.23–0.27` over `ridge_diag`, 20/20 seeds. T1 mixing: WWSCAN `0.17` (α = 0.25) and `0.38` (α = 0.5) vs `ridge_diag` `0.12` / `0.28`; TX `≤ 0.14` at every α. T2 Eukaryota ×m (TX): `wwdl qc` below `ridge_diag` at `m = 6, 12` (0/20 seeds). T4 thinning: `wwdl qc` `0.06–0.29` vs `depth_only` `0.66–1.00`. Source: `experiments/qc_injection_v1/tables/{gates,curves}.csv`.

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
  - **WastewaterSCAN (`preregistered B3` — FAIL):** Pooled `All virus` ($n = 159$) shows **no excess borrowing over Bacteria** (`−0.0060`, `plant` CI `[−0.0257, +0.0139]`, `two_way` `[−0.0281, +0.0156]`; `Phage −0.0020`, `Other virus −0.0125`, `Human-virus panel −0.0080`). Descriptively (**not a preregistered test**), human viruses still achieve positive absolute borrowing in WWSCAN (mean $b = 0.122$, led by `Rotavirus 0.209`, `Sapovirus 0.152`, `Betacoronavirus 0.150`), comparable to Bacteria (`0.108` overall, `0.130` in tier 4). Because **Twist viral hybrid-capture enrichment** places probe-enriched viruses and unenriched off-target bacteria on unequal baselines, and cohort, cadence, sequencing depth, and database shift (`1.10×`) all differ simultaneously between TX and WWSCAN, TX viral excess over Bacteria is reported strictly as a **single-source, externally unreplicated finding**. Source: `experiments/wwscan_val_v1/tables/{gates,b3_borrowing_boot,b3_genus}.csv`.

---

## 5. Supplement Inventory & Post-Sign-Off Execution Plan

### Supplement inventory
- **Table S1 & Table S2:** Full preregistered decision ledger (ADRs 001–019, every pass / fail / withdrawn / descriptive rule) and toy-gate verification table.
- **S2 — Single-site & data diagnostics:** New Haven facts, rolling-origin design, `v1` 4-component trajectories (earlier Fig 2a), TX 28-series inventory, TX count floor (`>= 10`) & zero cells, `ridge_combo` 7 fitted weights per fold.
- **S3 — Reduced-sampling sensitivity, MDE & calibration details:** `post-hoc` prospective $\text{MDE}_{80}$ curves & `target_only` sensitivity (`sentinel_power_v1`, ADR-016a Part B), `S+D` weekly recalibration path (`path_2024.csv`), `sentinel_gcal_v1` empirical-Bayes genus calibration near miss (`0.7019` vs `<= 0.70`), and `sentinel_online_v1` point-weight staleness bound.
- **S4 — WastewaterSCAN & TX-bridge full tables:** Full 10-run bridge scatterplots/metrics, B1 tier ladder, B4 full cell flags, and full ADR-018 `all_eval` / `network_mean` / per-virus tables (explicitly explaining the `network_mean` ~50% observation overlap).
- **S5 — TX sample-level bootstrap forest & factor-1 loadings:** `synchrony_boot_v1` 4-scheme forest (`post-hoc`) and `factor_loadings_v1` (S-B4).
- **S6 — Semi-synthetic QC detection limits (`qc_injection_v1`, ADR-019, notebook 19):** Q1 gate cells (0/3 pass), T1–T4 detection-limit curves for `wwdl qc` vs `ridge_diag` and 3 naive scores, Q2 sanity check, default-threshold precision/recall, and consistency with the committed QC pipelines.
- **Cited by path only (not drawn):** Paper-2 probe archive (ADR-009).

### Execution plan after advisor sign-off
1. **Stop here for Mark's review** of `docs/paper1/outline.md` and `docs/paper1/figure_plan.md`.
2. Once approved, build/update `notebooks/paper1/F1..F6*.ipynb` (inline plotting code → `docs/paper1/figures/fig1..6.{png,pdf}`).
3. Rewrite `docs/paper1/paper1_manuscript_skeleton.tex` to match this blueprint.
4. Write and run `scripts/audit_manuscript_numbers.py` to extract every numeric claim from `.tex` and verify it programmatically against `experiments/**/tables/*.csv`.
