# ADR-018: Preregistered operational viral surveillance fidelity on WastewaterSCAN (`PRJNA1438722`)

- **Date:** 2026-12-07
- **Status:** Accepted (preregistered prior to computing any reduced-sampling viral decision metrics on WastewaterSCAN)
- **Depends on:** ADR-007 / 007a (`sentinel_v1` calibrate-then-deploy), ADR-016 / 016a (`decision_metrics_v1`, post-hoc TX baseline), ADR-017 / 017a (`wwscan_val_v1` frozen 14-site × 22-slot panel)

## 1. Context and scope

On Texas, `decision_metrics_v1` (ADR-016a Part A) was downgraded to a **post-hoc descriptive** analysis because the operational metrics were defined after `sentinel_v1` trajectories were already observed. Those metrics have **never** been computed on WastewaterSCAN (`PRJNA1438722`).

This ADR preregisters an exact, zero-tuning replication of the operational reduced-sampling viral surveillance evaluation on the frozen WastewaterSCAN panel (`14 sites × 22 half-week slots`, `2026-01-08` to `2026-03-23`, `1,745` panel genera from ADR-017) **before** running the deployment or inspecting any viral trajectories, trend accuracies, or surge counts.

### Explicit ground-truth definition (non-circular framing)

The reference truth `truth_z` is the **full-sampling metagenomic panel** (CLR abundance standardized per `(site, genus)` using the calibration-window mean and shrunk SD from `wwdl.sentinel_run.normalise`, with `n0 = 5`).

- This experiment therefore measures **reduced-sampling operational fidelity**: how accurately a half-budget (`C50`) metagenomic surveillance network reproduces the trend-direction and exceedance calls of a full-sampling metagenomic network.
- It does **not** measure concordance with external clinical case counts or ddPCR assays; any clinical validation is deferred to future work / revision.
- Because `network_mean` under `C50` averages across all observed sites—roughly half of which are physically sampled on any given slot—a high `network_mean` AUROC reflects partial-network overlap rather than pure prediction. Therefore, **all confirmatory gates below are evaluated strictly on `nowcast_only` (100% hidden, unsampled site-slots with zero overlap with observed values)**.

## 2. Frozen protocol (zero tuning on WastewaterSCAN)

All hyperparameters and definitions are locked identically to TX `sentinel_v1` / `decision_metrics_v1`:

1. **Panel:** Frozen `build_wwscan_panel` output (`14 sites × 22 half-week slots`, `min_train = 10`, `min_prevalence = 0.5`).
2. **Split:** Calibration slots `0..9` (`cal_end = 10`); evaluation slots `10..21` (`12` half-week evaluation slots, matching TX 2024's `cal_end = 10`, `12` eval weeks). Warm-up split `warm_end = 5`, with deterministic occupancy-only fallback `warm_end = min{w >= 5 : min_p obs[p, :w].sum() >= 3}` strictly `< cal_end` (determined solely from `obs`, without inspecting any abundances) if any site has `< 3` observed slots in `0..4`.
3. **Scenario:** `C50` staggered alternating half-cadence sampling (`wwdl.sentinel_masks.cadence_groups(plants, states, 2)`), Task `B` (causal nowcast: past up to `t-1` at the target site, plus same-slot `t` at the physically sampled sites). Only `C50` is gated here because 9 of 11 states in WastewaterSCAN have a single site, making multi-plant-city `P-sentinel` undefined on most states.
4. **Models:** `ridge_combo` fit strictly inside the calibration replay `[warm_end, cal_end)` and frozen for deployment on `[cal_end, W)`, compared against single-site `local_level` (with `carry` reported descriptively).
5. **Target taxa:** Exact intersection of the 10 human-virus panel genera (`Mastadenovirus`, `Rotavirus`, `Enterovirus`, `Norovirus`, `Bocaparvovirus`, `Alphapolyomavirus`, `Betapolyomavirus`, `Mamastrovirus`, `Betacoronavirus`, `Sapovirus`) with the 1,745 panel genera.
6. **Operational metrics (`wwdl.decision_metrics`):**
   - **Causal trend direction:** `z[t] > mean(z[t-3:t])` (`trend_window = 3` slots), evaluated on `nowcast_only` hidden site-slots.
   - **Causal exceedance ("surge") event:** `truth_z > 1.0` (`plant_surge_z = 1.0` SD above calibration baseline), evaluated on `nowcast_only` hidden site-slots.
   - **Uncertainty:** Site-cluster bootstrap (`B = 2000`, `seed = 20261207`, resampling the `14` sites with replacement), identical to `decision_metrics.plant_cluster_ci`.

## 3. Preregistered gates and insufficient-event rule

Because the 12 evaluation half-week slots span only ~6 winter weeks, extreme `> +1.0 SD` exceedances may be sparse. We therefore designate **trend-direction fidelity** as the single primary gate (well-defined on every hidden cell) and guard the secondary exceedance-AUROC gate with an explicit pre-specified minimum-event check:

| Gate | Role | Metric (`nowcast_only`, 10 human-virus genera) | Pass rule | Insufficient-event guard |
|---|---|---|---|---|
| **D1** | **Primary** | Trend-direction accuracy: `ridge_combo − local_level` | Point gain `> 0` AND site-cluster 95% CI lower bound `> 0` | Requires `>= 100` valid hidden `(site, slot, virus)` trend evaluations (else `underpowered`) |
| **D2** | **Secondary** | Exceedance (`z > 1.0`) ranking AUROC: `ridge_combo − local_level` | Point gain `> 0` AND site-cluster 95% CI lower bound `> 0` | If `n_surge_pos < 30` OR `n_surge_neg < 30` OR positive events occur in `< 5` of 14 sites, declare **`underpowered / descriptive_only`** (neither pass nor fail) |

## 4. Secondary descriptive diagnostics (not gated)

Reported alongside D1/D2 without pass/fail gates:
- `C50` overall panel MSE skill of `ridge_combo` vs `local_level` on the 1,745 genera (context for deployment behavior);
- `all_eval` plant-slot view and `network_mean` (`z > 0.5`) operational fidelity (explicitly labeled as reduced-budget vs full-budget network fidelity where ~half the sites are physically observed per slot);
- Raw `+1.0 SD` threshold recall / sensitivity / specificity / F1 on `nowcast_only` (to check descriptively whether shrinkage-induced under-alerting observed in TX 2024 also appears on WastewaterSCAN);
- Per-virus `nowcast_only` breakdown across the 10 human-virus genera.

## 5. Interpretation rules

1. If **D1 passes**, Paper 1 may report that cross-site borrowing's operational viral trend-tracking gain on unsampled timepoints—first explored post-hoc in Texas—replicates prospectively on WastewaterSCAN.
2. If **D1 fails**, it must be reported honestly as a failed external replication alongside B3.
3. If **D2 is `underpowered / descriptive_only`**, Paper 1 must report the observed event count and AUROC descriptively without claiming replication or failure of surge ranking.
4. All claims remain bounded to **metagenomic reduced-sampling operational fidelity** on a 10.5-week winter window; no clinical-case forecasting or cross-database numeric portability is claimed.
