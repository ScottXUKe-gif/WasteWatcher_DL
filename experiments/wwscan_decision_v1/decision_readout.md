# wwscan_decision_v1 — ADR-018 preregistered operational viral surveillance readout

**Preregistration.** ADR-018 (`docs/decisions/018-wwscan-operational-decision-metrics.md`, commit `d703e1b`) was
committed strictly before writing or running `scripts/run_wwscan_decision.py`. *Transparency note:* ADR-018 was
drafted after WWSCAN B2 and B3 results had been observed (including descriptive absolute human-virus borrowing
`b = 0.122`), but strictly before any `C50` deployment or operational trend/exceedance metrics were computed on
WastewaterSCAN. Analysis and inline figures: `notebooks/18_wwscan_decision_metrics.ipynb`.

**Run.** `python scripts/run_wwscan_decision.py experiments/wwscan_decision_v1/config.yaml` on the frozen WastewaterSCAN
(`PRJNA1438722`) panel (`14 sites × 22 half-week slots`, `warm_end = 5`, `cal_end = 10`, `12` evaluation slots, `1,745`
panel genera, all `10` human-virus panel genera present, `84` hidden `C50` site-slots).

**Ground-truth scope (non-circular).** Reference `truth_z` is the **full-sampling metagenomic panel** standardized by
each site's calibration-window mean and shrunk SD (`n0 = 5`). These metrics evaluate **reduced-sampling operational
fidelity** (recovering full-sampling metagenomic calls under half-cadence sampling `C50`), not concordance with external
clinical cases or ddPCR assays. All confirmatory gates are evaluated strictly on `nowcast_only` (100% hidden site-slots,
zero overlap with physically observed values).

## Preregistered Gates (`tables/gates.csv`, ADR-018)

| Gate | Role | Metric (`nowcast_only`, 10 human-virus genera) | `ridge_combo` | `local_level` | Diff (`95% CI`) | Events | Status |
|---|---|---|---:|---:|---:|---|---|
| **D1** | **Primary** | Causal 3-slot trend-direction accuracy | **0.5821** | 0.5655 | **+0.0167** `[−0.0190, +0.0560]` | `n = 840` | **fail** |
| **D2** | **Secondary** | Exceedance (`z > 1.0`) ranking AUROC | **0.7783** | 0.7449 | **+0.0334** `[+0.0088, +0.0588]` | `129 / 840` pos across `14 / 14` sites | **pass** |

## Summary of findings

1. **Primary endpoint (D1) did not replicate; unsampled trend direction is near chance:**
   - **D1 (primary gate) fails:** Cross-site borrowing shifts `nowcast_only` causal 3-slot trend-direction accuracy by
     only `+1.67 pp` (`58.21%` vs `56.55%`, site-cluster 95% CI `[−1.90, +5.60] pp`; 7/10 viruses higher, 1 tied, 2
     lower). More importantly, **both methods remain close to the 50% random-chance baseline (`56.5–58.2%`)**, meaning
     that on strictly unsampled half-week slots, short-term trend direction is largely unrecoverable regardless of
     borrowing.
   - **D2 (secondary/auxiliary gate) passes with ample event power:** The 12 half-week evaluation slots contain `129`
     hidden exceedance events (`truth_z > 1.0`) spread across all `14 / 14` sites (well above the pre-specified guard
     of `>= 30` positive, `>= 30` negative, `>= 5` sites). As secondary evidence, `ridge_combo` modestly improves
     `nowcast_only` exceedance-ranking AUROC from `0.7449` to **`0.7783`** (`+0.0334 [+0.0088, +0.0588]`), improving on
     **9 of 10** human-virus genera (led by `Norovirus 0.805`, `Rotavirus 0.796`, `Sapovirus 0.785`, `Mamastrovirus
     0.778`, `Bocaparvovirus 0.774`; only `Mastadenovirus 0.743` vs `0.751` is slightly lower;
     `tables/per_virus_decision_metrics.csv`).
2. **Deployment context (`tables/deploy_summary.csv`):** Overall 1,745-genus `C50` Task B deployment MSE skill of
   `ridge_combo` vs `local_level` is **`+5.49%`** (`mse_ridge = 1.069` vs `mse_local = 1.131` on the 84 hidden cells).
3. **Shrinkage-induced raw-threshold under-alerting replicates (`tables/plant_decision_metrics.csv`):** Applying the raw
   `+1.0 SD` cutoff to MSE-shrunk `nowcast_only` point predictions yields **`3.88%`** recall (`5 / 129`; `0%` on 8 of 10
   viruses) for `ridge_combo` (and `6.20%` for `local_level`), despite `0.778` ranking AUROC. This reproduces the TX
   2024 operational limit (`19.1%` recall in `C50`) and confirms that alerting on unsampled timepoints requires
   shrinkage-adjusted thresholds or exceedance probabilities.
4. **Why `network_mean` AUROC is high for both models (`tables/network_decision_metrics.csv`, descriptive):** Under `C50`,
   the network mean averages across all observed sites, roughly half of which are physically sampled on every slot.
   Consequently, both `ridge_combo` (`AUROC 0.984`, trend `77.5%`, `n_pos = 8`) and `local_level` (`AUROC 0.990`, trend
   `80.0%`) closely track the full-sampling network mean. Paper 1 therefore leads with strictly unsampled
   `nowcast_only` fidelity and explicitly notes the partial-observation overlap in `network_mean` figures.
