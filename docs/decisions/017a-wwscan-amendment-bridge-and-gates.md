# ADR-017a: Amendment to ADR-017 — TX pipeline bridge, single primary B3 test, descriptive B4, and B2 scope

Status: **accepted** 2026-12-07 by the project lead, **committed before any ADR-017 benchmark is executed or viewed**.
No thresholds in ADR-017 are changed; this amendment fixes one pipeline confounder check, removes multiplicity in B3,
reclassifies B4 as descriptive, and pins down the exact B2 estimator and interpretive scope.

## 1. Pipeline-bridging check (`experiments/wwscan_val_v1/tx_bridge/`)

**Confounder.** Texas counts (`data/raw/tx_bracken_genus_data.csv`) come from Tisza et al.'s original Kraken2/Bracken
build, whereas WastewaterSCAN (`PRJNA1438722`) is classified with `Kraken2 2.1.3`, `/gpfs/gibbs/data/db/kraken2/k2_standard_20240904`,
and `Bracken v3.0 (-r 150 -l G -t 10)`. Without a direct check, any difference between TX and WWSCAN mixes cohort
biology with taxonomic-database version.

**Frozen bridge set (`data/external/wastewaterscan/tx_bridge_10.tsv`).** Ten TX runs selected deterministically from
`data/processed/tx_samples.csv` before any download: 5 distinct plants from `2022-23` and 5 distinct plants from `2024`
(the median-depth run of each selected plant). Each run is processed through the exact same `data/bin/process_wwscan_batch.sh`
worker used for WastewaterSCAN.

**Pre-specified bridge diagnostics (`experiments/wwscan_val_v1/tx_bridge/tables/bridge_metrics.csv`, descriptive):**
1. **Genus overlap:** fraction of TX panel genera (and fraction of the 10 ADR-007 human-virus genera) recovered in the
   reprocessed profiles.
2. **Within-sample concordance:** per-sample Spearman $\rho$ and Pearson $r$ between original and reprocessed CLR
   vectors over shared TX panel genera (using identical adaptive pseudocount `0.5 * min(c > 0)`).
3. **Aitchison shift ratio:** within-sample Aitchison distance $d_A(\text{orig}, \text{reproc})$ divided by each
   plant's median between-week Aitchison distance in the original TX panel (assesses whether pipeline shift is smaller
   than routine week-to-week variation).

## 2. Benchmark B3 — single primary test (removes two-shot multiplicity)

ADR-017 originally stated Gate B3 as *"Phage and/or Other virus"*, which created two unadjusted opportunities to pass.
This amendment replaces it with **one single primary test**:

- **Primary Gate B3:** Pooled **`All virus`** (all panel genera with `domain == "Viruses"`, i.e. the exact union
  `Phage ∪ Other virus ∪ Human-virus panel`) abundance-quintile stratified borrowing-gain advantage over Bacteria:
  $\Delta_{\text{All virus}} > 0$ with **`plant`-cluster bootstrap 95% CI lower bound $> 0$** ($B = 2{,}000$).
- **Secondary descriptive rows (not gated):** `Phage`, `Other virus`, `Human-virus panel`, `Eukaryota`, and `Archaea`
  reported under all four bootstrap schemes (`genus`, `plant`, `slot_block`, `two_way`).

## 3. Benchmark B4 — reclassified as descriptive (not gated)

As in ADR-012 A on Texas, orthogonal Mahalanobis sample QC on WastewaterSCAN is **descriptive / diagnostic rather than
a pass/fail gate**. `experiments/wwscan_val_v1/tables/b4_qc_assoc.csv` and `b4_qc_cells.csv` report:
- Spearman $\rho$ (with plant-cluster 95% CIs) between $(\delta_\parallel^2, \delta_\perp^2)$ and within-site centered
  `|log10 depth|`, `zero_frac`, `|virus_share|`, and `|Eukaryota_share|`;
- all flagged site-slots exceeding the 99th-percentile covariance-matched $F(G, \nu)$ threshold and whether normal-depth
  multivariate anomalies appear alongside low-depth dropouts.

## 4. Benchmark B2 — exact CI definition and pre-specified interpretive scope

**Estimator and CI definition (unchanged thresholds):**
- For each site $p \in \{1, \dots, 14\}$, let $m_{p,\text{ridge}}$ and $m_{p,\text{ll}}$ be the mean fold-$z$-scale
  Task B squared error across all held-out cells of site $p$ across the 5 folds.
- Network skill is $S = 1 - \frac{\sum_{p=1}^{14} m_{p,\text{ridge}}}{\sum_{p=1}^{14} m_{p,\text{ll}}}$; its 95% CI is
  obtained by **plant-cluster bootstrap** ($B = 2{,}000$ draws resampling the 14 sites with replacement).
- Per-site skill $s_p = 1 - m_{p,\text{ridge}} / m_{p,\text{ll}}$ is a site-level point ratio (no individual per-site
  CI is gated); Gate B2a requires $S > 0.03$, plant-cluster 95% CI lower bound $> 0$, and $s_p > 0$ on $\ge 11/14$ sites.
- Gate B2b requires fold-mean `t_lr` NLL gain vs `indep` $> +0.05$ nats/genus; Gate B2c requires the best conditional
  factor model (`t_lr_cmean` or `t_lr_cscale`) to add $< 0.01$ nats/genus over `t_lr`.

**Pre-specified interpretive scope (fixed before viewing results):**
- **What passing B2 supports:** same-slot linear cross-site borrowing (`ridge_combo`) and static heavy-tailed low-rank
  residual structure (`t_lr`, negligible conditional factor gain) generalize beyond Texas to a national 11-state
  Twist-capture cohort sampled at half-weekly cadence and ~3× shallower depth.
- **What passing B2 does NOT support:** (i) multi-season drift or online recalibration performance (WWSCAN covers 10.5
  winter weeks only); (ii) equivalence of intra-city vs national spatial weighting (9 of 14 WWSCAN sites are the sole
  site in their state); or (iii) causal attribution of numerical differences between TX and WWSCAN (geography, cadence,
  depth, and Kraken2 DB version differ simultaneously; the DB effect is quantified separately by the TX bridge above).
