# ADR-017: External multi-site validation on WastewaterSCAN (`PRJNA1438722`)

Status: **accepted** 2026-12-07 by the project lead. External validation only — no model architecture, feature set, or
hyperparameter grid from TX is tuned on WastewaterSCAN.

## Context

Paper 1's multi-site results currently rest on two Texas campaigns from one state (`PRJNA966185`, Twist viral hybrid
capture). `data_inventory_v1` (ADR-009 B) identified `PRJNA1438722` (WastewaterSCAN, Wolfe et al. 2026 *AEM*) as the
closest protocol-matched public multi-site longitudinal cohort: same Twist viral hybrid-capture DNA panel, 14
longitudinal sites across 11 U.S. states (CA, TX, GA, FL, MN, MA, NV, NE, MI, ME, AK), 426 paired-end runs (median
read length ~139 bp, median 2.3–9.4 M reads/sample), spanning 2026-01-06 to 2026-03-26 (~3×/week, 27–33 dates/site).

## Frozen cohort and processing pipeline

1. **Frozen run list (`data/external/wastewaterscan/run_list.tsv`).** All 426 paired-end runs belonging to the 14
   longitudinal sites (≥ 20 distinct collection dates) from the 2026-12-07 ENA snapshot (`ena_runs.tsv`). The two
   shorter sites (Birmingham AL, 17 dates; Palo Alto CA, 16 dates) are excluded before any download.
2. **Uniform taxonomic profiling (matching TX Bracken genus level).**
   - Stream paired `.fastq.gz` via ENA HTTPS to temporary scratch (`/vast/palmer/scratch/gerstein/kx44/wwscan_tmp/`).
   - Classify with `Kraken2/2.1.3-gompi-2020b` against `/gpfs/gibbs/data/db/kraken2/k2_standard_20240904`
     (`--paired --gzip-compressed --threads 16`).
   - Re-estimate genus counts with official Bracken v3.0 `est_abundance.py` (`-k database150mers.kmer_distrib -l G -t 10`,
     matching TX's 10-read genus floor).
   - Delete scratch FASTQs immediately after each run; retain only Kraken2 reports and Bracken genus TSVs in
     `data/processed/wwscan/` (gitignored, ~25 MB total).

## Step 1 — 10-sample pilot gate (before full 426-run array)

Ten runs (`data/external/wastewaterscan/pilot_10.tsv`): the median-depth run from each of 10 distinct sites spanning
9 U.S. states. **All three criteria must pass before launching the full 426-run SLURM array:**

1. **Classification yield:** median ≥ 20% of reads classified by Kraken2 across the 10 pilot runs.
2. **Taxonomic richness:** median ≥ 300 Bracken genera (`-t 10`) per sample, with ≥ 5 of the 10 ADR-007 human-virus
   panel genera detected across the 10 pilot runs.
3. **Compute budget:** wall time ≤ 3 min/sample on 16 CPUs / 100 GB RAM (index loaded once per batch), confirming the
   full 426-run array completes well within 1 h wall time.

## Step 2 — Four core external benchmarks (`experiments/wwscan_val_v1/`)

No TX hyperparameter or model form is modified. Four preregistered benchmarks test Paper 1's core claims:

1. **Single-site forecasting (`wwdl.single_site`, 14 raw-date series, 27–33 dates each).**
   - Exact frozen `SingleSiteConfig` (`calibration_samples = 12`, `first_outer_origin = 16`, ~185 total one-step
     targets). Evaluate `LocalLevelPLN`, `v1 (4-way)`, `SES`, `Projected Taxon AR`, `Nested history mean`, and
     `Last value`.
   - **Rule B1 (descriptive + primary comparison):** report cluster-bootstrap MSE and MAE reductions of `LocalLevelPLN`
     and `v1 (4-way)` vs `SES` and `Projected Taxon AR`, plus `LocalLevelPLN` vs `v1 (4-way)` across abundance tiers.
2. **Multi-site same-week/slot reconstruction and residual headroom (`impute_v1a` + `headroom_v3` protocol).**
   - Half-week panel (`Mon–Wed` vs `Thu–Sun`), trimmed to the 22 consecutive slots (`2026-01-08` to `2026-03-23`) with
     ≥ 9/14 sites observed (14 sites × 22 slots, 287/308 = 93.2% occupancy; same length as TX 2024). Same-slot samples
     at one site are summed; genera with ≥ 50% prevalence in the first 10 slots are retained; per-sample adaptive CLR
     pseudocount `0.5 * min(c > 0)`. Spatial grouping uses U.S. state (CA = 3 sites, TX = 2 sites; remaining 9 states
     have 1 site and fall back to the national mean, matching TX's single-plant cities).
   - **Gate B2:** on 5-fold leak-free CV (Task B causal nowcast, ADR-006a LOO normalization), `ridge_combo` beats
     `local_level` with skill > 0.03 (plant-cluster 95% CI low > 0) on ≥ 11/14 sites; fold-internal low-rank $t$
     covariance (`t_lr`) gains > +0.05 nats/genus over independent Gaussian while conditional factor models add
     < 0.01 nats/genus.
3. **Abundance-stratified borrowing spectrum with sample-level bootstraps (ADR-012 C + ADR-016 C).**
   - Compute $\Delta_{\text{group}}$ vs Bacteria for `Phage`, `Other virus`, `Human-virus panel`, and `Eukaryota` under
     `genus`, `plant`, `slot_block` (b = 2), and `two_way` bootstraps.
   - **Gate B3:** `Phage` and/or `Other virus` show positive abundance-controlled borrowing advantage over Bacteria
     ($\Delta > 0$, `plant` bootstrap 95% CI low > 0).
4. **Orthogonal Mahalanobis sample QC decomposition (ADR-012 A).**
   - Decompose fold-internal Task A residuals into $(\delta_\parallel^2, \delta_\perp^2)$ and correlate with within-site
     centered `|log10 depth|`, `zero_frac`, `|virus_share|`, and `|Eukaryota_share|` (plant-cluster bootstrap).
   - **Gate B4:** shared-factor score $\delta_\parallel^2$ is not driven by sequencing depth
     ($|\rho(\delta_\parallel^2, |\text{depth}|)| < 0.25$) and identifies multivariate outliers missed by depth alone.

## Out of scope

- Training neural graph transformers (`gt_impute`), genus-level conformal recalibration (`sentinel_gcal`), or online
  ridge weight refitting (`sentinel_online`).
- Downloading other ENA studies (e.g. India `PRJEB102331`, Finland `PRJNA1421147`, CASPER RNA).
