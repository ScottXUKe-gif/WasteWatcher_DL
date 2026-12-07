# ADR-016a: Amendment to ADR-016 — post-hoc classification of A/B, MDE curves, and target-only contrast

Status: **accepted** 2026-12-07 by the project lead. Amends ADR-016 (`decision_metrics_v1` and `sentinel_power_v1`)
before Paper-1 manuscript drafting (Step 4).

## Why this amendment is needed

Two methodological issues in ADR-016 must be corrected before any result enters Paper 1:

1. **Post-hoc status of Parts A and B.** Both the public-health decision metrics (Part A) and the power analysis
   (Part B) were defined *after* the TX `sentinel_v1` outcomes were already observed, and git history confirms they were
   not preregistered ahead of `sentinel_v1`. Neither Part A nor Part B may be presented as a confirmatory preregistered
   test; both are reclassified as **post-hoc descriptive / diagnostic analyses**. (Part C remains a post-hoc inference
   robustness audit of ADR-012 C's known genus-bootstrap caveat.)
2. **Observed-power fallacy and missing target-only contrast in Part B.** Computing power solely at TX 2024's observed
   MSE ratio (`0.772`, whose 95% CI `[0.547, 1.340]` spans `1.0`) is observed power and cannot justify an actionable
   sample-size claim (the earlier `"~105–120 plants"` phrasing is withdrawn). Moreover, `full_window` scoring assigns
   exact `0` error to the 9 kept sentinel plants under `P-sentinel`, conflating site-coverage design zero-inflation
   with per-hidden-cell reconstruction accuracy.

## Amendments

1. **Part A (`experiments/decision_metrics_v1/`).** Reclassified as **post-hoc descriptive**. All numbers remain
   unchanged; the readout and Paper 1 explicitly label trend direction accuracy, surge AUROC/F1, and onset lag as
   post-hoc operational translations of `sentinel_v1` trajectories.
2. **Part B (`experiments/sentinel_power_v1/`).** Reclassified as **post-hoc sensitivity / MDE analysis**:
   - **Prospective MDE curves (`tables/mde_power_curves.csv`, `tables/mde_summary.csv`).** Using TX 2024 strictly to
     estimate nuisance variance components (between-plant heterogeneity and within-plant weekly fluctuations), evaluate
     power across a prespecified grid of hypothetical true MSE ratios
     $r_{\text{true}} \in \{0.55, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90\}$ (corresponding to 10%–45% true reductions) over
     $P \in \{21, 40, 60, 80, 120, 160\}$ and $W_{\text{eval}} \in \{12, 26, 52\}$. Report the **Minimum Detectable
     Effect at 80% power ($\text{MDE}_{80}$)** rather than observed power at `0.772`. Withdraw the `"~105–120 plants"`
     actionable claim.
   - **Target-only hidden-cell contrast (`tables/target_only_comparison.csv`).** Add a direct TX 2024 contrast
     evaluating per-hidden-cell CLR MSE strictly over unvisited target cells (`obs & ~visible`, excluding kept plants
     with 0 targets under `P-sentinel`), reporting its observed ratio, plant-cluster 95% CI, between-plant variance,
     and $\text{MDE}_{80}$ alongside `full_window`. This separates design-induced zero-inflation across sites from
     inherent reconstruction-error differences on unsampled weeks.
