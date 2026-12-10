# qc_injection_v1 — ADR-019 readout: semi-synthetic detection limits of `wwdl qc`

**Run.** ADR-019 committed in `2d999e4` before the job. SLURM array `17233173` (26 tasks, all COMPLETED), then
`python scripts/summarize_qc_injection.py experiments/qc_injection_v1/config.yaml`. Figures and inline analysis:
`notebooks/19_qc_injection_detection_limits.ipynb`. Cohorts: TX 2024 (367 scored plant-weeks, 18 injected per run)
and WastewaterSCAN (261 scored site-slots, 13 injected per run); 20 seeds per cell.

## Gate Q1 — all three preregistered cells FAIL (`tables/gates.csv`)

| Cell | vs `ridge_diag` (Δ > 0.05, ≥ 16/20) | vs depth / zero frac / CLR PCA (Δ > 0.10, ≥ 16/20) | Result |
|---|---|---|---|
| TX 2024, T1 α = 0.10 | −0.0015, 8/20 | −0.0004 / +0.0018 / +0.0112 | **fail** |
| WWSCAN, T1 α = 0.10 | +0.0125, 16/20 | +0.0237 / +0.0280 / +0.0083 | **fail** |
| TX 2024, T2 m = 3 | −0.0039, 8/20 | +0.0234 / +0.0187 / −0.0051 | **fail** |

At these strengths every score, `wwdl qc` included, has PR-AUC 0.05–0.08 against a base rate of 0.05
(`tables/curves.csv`): the perturbations are below every method's detection limit. Reported as failed under
ADR-019 §10 rule 2.

## Detection-limit curves (reported, not gated; `tables/curves.csv`, `figures/detection_limit_curves.png`)

| Perturbation | `wwdl qc` PR-AUC | Best other score | Reading |
|---|---|---|---|
| T3, 5% of genera zeroed / ×m (m = 5–20) | TX 0.72–0.76; WWSCAN 0.69–0.77 | `ridge_diag` 0.49–0.53 (TX); CLR PCA 0.63–0.73 (WWSCAN) | Low-rank *t* adds +0.23–0.27 over `ridge_diag`, 20/20 seeds at every strength, both cohorts |
| T1, mixing with another site | TX ≤ 0.14 up to α = 0.5; WWSCAN 0.17 (α = 0.25), 0.38 (α = 0.5) | `ridge_diag` 0.12 / 0.28 (WWSCAN) | Detectable only from α ≈ 0.25 on WWSCAN; not detectable on TX at any tested α |
| T2, Eukaryota ×m (TX) | 0.08–0.12 | `ridge_diag` 0.08–0.19 | `wwdl qc` is **worse** than `ridge_diag` at m = 6, 12 (0/20 seeds) |
| T2 on WWSCAN (2 Eukaryota genera, human DNA) | 0.06–0.08 | zero frac 0.14 at m = 12 | Not detectable (curve only, as preregistered) |
| T4, binomial thinning p = 0.2–0.05 | TX 0.06–0.09; WWSCAN 0.13–0.29 | `depth_only` 0.66–1.00 | `wwdl qc` is nearly blind to failed libraries |

## Other checks

- **Q2 sanity (`tables/q2_sanity.csv`):** T1 injected cells load more on δ²∥ than T3 cells in 20/20 seeds in both
  cohorts (median log δ²∥/δ²⊥: TX −0.21 vs −1.32; WWSCAN −0.20 vs −1.52). Met. Even T1 stays δ²⊥-dominated.
- **Default F₀.₉₉ threshold (`tables/flag_threshold.csv`):** recall 0.54–0.61 (TX) and 0.37–0.48 (WWSCAN) for T3, with
  precision 0.66–0.73; 0.17 for WWSCAN T1 α = 0.5; ≤ 0.05 elsewhere.
- **Sensitivity (`tables/sensitivity.csv`):** removing the real flagged cells from the negatives changes no Q1 direction.
- **Consistency (`tables/consistency.csv`):** on unperturbed tables, `wwdl qc` q vs committed pipelines: Spearman 0.951
  (TX 2024 vs `qc_decomp_v1`, 7 of 8 real flags shared) and 0.920 (WWSCAN vs B4, 5 of 7 shared).

## Takeaway for Paper 1 (supplement)

1. The preregistered claim, that `wwdl qc` beats the diagonal ablation and naive scores on weak whole-sample shifts
   (T1 α = 0.10, T2 m = 3), is **not supported**: nothing detects shifts that small.
2. Where the low-rank *t* covariance helps is **genus-specific** compositional anomalies (T3) and strong cross-site
   mixing on WastewaterSCAN. It does not help, and can hurt, for eukaryotic/host DNA increases, which it has learned as
   normal shared variation. That is consistent with the real-data association of |euk_share| with δ²∥.
3. `wwdl qc` cannot see failed libraries; depth QC must remain a separate check.
4. Main-text wording: describe `wwdl qc` as flagging candidate **genus-specific** compositional anomalies, to be used
   **together with** depth QC. Real-data flags remain "candidate anomalies".
