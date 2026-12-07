# sentinel_power_v1 — ADR-016 B / 016a readout (post-hoc MDE & target-only sensitivity)

**Status (ADR-016a).** Post-hoc sensitivity analysis defined after `sentinel_v1` outcomes were observed; not a
confirmatory preregistered gate. Earlier observed-power framing (and any `"~105–120 plants"` actionable threshold) is
withdrawn in favor of prospective Minimum Detectable Effect (MDE) curves across prespecified hypothetical true MSE
ratios $r_{\text{true}} \in [0.55, 0.90]$, paired with a direct `target_only` hidden-cell contrast.

**Run.** `python scripts/run_sentinel_power.py experiments/sentinel_power_v1/config.yaml`.
**Consistency.** Exact `(plant, week)` extraction reproduces `experiments/sentinel_v1/real/tables/gates.csv` Gate 4
(`full_window` `C50 / P-sentinel` MSE ratio = `0.77225`) to `4.44e-16`.

## 1. Direct TX 2024 contrast: `full_window` vs `target_only` (`tables/target_only_comparison.csv`)

| Mode | Plants (`C50` / `P-sen`) | `C50` mean MSE | `P-sen` mean MSE | Cell-weighted ratio | Plant-cluster 95% CI | `C50` plant var | `P-sen` plant var |
|---|---:|---:|---:|---:|---|---:|---:|
| `full_window` (all eval cells) | 21 / 21 | 0.3556 | 0.4635 | **0.7723** | `[0.534, 1.345]` | 0.0211 | **0.2452** |
| `target_only` (hidden cells only) | 21 / 12 | 0.7095 | 0.8111 | **0.8752** | `[0.644, 1.187]` | 0.1164 | 0.1383 |

Two structural facts emerge from comparing both definitions:
1. Under `full_window`, roughly half of the apparent `0.772` ratio comes from the small sampling-budget difference
   (51.0% vs 57.8% hidden cells: $0.510 / 0.578 \times 0.875 = 0.772$), while the 9 zero-error kept sentinel plants
   inflate between-plant MSE variance **11.6×** (`0.245` vs `0.021`).
2. Restricting strictly to hidden target cells (`target_only`, removing kept-plant zero-inflation) brings `C50` and
   `P-sentinel` between-plant variances close (`0.116` vs `0.138`), yet the TX 2024 ratio (`0.875 [0.644, 1.187]`)
   remains statistically inconclusive.

## 2. Prospective $\text{MDE}_{80}$ curves (`tables/mde_summary.csv`, `tables/mde_power_curves.csv`)

Using TX 2024 strictly for nuisance variance components (between-plant heterogeneity and weekly block fluctuations),
the table reports the largest true MSE ratio $r_{\text{true}} < 1$ (smallest fractional MSE reduction $1 - r_{\text{true}}$)
detectable with ≥ 80% power under plant-cluster bootstrap (300 Monte Carlo reps × 800 bootstrap draws per cell):

| Plants $P$ | `full_window` $\text{MDE}_{80}$ (12w / 26w / 52w) | `target_only` $\text{MDE}_{80}$ (12w / 26w / 52w) |
|---:|---|---|
| **21 (TX 2024)** | `< 0.55` (> 45% reduction; $r=0.65$ power 12–14%) | **0.675 / 0.677 / 0.675** (32.3–32.5% reduction) |
| 40 | 0.632 / 0.636 / 0.638 (36–37% reduction) | 0.735 / 0.751 / 0.751 (24.9–26.5% reduction) |
| 60 | 0.683 / 0.690 / 0.688 (31–32% reduction) | 0.776 / 0.792 / 0.786 (20.8–22.4% reduction) |
| 80 | 0.736 / 0.745 / 0.749 (25–26% reduction) | 0.799 / 0.810 / 0.812 (18.8–20.1% reduction) |
| 120 | 0.776 / 0.784 / 0.800 (20–22% reduction) | 0.826 / 0.841 / 0.851 (14.9–17.4% reduction) |
| 160 | 0.792 / 0.804 / 0.808 (19–21% reduction) | 0.841 / 0.853 / 0.861 (13.9–15.9% reduction) |

## Reading

1. **Plants, not weeks, govern sensitivity under both definitions.** Extending duration 4× from 12 to 52 weeks changes
   $\text{MDE}_{80}$ by at most 1–2.5 percentage points at any fixed $P$, because between-plant heterogeneity sets the
   variance floor.
2. **Scoring definition materially affects sensitivity.** Removing kept-site zero-inflation (`target_only`) improves
   $\text{MDE}_{80}$ by ~5–13 percentage points across $P = 21\text{–}160$, yet a 21-plant study still has ≥ 80% power
   only for large true reductions (≥ 32% under `target_only`; > 45% under `full_window`).
3. **No single sample-size prescription.** Because TX 2024's true effect size is itself uncertain (`[0.53, 1.34]` full
   window; `[0.64, 1.19]` target only), these curves specify what effect sizes a planned network of size $P$ can
   resolve rather than prescribing a single plant count.
