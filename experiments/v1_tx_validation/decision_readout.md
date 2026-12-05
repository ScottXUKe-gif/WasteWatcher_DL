# External validation of frozen microbe-quant v1 on Texas — decision readout

Preregistration: `docs/decisions/005-frozen-v1-external-validation-tx.md` (commit `00a9ec3`, before any result).
Code: `notebooks/05_v1_external_validation_tx.ipynb`, with v1, comparators, PLN model and dataset recipe imported
unchanged from microbe-quant (commit `0a48d45`). Run: 2 min 18 s, CPU.
Data: 28 plant series (2022–23: 10; 2024: 18), 247 one-step targets, 1,324–2,572 reference genera per series.
Tables: `tables/v1_vs_comparators.csv`, `per_series_errors.csv`, `tier_reduction.csv`, `new_haven_vs_texas.csv`.

## 1. Preregistered decision

MSE reduction of v1 vs comparator, mean over 28 series. CI: cluster bootstrap over series. Holm across the 5 primary comparators.

| comparator | MSE reduction | 95% CI | series won | Holm p | MAE reduction |
|---|---|---|---|---|---|
| Projected Taxon AR | **+6.7%** | [+5.0, +8.3] | 28/28 | < 0.001 | +2.1% |
| Nested history mean | **+2.4%** | [+0.4, +4.1] | 27/28 | 0.035 | +0.6% |
| SES | **+1.0%** | [+0.1, +1.8] | 19/28 | 0.035 | −1.0% |
| Two-way blend | +0.7% | [+0.3, +1.2] | 23/28 | < 0.001 | −0.2% |
| PLN local level | −0.7% | [−1.7, +0.6] | 12/28 | 0.85 | −1.1% |

**Verdict: v1 is externally validated on TX under the preregistered rule.** It beats Projected Taxon AR,
Nested history mean and SES on one-step MSE with Holm-adjusted p < 0.05, on data it never saw (other cities,
viral-capture sequencing, genus level).

## 2. What the validation does and does not show

1. **The ranking transfers; the margins are small.** The direction matches New Haven for every comparator except
   PLN. Against SES (≈ EWMA) the gain is 1.0% overall and **0.03% in 2022–23** (CI [−0.7, +0.8]); it comes from the
   short 2024 series (+1.4%).
2. **MSE only.** On MAE, v1 loses to SES (−1.0%), the two-way blend (−0.2%) and PLN (−1.1%). As on New Haven, v1
   is the better *mean* forecaster, not the better *typical-error* forecaster.
3. **The 2-parameter count model is at least as good as v1 on TX:** −0.7% [−1.7, +0.6], v1 wins 12/28 series.
   This replicates "close to v1" from New Haven and slightly favours PLN.
4. **Abundance tiers (secondary) replicate the New Haven weakness.** In the top tiers (90–100%), SES, the two-way
   blend and PLN are better than v1 (−0.3% to −3.8%). v1's edge is in the low-abundance units.
5. **Compared with New Haven** (`tables/new_haven_vs_texas.csv`): v1 vs Projected Taxon AR +3.3% → +6.7%,
   vs Nested history mean +4.6% → +2.4%, vs SES +4.7% → +1.0%, vs two-way blend +0.4% → +0.7%, vs PLN +0.9% → −0.7%.

## 3. Caveats

- TimesFM and AutoARIMA were not rerun on TX (separate environments), so the New Haven claims against them are
  not tested here.
- 2024 series contribute only 1–5 targets each; 2022–23 carries 182 of 247 targets.
- The cluster bootstrap treats the 28 series as independent; plants in one city share weeks, so intervals may be
  somewhat narrow.
- Same caveat as New Haven: CLR-space MSE is dominated by low-count cells and depends on the pseudocount rule.

## 4. Bottom line

The frozen v1 procedure **generalises**: it ranks first or tied-first among the classical forecasters on a second,
very different dataset, without any retuning. What it does better is shrink low-count units sensibly. For the
abundant units, and on MAE, simple exponential smoothing and the 2-parameter count model are as good or better.
A fair description: "v1 is a robust, externally validated default whose advantage over EWMA-type smoothing is about
1% in MSE and concentrated in rare units."


## Where the canonical implementation lives (moved 2026-11-18)

The validation is implemented in the method's own repository, `/gpfs/gibbs/project/gerstein/kx44/microbe-quant`:
`scripts/12_external_validation_tx.py` (`make texas`), `configs/texas.yaml`, `src/microbe_quant/data/texas.py`,
`tests/test_texas.py` and `notebooks/14_external_validation_tx.ipynb`; outputs in `outputs/external_validation_tx/`.
Its point results equal the first run recorded here exactly: per-series errors, all point reductions, the tier
table, and the pooled intervals and Holm p. The per-campaign intervals differ, because each scope now uses its own
fixed bootstrap seed. Corrected 2026-12-05, measured under ADR-013, Decision 5:
- the CI bounds differ by ≤ 0.00071 on the 10 primary rows, and by ≤ 0.0020 on all 30 per-campaign rows;
- the one-sided p differs by ≤ 0.015.

The earlier text gave "≤ 0.0007" for all rows. The ADR-005 decision uses the pooled rows and is unchanged.
Paper 1 cites `experiments/mq_reference/tables/texas/`, which `experiments/mq_repro_v1/` reproduces. The notebook that produced this folder (`notebooks/05_v1_external_validation_tx.ipynb`) was removed
from this repo to avoid two copies; the tables and figures here are kept as the record of that first run.
