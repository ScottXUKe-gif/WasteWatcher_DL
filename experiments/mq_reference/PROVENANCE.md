# mq_reference — frozen microbe-quant reference outputs (ADR-013, Decision 4)

These files are byte-for-byte copies of microbe-quant outputs. Upstream they are gitignored. `cp -p` was used, and
each copy was checked with `cmp` against its source on 2026-12-05. They are the reference that the vendored code
must reproduce (`experiments/mq_repro_v1/`). Do not edit them.

**Source repository.** `/gpfs/gibbs/project/gerstein/kx44/microbe-quant`

## New Haven (development series)

**Source.** `outputs/evaluation/`, written by stage 05 at the end of the move-verify pipeline run.
- That run used commit `9748cfa`.
- `0a48d45` differs from `9748cfa` only in `jobs/env.sh`.

| File | Modified (EST) | Bytes | SHA-256 |
|---|---|---|---|
| `tables/new_haven/paired_vs_v1.csv` | 2026-11-18 19:37:16 | 39838 | `c206a9b43d57e642a34ae87a838a3ce8fc05440acccd0839fa5f7c99a7ad6a2a` |
| `tables/new_haven/scores.csv` | 2026-11-18 19:37:15 | 30288 | `28f52d8b814f72438ac5614d4074442bc72fe25fac61f33ee877590d9ecf38b0` |
| `tables/new_haven/unit_tiers.csv` | 2026-11-18 19:37:17 | 228301 | `d0f0a789df519b3f16ce4a2808410a554ff39738fc36829ec41c20862058cf5e` |

**AutoARIMA and TimesFM 3.0** are rows of `paired_vs_v1.csv`. They are frozen external benchmarks: their
predictions came from separate environments (statsforecast 2.1.1; TimesFM on GPU) through upstream stage 04. They
are **not rerun** in this repository.

**Headline rows** (subset `All units`, centering `full reference`, 14,229 units, 25 dates). v1 MSE reduction vs:

| Comparator | v1 MSE reduction | Dates v1 wins (of 25) |
|---|---|---|
| SES | 4.65% | 20 |
| Nested history mean | 4.63% | 21 |
| Projected Taxon AR | 3.26% | 21 |
| AutoARIMA | 17.90% | 25 |
| TimesFM 3.0 | 6.57% | 25 |
| PLN local level | 0.87% | 15 |

## TX (external validation, ADR-005)

**Source.** `outputs/external_validation_tx/`, written by stage 12 (`scripts/12_external_validation_tx.py`).
- The run used the working tree that was committed 3 minutes later as `23bdd4b` (2026-11-18 22:16:41).
- Whether that tree equals `23bdd4b` is settled by the reproduction check.

| File | Modified (EST) | Bytes | SHA-256 |
|---|---|---|---|
| `tables/texas/v1_vs_comparators.csv` | 2026-11-18 22:13:59 | 5755 | `4ea3003db14372c08889702bc27d1e2e0b1b96383dcf02a6ab5f35a3090868fb` |
| `tables/texas/per_series_errors.csv` | 2026-11-18 22:13:59 | 32772 | `881879808d96d2e8800d919f5600c1270ac124ee6ef29c616dfdffa40aab543e` |
| `tables/texas/tier_reduction.csv` | 2026-11-18 22:13:59 | 756 | `60b68e32104ea48213c372e070cbed8014cafa94ac5c87706e3ad6d4efc4741c` |
| `tables/texas/series.csv` | 2026-11-18 22:13:59 | 1972 | `e7797530925e4dc1831bf3328135d1b3c338e06dba60198d85583745067d43d4` |
| `tables/texas/decision.json` | 2026-11-18 22:13:59 | 146 | `97a195bf0f52ee159b7ee94ae453b5ce8a5dff50dc2654bcf2676941e40014a8` |

**Not archived** (each can be rebuilt by the vendored stage 12):
- `genera.csv`, a genus-ID lookup;
- `series/*.npz`, per-series predictions.

## How this differs from `experiments/v1_tx_validation/`

That folder records the first TX run, from the removed notebook 05. The comparison below is ADR-013, Decision 5,
measured 2026-12-05.

| Quantity | First run vs these files |
|---|---|
| Per-series errors and point reductions | identical |
| Pooled rows | identical |
| Per-campaign CI bounds, primary rows | differ by ≤ 0.00071 |
| Per-campaign CI bounds, all rows | differ by ≤ 0.0020 |

The per-campaign CIs differ because each scope now has its own bootstrap seed.
