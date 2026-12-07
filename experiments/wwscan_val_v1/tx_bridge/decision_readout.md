# wwscan_val_v1 TX pipeline bridge — ADR-017a readout

**Run.** SLURM job `17143119` (`r813u09n04`, elapsed `00:31:38`, commit `5beb9a0`). Ten frozen TX runs (5 distinct
plants from `2022-23`, 5 from `2024`; `data/external/wastewaterscan/tx_bridge_10.tsv`) processed through the exact
WastewaterSCAN worker (`SRA-Toolkit 3.1.1` → `Kraken2 2.1.3` + `k2_standard_20240904` → `Bracken v3.0 -l G -t 10`)
and compared against committed `data/processed/tx_genus_counts.npz`.

## Summary (`tables/bridge_summary.csv`, `tables/bridge_metrics.csv`)

| Diagnostic (median across 10 TX runs) | Value | Range |
|---|---:|---|
| Recall of original TX genera (`>= 10` reads) | **78.2%** | 71.5–82.3% |
| Within-sample CLR Spearman $\rho$ (**union** of genera) | **0.511** | — |
| Within-sample CLR Spearman $\rho$ (shared genera only) | **0.822** | 0.794–0.844 |
| Within-sample CLR Pearson $r$ (shared genera only) | **0.873** | 0.855–0.893 |
| Human-virus panel overlap (out of original detected) | **10 / 10** (9/9 in two runs) | 100% match in 10/10 runs |
| Aitchison shift ratio ($d_A(\text{orig}, \text{reproc}) / \text{median between-week } d_A$) | **1.10** | 0.94–1.22 |

## Reading

1. **The database/pipeline shift did NOT satisfy the "smaller than routine between-week variation" benchmark.**
   Across the 10 bridge runs, the median Aitchison shift ratio is **1.10**, with **6 of 10 runs > 1.0** and **all 5 of 5
   runs from 2024 between 1.12 and 1.22**. Reclassification under `k2_standard_20240904` therefore introduces a
   composition shift of the same order as (and in 2024 slightly larger than) a routine week-to-week biological change.
2. **Substantial taxon-set divergence alongside strong shared-genus correlation.** Only **78.2%** of original TX genera
   are recalled under `k2_standard_20240904` (which excludes most environmental Eukaryota), reducing union-genus CLR
   Spearman correlation to **0.511** even though shared-genus correlation is high ($\rho = 0.822$, $r = 0.873$) and
   detected ADR-007 human-virus panel genera match 100% in all 10 runs.
3. **Consequence.** Because the database/pipeline shift is non-negligible and exceeds routine weekly variation in 6/10
   runs, any numerical difference between TX and WWSCAN remains confounded by taxonomic database version in addition
   to geography, cadence, and depth (ADR-017a §4).
