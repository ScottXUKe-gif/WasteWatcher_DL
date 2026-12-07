# wwscan_val_v1 TX pipeline bridge — ADR-017a readout

**Run.** SLURM job `17143119` (`r813u09n04`, elapsed `00:31:38`, commit `5beb9a0`). Ten frozen TX runs (5 distinct
plants from `2022-23`, 5 from `2024`; `data/external/wastewaterscan/tx_bridge_10.tsv`) processed through the exact
WastewaterSCAN worker (`SRA-Toolkit 3.1.1` → `Kraken2 2.1.3` + `k2_standard_20240904` → `Bracken v3.0 -l G -t 10`)
and compared against committed `data/processed/tx_genus_counts.npz`.

## Summary (`tables/bridge_summary.csv`, `tables/bridge_metrics.csv`)

| Diagnostic (median across 10 TX runs) | Value | Range |
|---|---:|---|
| Recall of original TX genera (`>= 10` reads) | **78.2%** | 71.5–82.3% |
| Within-sample CLR Spearman $\rho$ (shared genera) | **0.822** | 0.794–0.844 |
| Within-sample CLR Pearson $r$ (shared genera) | **0.873** | 0.855–0.893 |
| Within-sample CLR Spearman $\rho$ (union genera) | **0.511** | — |
| Human-virus panel overlap (out of original detected) | **10 / 10** (9/9 in two runs) | 100% match in 10/10 runs |
| Aitchison shift ratio ($d_A(\text{orig}, \text{reproc}) / \text{median between-week } d_A$) | **1.10** | 0.94–1.22 |

## Reading

1. **High quantitative concordance on shared genera and human viruses.** Reprocessing TX reads with
   `k2_standard_20240904` reproduces 100% of detected ADR-007 human-virus panel genera in all 10 runs and achieves
   median CLR $r = 0.873$ ($\rho = 0.822$) across shared genera.
2. **Non-trivial database-version shift is explicitly quantified.** Roughly 22% of original TX genera are absent under
   `k2_standard_20240904` (notably environmental Eukaryota; `k2_standard` contains human/host rather than fungal/protist
   reference genomes), and the within-sample Aitchison shift across shared genera is comparable to one routine week of
   biological variation (`ratio = 1.10`). Cross-cohort numerical differences between TX and WWSCAN therefore remain
   observed cross-regime contrasts rather than pure biological attributions (ADR-017a).
