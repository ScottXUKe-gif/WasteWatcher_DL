# wwscan_val_v1 pilot — ADR-017 Step 1 readout

**Run.** SLURM job `17141889` (`r209u05n01`, 16 CPUs, 110 GB RAM, elapsed `00:21:22`), commit `60e20a3` + SRA-Toolkit
3.1.1 worker (`cc192a1`). Ten median-depth runs across 10 U.S. states (`data/external/wastewaterscan/pilot_10.tsv`).

## Pilot gates (`tables/gates.csv`): passed 4 / 4

| Gate | Value | Threshold | Passed |
|---|---:|---:|---|
| 1. Median classified reads (%) | **49.72%** | ≥ 20% | **yes** |
| 2a. Median Bracken genera (`-t 10`) | **1,752.5** | ≥ 300 | **yes** |
| 2b. Human-virus panel genera detected | **10 / 10** (all 10 in *every* sample) | ≥ 5 | **yes** |
| 3. Mean wall time per sample | **127.2 s** | ≤ 180 s | **yes** |

Per-sample metrics (`tables/pilot_metrics.csv`): classified share ranged from 35.1% (`FL_Jupiter`) to 67.6%
(`MI_Traverse_City`); Bracken genera (`-t 10`) ranged from 1,334 (`GA_Atlanta`) to 1,920 (`CA_San_Jose`); all 10
ADR-007 human-virus panel genera (`Alphapolyomavirus`, `Betacoronavirus`, `Betapolyomavirus`, `Bocaparvovirus`,
`Enterovirus`, `Mamastrovirus`, `Mastadenovirus`, `Norovirus`, `Rotavirus`, `Sapovirus`) were detected at ≥ 10 reads
in **10 of 10** pilot samples.

## Decision

All four preregistered pilot gates pass. Proceeding to the full 426-run SLURM array (`process_all.sbatch`, 22 tasks ×
20 runs, ~42 min wall time per task) and the four core external benchmarks (`run_benchmarks.sbatch`).
