# sentinel_bands_v1 — readout (ADR-014, dump 1)

**Status.** Descriptive display dump. No gate, no change to ADR-008 / 008a results.

**Run.**
- Job 17112202 (`run.sbatch`) at commit fd67791. The log is `slurm-17112202.out`, ending `ALL CHECKS PASS`, exit 0.
- `scripts/dump_sentinel_bands.py` re-ran the `S+D` pipeline of `run_sentinel_calib.py` for 2024 C50 and
  P-sentinel (draw 0) with `sentinel_calib_v1/config.yaml` unchanged.

## Consistency checks (`tables/checks.csv`)

| Scenario | Per-genus counts equal `genus_2024.csv` | Target rows matched to `trajectories_2024.csv` | max \|ridge_combo − recon\| | Pooled cov80 / cov95 |
|---|---|---|---|---|
| C50 | yes (all genera) | 1050 / 1050 | 8.9e-16 | 0.7889 / 0.9393 |
| P-sentinel | yes (all genera) | 1190 / 1190 | 8.9e-16 | 0.7899 / 0.9364 |

The pooled values equal `sentinel_calib_v1/real/summary.csv`. Both checks required by ADR-014 hold.

## Output

`tables/bands_2024.csv` has one row per (scenario, plant, week, genus) target cell, for the 10 panel viruses (2,240
rows). On the CLR scale, it gives:
- `truth`, `ridge_combo`, `local_level`;
- `lo80`, `hi80`, `lo95`, `hi95`;
- `dt` (staleness) and `ok`.

For context only, computed from the table: over the panel viruses alone, the bands hold 0.858 / 0.970 (C50) and
0.868 / 0.972 (P-sentinel) of the truths at 80% / 95%. That is above the all-genus pooled values, in line with the
virus over-coverage in `genus_2024.csv`. This number is not cited in the paper.

## Figure

`figures/fig4c_virus_trajectories.png` is a copy of paper Fig 4c, drawn in
`notebooks/paper1/B2_multisite_benchmarks.ipynb`. It shows plant HOU B9, selected by the `figure_plan.md` rule, and
5 viruses × {C50, P-sentinel}. At that plant, every hidden truth is inside the 95% band.
