# synchrony_boot_v1 — ADR-016 C readout

**Run.** `python scripts/run_synchrony_boot.py experiments/synchrony_boot_v1/config.yaml` (`B = 2,000`, week block = 2).
**Consistency.** Exact cell-error reconstruction from `impute_v1a/real/predictions/{2022-23,2024}.npz` matches `experiments/synchrony_v1/tables/{genus,stratified}.csv` within float32/float64 accumulation (`max |b_g diff| <= 1.26e-6`, `max |stratified diff| <= 1.62e-7`; `tables/consistency_checks.csv`).

## Sample-dependence-robust 95% CIs (`tables/stratified_boot.csv`, `tables/reading.csv`)

Abundance-quintile stratified borrowing-gain advantage over Bacteria ($\Delta_{\text{group}}$):

| Group | Campaign | Point | `genus` (orig.) | `plant` cluster | `week_block` (b=2) | `two_way` (plant + genus) | Robust (all 3 sample schemes, both campaigns) |
|---|---|---:|---|---|---|---|---|
| **Phage** | 2022-23 | +0.0751 | [+0.053, +0.105] | [+0.033, +0.119] | [+0.015, +0.128] | [+0.021, +0.132] | **yes** |
| **Phage** | 2024 | +0.0870 | [+0.059, +0.115] | [+0.053, +0.128] | [+0.029, +0.131] | [+0.040, +0.141] | **yes** |
| **Other virus** | 2022-23 | +0.0985 | [+0.050, +0.151] | [+0.052, +0.145] | [+0.060, +0.136] | [+0.027, +0.171] | **yes** |
| **Other virus** | 2024 | +0.0690 | [+0.032, +0.114] | [+0.047, +0.092] | [+0.030, +0.093] | [+0.021, +0.123] | **yes** |
| Human-virus panel | 2022-23 | +0.0639 | [+0.039, +0.088] | [−0.014, +0.135] | [−0.026, +0.150] | [−0.022, +0.144] | no (2024 only) |
| Human-virus panel | 2024 | +0.0791 | [+0.036, +0.123] | [+0.042, +0.114] | [+0.004, +0.143] | [+0.021, +0.135] | |
| Eukaryota | 2022-23 | +0.0372 | [+0.021, +0.055] | [−0.008, +0.078] | [−0.009, +0.077] | [−0.014, +0.081] | **no** |
| Eukaryota | 2024 | +0.0574 | [+0.045, +0.069] | [+0.033, +0.081] | [−0.0004, +0.105] | [+0.030, +0.084] | |
| Archaea | 2022-23 / 2024 | +0.119 / −0.018 | sign differs | sign differs | sign differs | sign differs | **no** |

## Reading

1. **The viral borrowing advantage is robust to shared-sample dependence.** Both **Phage** (`+0.075 / +0.087`) and **Other virus** (`+0.099 / +0.069`) exclude 0 in both campaigns under all three sample-level resampling schemes (`plant`, `week_block`, and `two_way` plant + genus). The **Human-virus panel** (`+0.064 / +0.079`) also passes all schemes in the larger 21-plant 2024 campaign (`two_way` CI `[+0.021, +0.135]`), while crossing 0 in the 10-plant 2022-23 panel.
2. **Eukaryota does not survive sample-level inference.** Once shared plant and week structure is respected, Eukaryota's apparent genus-bootstrap advantage (`+0.037` in 2022-23) becomes non-significant (`plant` CI `[−0.008, +0.078]`, `two_way` `[−0.014, +0.081]`), and 2024 `week_block` sits at `[−0.0004, +0.105]`. Paper 1 should therefore restrict its robust taxonomic claim to **viruses (phages and other viruses)** rather than Eukaryota.

Figure: `figures/borrowing_boot_forest.png`.
