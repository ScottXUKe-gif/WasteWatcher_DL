# synchrony_v1 — ADR-012 C readout

**Data.** Source: `scripts/run_synchrony.py`, from the local impute_v1a predictions (task B, 5 folds pooled,
fold z scale as impute_v1a).

**Measure.** b_g = 1 − SSE(`ridge_combo`) / SSE(`local_level`) per genus.

**Strata.** Abundance quintile from the genus's mean CLR over the panel.

**Genera per group** (`tables/genus.csv`):

| Campaign | Bacteria | Eukaryota | Archaea | Phage | Other virus | Human-virus panel |
|---|---|---|---|---|---|---|
| 2022-23 | 1,045 | 74 | 6 | 6 | 13 | 10 |
| 2024 | 1,287 | 144 | 8 | 13 | 16 | 10 |

## Stratified difference vs Bacteria (`tables/stratified.csv`; genus bootstrap)

| Group | 2022-23 | 2024 | Differs (ADR-012 rule) |
|---|---|---|---|
| Phage | +0.075 [0.053, 0.105] | +0.087 [0.058, 0.116] | **yes** |
| Other virus | +0.099 [0.046, 0.152] | +0.069 [0.032, 0.113] | **yes** |
| Eukaryota | +0.037 [0.020, 0.055] | +0.057 [0.046, 0.069] | **yes** |
| Archaea | +0.119 [0.030, 0.218] | −0.018 [−0.029, −0.007] | no (sign differs) |

**At equal abundance, viruses gain more from cross-plant borrowing than bacteria do**, both phages and other
viruses. Eukaryota gain more, by a smaller margin. For reference, the Bacteria mean b_g rises with abundance, from
0.08–0.12 in the rarest quintile to 0.19–0.26 in the most abundant (`tables/quintile.csv`).

**Human-virus panel** (`tables/virus.csv`; descriptive only). b_g is above the same-quintile Bacteria mean in
15 of 20 genus × campaign pairs. The exceptions are:
- Mastadenovirus (both campaigns);
- Norovirus (both campaigns);
- Rotavirus in 2022-23 (0.252 vs 0.262).

The largest margins are:
- Betacoronavirus: 0.380 vs 0.172 in 2022-23; 0.286 vs 0.098 in 2024;
- Enterovirus: 0.289 vs 0.172; 0.272 vs 0.117.

## Limits

- **Small virus groups.** Phage has 6 and 13 genera after the panel's prevalence filter, and Other virus 13 and 16.
- **Understated uncertainty.** Genera share plants, weeks and samples, so the genus bootstrap understates it.
- **Scale.** b_g is on the fold z scale (each plant × genus standardised), as in impute_v1a's tier skill.
