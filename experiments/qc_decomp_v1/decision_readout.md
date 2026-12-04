# qc_decomp_v1 — ADR-012 A readout

**Runs.**
- Toy: run locally.
- Real: SLURM 17084345, commit 4266d43 plus the uncommitted ADR-012 code.

**Fits.** As headroom_v3 (task A, fold-internal shrunk t low-rank, K = 20):
- 2024: α = 0.75, ν = 10;
- 2022-23: α = 0.5–0.75, ν = 20.

**Cells.** 367 of 409 observed cells (2024) and 322 of 342 (2022-23). A plant's first and last observed weeks are never
test cells.

## Toy check (`toy/tables/gates.csv`): passed 4/4

| Requirement | Value |
|---|---|
| identity, relative error ≤ 1e-8 | 0 |
| ρ(δ²_∥, \|x\|) ≥ 0.3 | 0.343 |
| \|ρ(δ²_⊥, \|x\|)\| ≤ 0.1 | 0.038 |
| \|ρ(f̂, x)\| ≥ 0.6 | 0.842 |

## Real: association with within-plant centred covariates (`real/tables/assoc.csv`, plant-cluster bootstrap)

| Covariate | ρ δ²_∥ 2022-23 | ρ δ²_∥ 2024 | ρ δ²_⊥ 2022-23 | ρ δ²_⊥ 2024 |
|---|---|---|---|---|
| \|depth\| | 0.03 [−0.11, 0.16] | 0.06 [−0.07, 0.17] | 0.07 [−0.05, 0.18] | −0.20 [−0.35, −0.04] |
| zero fraction | 0.11 [0.02, 0.20] | −0.12 [−0.25, 0.03] | **0.37** [0.28, 0.46] | **0.33** [0.21, 0.46] |
| \|virus share\| | 0.13 [−0.05, 0.26] | −0.03 [−0.12, 0.08] | 0.14 [0.00, 0.27] | −0.03 [−0.13, 0.09] |
| \|Eukaryota share\| | **0.22** [0.16, 0.31] | **0.28** [0.15, 0.40] | 0.25 [0.18, 0.35] | 0.25 [0.11, 0.38] |

## Reading rule (ADR-012, `real/tables/reading.csv`)

- **Technical shared factor: met, for the Eukaryota read share only.** δ²_∥ has |ρ| ≥ 0.2 with a CI excluding 0
  in both campaigns.
- **Specific to the factor: not met.** The Eukaryota share is as strongly associated with δ²_⊥ (0.25 / 0.25). No
  other covariate meets the first condition.

**What this means.**
- **Depth.** It does not explain the shared factor (ρ ≈ 0.03–0.06). The headroom_v3 reading "extraction, depth,
  dilution" is **not supported for depth**.
- **Composition.** Shifts in the Eukaryota read share go with large deviations in **both** parts.
- **Dropout.** A higher zero fraction than the plant's usual goes with a large **genus-specific** deviation
  (0.37 / 0.33), not with the shared factor. This is the expected footprint of dropout under CLR.

## Factor scores (`real/tables/factor_assoc.csv`)

**Matching.** All 3 reported factors are matched across folds: minimum |cos| 0.72–0.93.

**Factor 1 and the Eukaryota share.**
- Factor 1 tracks the within-plant Eukaryota share in both campaigns: ρ = +0.49 [0.37, 0.58] in 2022-23 and
  −0.49 [−0.60, −0.36] in 2024.
- Signs are aligned within a campaign only; the two campaigns are fitted separately, so the sign difference has
  no meaning.
- The other factor × covariate correlations are below 0.4 in absolute value.

## Flags (`real/tables/flags.csv`)

15 cells exceed ((ν − 2)/ν) F₀.₉₉(G, ν): 8 in 2024 and 7 in 2022-23.

- **BRSV_TX1 and BRSV_TX2** account for 4 of the 6 largest. All four are the same two weeks (2024-07-01 and
  2024-07-08), in two plants of one city.
  - BRSV_TX1 deviates in both parts: δ²_∥ 11.1 and 7.0, δ²_⊥ 10.3 and 6.2.
  - BRSV_TX2 deviates mainly in the genus-specific part: δ²_∥ 3.7 and 1.6, δ²_⊥ 5.9 and 5.2.
  - Depth is within 0.16 log10 of the plant median, and the zero fraction within +0.12.
  - These are the last two test weeks of the 2024 panel. No other plant is flagged in them; the next largest is
    EPS K6 at q/G = 2.44, against a threshold of 3.13.
  - A same-city, same-week event of this kind is not what independent sample-processing failures would produce.
    It is listed as a lead, not interpreted.
- **EPS J3 2024-03-25 (SRR30162772)** is a low-depth sample. Its depth is 0.66 log10 below the plant median, and
  its zero fraction is 0.36 above. It deviates in both parts (δ²_∥ 7.6, δ²_⊥ 6.7).
