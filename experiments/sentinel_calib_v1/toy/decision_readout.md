# sentinel_calib_v1 toy check — decision readout (ADR-008 + 008a)

Run: SLURM 17011512, commit 3145fcd plus the uncommitted ADR-008 / 008a code. Toy panels: 40 weeks, 300 genera,
calibration window 16 weeks, 3 seeds per run; coverage pooled over seeds (`tables/summary.csv`).

The first toy step under ADR-008 alone (SLURM 17011211) failed 2 of 3 requirements. Its readout, gates and
diagnostic are kept in `adr008_step/`; ADR-008a is the response.

## Requirements (`tables/gates.csv`)

| Run | Requirement | Result | Passed |
|---|---|---|---|
| ramp (`both`, C50, noise SD 1 → 2.0) | `frozen` cov95 < 0.92 and `S` cov95 in [0.92, 0.98] | `frozen` 0.886, `S` 0.931 | yes |
| noramp (`both`, C50) | `S` inside both bands | 0.823 / 0.960 | yes |
| psent (`both`, P-sentinel, 4 cities) | γ > 0 in every seed, `S+D` dropped-plant cov95 closer to 0.95 than `S` | γ = 0.059, 0.045, 0.052; 0.959 vs 0.918 | yes |

The toy step passes; the real step runs under ADR-008's rules.

## Detail (`tables/summary.csv`, `tables/fits_*.csv`)

- **ramp.** S restores both levels:
  - 80%: 0.714 → 0.759;
  - 95%: 0.886 → 0.931;
  - NLL: 2.124 → 2.117 nats per genus.

  D alone does nothing, as intended (0.886). S+D gives 0.927.
- **noramp.** S is slightly conservative (95%: 0.960 vs `frozen` 0.954), as expected from the Δt′ = 2 pseudo
  targets. NLL is unchanged (1.8715 vs 1.8711).
- **psent.** Fitted (γ, s0):
  - (0.059, 0.83), (0.045, 0.86), (0.052, 0.84) per seed;
  - the planted-recovery unit test (`tests/test_sentinel_calib.py`) recovers γ = 0.1, s0 = 0.8.

  Coverage, pooled over all plants:

  | | 80% | 95% |
  |---|---|---|
  | `frozen` | 0.768 | 0.918 |
  | `D` | 0.825 | 0.950 |
  | `S+D` | 0.831 | 0.959 |

  NLL falls from 2.108 to 2.104 (D) and 2.105 (S+D) nats per genus.
- **C50 γ.** One C50 seed (seed 0, ramp and noramp) passes the γ guard: 21% of its replay targets have Δt ≥ 2
  from real gaps. It gets γ = 0.137. The other two seeds have 13% and 20%, so γ = 0.
