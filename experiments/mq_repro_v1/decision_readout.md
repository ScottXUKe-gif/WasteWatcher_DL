# mq_repro_v1 — ADR-013 reproduction check readout

**Run.**
- SLURM 17110677, at repo commit `bddf7ab`, on node r813u03n03, in `.venv-mq` (Python 3.12.3, pins
  `envs/mq-requirements.txt`).
- The vendored code is microbe-quant `23bdd4b`. Its 28 SHA-256 hashes were checked against
  `third_party/microbe_quant/VENDOR.md` before the run.
- Stages and timings:

| Stage | Duration |
|---|---|
| 01 | 14 s |
| 02 | 8 s |
| 03 | 1 min 36 s |
| 05 | 6 s |
| 12 | 2 min 34 s |

**Comparison.** `scripts/check_mq_repro.py` compared the outputs with the archive `experiments/mq_reference/tables/`,
with rows matched on their keys.

**Sources.**
- `tables/repro_diff.csv`: per file × column × class.
- `tables/repro_class.csv`: per class.
- `tables/repro_coverage.csv`: row matching.
- `figures/repro_diff.png`.

## Result (tolerance classes fixed in ADR-013)

| Class | Columns | Max \|diff\| | Rule | Result |
|---|---|---|---|---|
| 1. Deterministic point estimates (non-PLN) | 29 | 1.1e-14 | < 1e-10 | **pass** |
| 2. LocalLevelPLN (Nelder–Mead) | 26 | 2.7e-15 | reported, no gate | no sign or rounding change |
| 3. Bootstrap CIs and p values (non-PLN) | 8 | 3.1e-16 | < 1e-10 | **pass** |

**Row matching.**
- Every reference row was matched, and no new row is unmatched.
- These have no reference-only rows and diff exactly 0 in every column: New Haven `unit_tiers` (14,229 units) and
  all TX files (45 comparator rows, 448 per-series rows, 6 tiers, 28 series).
- TX `decision.json` is identical.
- 26 New Haven rows in each of `paired_vs_v1.csv` and `scores.csv` are AutoARIMA and TimesFM 3.0. They are frozen and
  not rerun (ADR-013, Decision 4).

**All nonzero differences are on New Haven**, at the 1e-14 level (floating-point summation order):
- `paired_vs_v1.csv`: up to 1.1e-14 in the percentage columns;
- `scores.csv`: up to 8.9e-16.

## Reading

1. **The vendored core at `23bdd4b` reproduces the archived Module A outputs to machine precision.** This holds in
   this repository's environment and for every comparator, including PLN.
2. **TX outputs.** These were written 3 minutes before `23bdd4b` was committed, and are reproduced exactly (0
   difference). The working tree that produced them therefore matches the committed code.
3. **No cross-version Nelder–Mead differences appeared.** `.venv-mq` pins the same numpy, scipy and pandas as the
   upstream environment, so this run says nothing about other versions.

## For paper 1

Under ADR-013, Module A numbers now cite `experiments/mq_reference/tables/`. This folder is the evidence that the
vendored code regenerates them. AutoARIMA and TimesFM 3.0 remain frozen external benchmarks from `9748cfa`.
