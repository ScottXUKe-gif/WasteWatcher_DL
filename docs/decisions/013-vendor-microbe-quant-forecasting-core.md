# ADR-013: Vendor the microbe-quant forecasting core; archive its frozen reference outputs

Status: **accepted** 2026-12-05 by the project lead. Repository and provenance only. No model, gate or paper-1 result is changed, and
no new experiment is run beyond the reproduction check below.

## Context

Paper 1 has two modules (`docs/paper1/outline.md`):
- **Module A**, single-site forecasting: the frozen v1 and its comparators, New Haven (development) and TX
  (external, ADR-005).
- **Module B**, WasteWatcher: cross-site reconstruction and calibrated intervals.

Module A's code lives in a separate repository, `/gpfs/gibbs/project/gerstein/kx44/microbe-quant`. Its outputs
are gitignored there. Paper-1 numbers from Module A therefore point to files that no repository records (rule 3).

**State of microbe-quant, checked 2026-12-05.**
- HEAD is `23bdd4b` (2026-11-18 22:16).
- `src/`, `configs/` and `scripts/` are clean. Only `notebooks/14_external_validation_tx.ipynb` has uncommitted
  changes, and it is not vendored.

## Decision 1 — vendor the forecasting core verbatim

**Source.** The files are extracted from commit `23bdd4b` with `git archive 23bdd4b <paths> | tar -x`, never from
the working tree.

**Target.** `third_party/microbe_quant/`, keeping the upstream layout. `config.py` sets
`PROJECT_ROOT = Path(__file__).resolve().parents[2]`, so this layout makes the package resolve its own
`configs/` and `outputs/` with no edit.

**Scope.** This is the import closure of the stages that produce the paper's Module A numbers, computed from the
`from microbe_quant…` statements:

| Kind | Files |
|---|---|
| Package (18 files, 2–135 lines each) | `src/microbe_quant/{__init__,cli,config}.py`; `data/{__init__,dataset,io,texas}.py`; `evaluation/{__init__,inference,metrics,rolling,strata}.py`; `models/{__init__,benchmarks,components,count_state_space,ensemble}.py` |
| Stages | `scripts/01_build_dataset.py`, `02_backtest_classical.py`, `03_backtest_count_model.py`, `05_evaluate.py`, `12_external_validation_tx.py` |
| Configs | `configs/default.yaml`, `configs/texas.yaml` |
| Tests | `tests/test_models.py`, `tests/test_texas.py`, `tests/test_regression.py` (the last skips without its fixtures) |
| Metadata | `pyproject.toml` (dependency floor; not installed) |

**Manifest.** `third_party/microbe_quant/VENDOR.md` records:
- the source path, commit, commit date and the exact `git archive` command;
- the SHA-256 of every vendored file;
- a check that each hash equals `git show 23bdd4b:<path> | sha256sum`.

**Excluded.**
- The `forecasting/` snapshot package.
- The noise, traits, comovement, environment, robustness and v1-review modules, with their stages 06–11.
- Stage 04 and the AutoARIMA / TimesFM workers, environments and jobs.
- `data/frozen/` fixtures, `jobs/`, `Makefile`, and all notebooks, including `notebooks/14`.

**Not integrated.** `ridge_combo` and the S+D intervals do not import `microbe_quant`. PLN is not added to Module B.

## Decision 2 — third-party read-only exception (amends rule 7)

Text added to `docs/01_rules.md` on acceptance:

> **Exception: `third_party/`.** Code under `third_party/` is a verbatim copy of an external repository, recorded
> with its source commit and per-file SHA-256 in that folder's `VENDOR.md`. It is read-only here: it is never
> edited in this repository. A fix is made upstream and re-vendored with a new manifest, under a new ADR. Rule 7's
> line limit does not apply to it. Code written for this repository that calls it (runners, checks) follows all
> rules.

All 18 package files are currently under 200 lines (maximum 135), and so are the five stages (maximum 134). The
exception is still needed, so that a later re-vendor is never edited to fit the limit.

## Decision 3 — environment

microbe-quant requires Python ≥ 3.11 and numpy ≥ 2.0. Its `.venv` has Python 3.12.3, numpy 2.3.5, pandas 2.2.3,
scipy 1.16.3, h5py 3.16.0, pyarrow 26.0.1, PyYAML 6.0.3 and scikit-learn 1.7.2.

This repository's `wwdl` environment cannot run it: Python 3.10.16, numpy 1.26.4, pandas 2.0.3, no pyarrow
(`SiteSeries` writes parquet).

**Separate environment.**
- `.venv-mq/` (gitignored) holds Python 3.12.
- Its pins are in a committed `envs/mq-requirements.txt`, taken from `pip freeze` of the microbe-quant `.venv`.
- The stages run with `PYTHONPATH=third_party/microbe_quant/src`, and nothing is installed.
- The microbe-quant `.venv` itself is not reused: it holds an editable install of the upstream repository.

**Interface.** Only CSV files cross between the two environments. `wwdl` stays on 3.10.

## Decision 4 — archive the frozen reference outputs

Copied byte for byte into `experiments/mq_reference/tables/`, with a `PROVENANCE.md` giving the source path,
modification time, producing commit and SHA-256 of each file.

| Files | Written | Producing code |
|---|---|---|
| New Haven: `outputs/evaluation/{paired_vs_v1,scores,unit_tiers}.csv` | 2026-11-18 19:37 | the move-verify pipeline run at `9748cfa`. `0a48d45` differs from it only in `jobs/env.sh`. `paired_vs_v1.csv` SHA-256 `c206a9b4…6a2a` |
| TX: `outputs/external_validation_tx/{v1_vs_comparators,per_series_errors,tier_reduction,series}.csv`, `decision.json` | 2026-11-18 22:13 | the working tree committed 3 min later as `23bdd4b` |

**AutoARIMA (+17.90%) and TimesFM 3.0 (+6.57%) are not rerun.** Paper 1 cites them from the archived
`paired_vs_v1.csv`, labelled as frozen external benchmarks from `9748cfa`.
- Without stage 04, the vendored stage 05 writes `paired_vs_v1.csv` without those two rows.
- The other rows are unaffected. `paired_comparison` draws its block-bootstrap indices once from
  `default_rng(seed)` before looping over comparators (`evaluation/metrics.py`), and `Backtest.merge` requires
  identical origins and targets. The comparator list therefore changes neither the targets nor the resamples.

## Decision 5 — reproduction check (the only run)

**Run.**
- One sbatch job (partition day, account gerstein, BEGIN/END/FAIL mail) runs stages 01 → 02 → 03 → 05 (New Haven)
  and 12 (TX) in `.venv-mq`.
- Outputs go to `third_party/microbe_quant/outputs/` (gitignored).
- A repository-owned `scripts/check_mq_repro.py` compares them with `experiments/mq_reference/tables/`. Rows are
  matched on their keys: (comparator, subset, centering) for New Haven; (comparator, scope) and (series, model)
  for TX.
- It writes `experiments/mq_repro_v1/tables/repro_diff.csv` (max |diff| per file × column × class), a figure, and a
  `decision_readout.md`.

**Tolerance classes (fixed now).**

| Class | Quantities | Rule |
|---|---|---|
| 1. Deterministic point estimates | every model except PLN: per-series MSE / MAE, MSE and MAE reductions, tier reductions, date / cluster wins | max abs diff < 1e-10 |
| 2. LocalLevelPLN | every quantity involving the PLN model, which is fitted by Nelder–Mead | no gate: max abs and relative diffs are reported as they are, with any change in a reported sign or rounding |
| 3. Bootstrap intervals and p values | block-bootstrap CIs (New Haven), cluster-bootstrap CIs, one-sided p and Holm p (TX), non-PLN rows | max abs diff < 1e-10 against `mq_reference`; same seeds |

**Class 3 against the first TX run.** The first run is `experiments/v1_tx_validation/`, from the removed
notebook 05. That readout says the per-campaign intervals differ from microbe-quant by ≤ 0.0007, because each scope
now has its own bootstrap seed. Measured 2026-12-05 against microbe-quant's `outputs/external_validation_tx/`:

| Rows | Result |
|---|---|
| Point reductions and all pooled ("all 28 series") rows | identical |
| Per-campaign CI bounds, the 10 preregistered primary rows (5 comparators × 2 campaigns) | ≤ 0.00071 |
| Per-campaign CI bounds, all 30 rows | ≤ 0.0020 (10 of 30 exceed 0.0007; largest: Expanding mean 2022-23) |
| Per-campaign one-sided p | ≤ 0.015 |

The ≤ 0.0007 statement therefore holds for the primary rows only. On acceptance, that readout line is corrected to
these bounds. The ADR-005 decision uses pooled rows and is unchanged.

**If class 1 or 3 fails.**
- No paper number is changed.
- The cause is found and reported in the readout: the 3-minute gap between the TX outputs and `23bdd4b`, or the
  environment.
- Which numbers paper 1 cites is then decided by a new ADR.

**If all pass.** Module A numbers in paper 1 cite `experiments/mq_reference/tables/`, with
`experiments/mq_repro_v1/` as evidence that the vendored code at `23bdd4b` reproduces them.

## Order of work after acceptance

1. Archive `experiments/mq_reference/` (Decision 4), and commit.
2. Vendor the code, write `VENDOR.md`, add the rules exception and the `.gitignore` entries (Decisions 1–3), and
   commit.
3. Toy step: none, because nothing is learned. Instead, the vendored `test_models.py` and `test_texas.py` run in
   `.venv-mq` before the sbatch job.
4. Submit the reproduction job; write the readout, and a short notebook `14_mq_reproduction.ipynb` with the diff
   table and figure inline. Then update the outline's provenance lines.

## Out of scope

- Any edit to vendored code.
- Rerunning AutoARIMA or TimesFM.
- New Haven or TX analyses beyond the archived stages.
- Merging the two environments.
- Changes to microbe-quant itself; `notebooks/14` there is tidied by the project lead.
