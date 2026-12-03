# ADR-007: Close the deep-model route for TX whole-sample imputation; preregister a reduced-sampling (sentinel) simulation

Status: **accepted** 2026-12-03 by the project lead, before any code or result for Part B.

## Part A — Closing decision: no deep model for TX whole-sample imputation / nowcast

Evidence (all fold-internal, leakage-tested):

- `impute_v1a` (ADR-006 + 006a, commit 14cce4f): `ridge_combo` passes the linear gate 4/4. `gt_impute` fails the
  deep gate 0/4, gaining ≤ 0.15% over `ridge_combo` (`experiments/impute_v1a/real/tables/gates.csv`).
- `headroom_v3` (commit 1009e3e): after `ridge_combo`, all remaining structure is captured by a static shrunk
  multivariate-t low-rank covariance (`experiments/headroom_v3/tables/ladder.csv`):
  - shrunk low-rank covariance: +0.13–0.18 nats/genus over independent genera;
  - t tails: a further +0.03–0.07 nats/genus;
  - conditional factor mean or scale from other plants' same-week innovations: ≤ 0.0005 nats/genus;
  - heteroscedastic per-genus spread: +0.2–0.4% CRPS.

Decision: on these panels, the reference model for imputation and nowcast is `ridge_combo` + shrunk t low-rank
covariance. No deep model is preregistered for this task. Deep-learning work moves to separate questions (other
data or tasks), each with its own ADR.

## Part B — Reduced-sampling simulation

### Question

If a surveillance programme samples fewer plant-weeks, how well can the unsampled plant-weeks be reconstructed
from the sampled ones, and does the reconstruction stay calibrated? Two budget cuts are compared:

- fewer visits per plant;
- fewer plants.

### Data

The TX panels as in ADR-006. The main campaign is **2024**: 21 plants, 9 cities (4 with a single plant),
22 weeks.

- **Calibration window**: the first 10 weeks (`min_train`). Every observed cell in it is visible; it is the only
  data the methods are fitted on (see below).
- **Evaluation window**: weeks 11–22. Here a sampling scenario decides which observed cells are visible.
  Unsampled observed cells are the targets.
- The panel's real gaps stay gaps.
- 2022-23 (10 plants, 2 cities, 40 weeks; calibration = first 16 weeks) is used for the cadence scenarios only,
  because with two cities a sentinel choice is not meaningful.

### Scenarios (fixed before any result)

| Id | Budget | Rule |
|---|---|---|
| C50 | 50% of visits | Plants are split into two groups, balanced within each city (plants of a city alternate by plant code). Group 1 is sampled in even evaluation weeks, group 2 in odd weeks. |
| C33 | 33% of visits | Three groups in the same way, each sampled every third week. |
| P-sentinel | drop plants | In each multi-plant city, keep the plant with the most observed calibration weeks (ties: lowest code). All other plants of those cities get no visit in the evaluation window. Single-plant cities are kept. |
| P-random | drop plants | Drop the same number of plants as P-sentinel uniformly at random, 50 draws (seed 20261203), single-plant cities included. |

### Calibrate, then deploy (causal by construction)

Everything a method fits uses the **calibration window only**:

- the per (plant, genus) normalisation;
- the ridge weights;
- the t low-rank covariance and its α and ν.

The fitted model is then frozen and applied to the evaluation window, using only visible cells at weeks ≤ t.

The training targets come from replaying **the same scenario inside the calibration window**, treated as a
miniature deployment:

- **Warm-up half** (2024: weeks 1–5; 2022-23: weeks 1–8): fully visible. It plays the role of the calibration
  window. Every plant's normalisation statistics in the replay come from these weeks only, as in deployment.
  No leave-week-out is needed, because no target lies in them.
- **Replay half** (2024: weeks 6–10; 2022-23: weeks 9–16): the scenario's mask is applied, and the observed
  cells it hides are the pseudo targets.
  - **C50 / C33**: the group pattern, replayed once for every phase (2 or 3 phases). Each phase gives the same
    cell a different visibility, so a cell can appear as a target more than once.
  - **P-sentinel / P-random**: the dropped plants are hidden for the whole replay half. Each P-random draw
    replays its own dropped set.

Every pseudo target therefore has at least 5 (2024) or 8 (2022-23) weeks of fully observed history. Its own
history is thinned exactly as in deployment, and so are the same-week other plants (50% / 33% of plants in
C50 / C33).

Inner cross-validation for α and ν (the ridge λ stays 1.0, as in ADR-006) splits the pseudo targets by
(plant, week), so that repeats of one cell across phases stay in one split. The number of factors is K = min(20, ⌊n_inner_train / 4⌋).

For the deployment itself, the frozen model uses normalisation statistics from all observed calibration cells
(weeks 1–10 / 1–16). Predictions are back-transformed to CLR with those statistics.

### Tasks and estimators

The primary task is **nowcast**: estimate unsampled (p, t) from every visible cell at weeks ≤ t (ADR-006 task
B visibility). The secondary task is **retrospective**: use every visible cell of the evaluation window
(task A). The model is still fitted on the calibration window only.

Errors are in **CLR units**.

Estimators:

1. `carry`: the plant's last visible value.
2. `local_level`: as ADR-006, on the plant's own visible cells.
3. `state`: same-week mean of the visible plants.
4. **`ridge_combo`** (**primary**): ADR-006 features, weights fitted on the replayed calibration targets.
5. `offset_spatial` (P scenarios, reported next to the primary): the same-week city mean (else the state mean)
   of the visible plants, plus the plant's calibration mean offset from that spatial mean.
6. Joint predictive: estimator 4 + shrunk t low-rank covariance (`wwdl.cond_joint`, K as above), fitted on the
   replayed calibration residuals.

### Metrics

- **Target-cell MSE**: over the unsampled observed cells × genera of the evaluation window.
- **Full-window reconstruction MSE**: over **all** observed cells × genera of the evaluation window. Sampled
  cells count with error 0. All scenarios share this denominator (2024: every observed cell of the 21 plants ×
  12 weeks), so different budgets and target sets are comparable.
- **Skill**: 1 − MSE / MSE(ref), with ref = `local_level` for rule 1 and `carry` also reported.
- **Calibration**: 80% / 95% central intervals from the joint model's **marginal t quantiles** (ν, marginal
  variance v_g, back-transformed to CLR), pooled over target cells × genera. NLL per genus of the joint
  predictive.
- **Uncertainty**: plant-cluster bootstrap over all plants of the panel (2,000 draws). For P-random, every
  statistic is averaged over the 50 draws before the comparison.
- **Public-health panel**: the human-virus genera present in both campaigns, fixed now:
  - Mastadenovirus, Rotavirus, Enterovirus, Norovirus, Bocaparvovirus;
  - Alphapolyomavirus, Betapolyomavirus, Mamastrovirus;
  - Betacoronavirus, Sapovirus.

  For each plant × genus, the reconstructed trajectory (visible values + nowcast of unsampled weeks) is compared
  with the fully observed one. Measures: Pearson correlation, absolute error of the peak week, relative error of
  the area under the curve. These are reported descriptively, with bootstrap intervals; they are not gated.

### Decision rules

Per scenario, nowcast task, estimator `ridge_combo`:

1. **Spatial borrowing pays** if target-cell skill vs `local_level` > 0.03 with CI lower bound > 0.
2. **Calibrated** if 80% coverage is within [0.75, 0.85] and 95% coverage within [0.92, 0.98].
   - Note: in `headroom_v3` the marginal t 80% coverage was already 0.83–0.84, so this bound is tight on purpose.
3. **Sentinel choice matters** if P-sentinel full-window MSE is lower than the mean over P-random draws, with the
   bootstrap CI of the ratio excluding 1.
4. **Cadence vs plants**: compare the full-window MSE of C50 and P-sentinel (CI of the ratio). The lower one is
   the better use of budget. The budgets are close but not equal (2024: 50% of visits vs 9/21 = 43% of plants),
   and the actual visited fraction is reported with the result.

A rule that fails is reported as a failure. The thresholds are not changed after results exist.

### Leakage tests (before any real run)

- Corrupting unsampled target cells does not change any prediction.
- For nowcast, corrupting every cell after week t (calibration fit included) does not change predictions at t.
- Corrupting any evaluation-window cell does not change the fitted normalisation, ridge weights or covariance.

### Toy check (mechanism)

On `toy_panel` `both` (planted city / state signal), C50 nowcast: `ridge_combo` beats `local_level`. On `null`,
`ridge_combo` is within 0.01 of `local_level`. If this fails, the real step does not run.

### Limits stated in advance

- 2024 has 12 evaluation weeks: C33 gives each plant 4 sampled weeks, and the trajectory measures are noisy.
- Fitting on 10 calibration weeks (2024) gives far fewer pseudo targets than ADR-006: about 100 for C50
  (2 phases), about 150 for C33 (3 phases) and about 60 for P-sentinel. The frozen weights do not adapt to later
  weeks.
- The replay has 5 masked weeks (2024), while deployment has 12. Staleness beyond 5 weeks in the P scenarios is
  extrapolated.
- In ADR-006 / impute_v1a and headroom_v3, task B training targets were not filtered by `nowcast_ok`. Here the
  warm-up half guarantees the history instead.
- The scenarios simulate visit schedules on existing samples. They do not model cost, turnaround or failed runs.

### Out of scope (separate ADRs)

- Count-aware temporal layer (`LocalLevelPLN` with an RTS smoother; needs `Panel.counts` / `depth`).
- Sample-level QC from the t factor decomposition.
- Taxon-group spatial synchrony within abundance tiers.

## Outputs

- `experiments/sentinel_v1/{toy,real}/`: config, tables, figures, `decision_readout.md`.
- `notebooks/08_sentinel_v1.ipynb`.
- CPU SLURM jobs with mail.
