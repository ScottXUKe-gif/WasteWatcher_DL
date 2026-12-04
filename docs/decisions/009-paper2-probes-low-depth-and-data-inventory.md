# ADR-009: Paper-2 probes — low-depth reconstruction (A) and longitudinal data inventory (B)

Status: **accepted** 2026-12-04 by the project lead.

## Why

ADR-007 closed the deep-model route for TX imputation and nowcast. After `ridge_combo` and a static shrunk t
low-rank covariance, nothing was left to learn (headroom_v3, impute_v1a). Paper 2 (deep learning) needs a task
or a data volume where a nonlinear model has room. Two cheap probes decide whether such a paper is worth a
separate repository:

- **A. Low-depth reconstruction.** Recover a sample's full-depth genus profile from a shallow subsample of its
  own reads, using what other samples teach about genus co-variation.
  - This is a within-sample, cross-sectional task. The TX data hold no learnable temporal signal beyond
    ridge, but they may hold nonlinear compositional structure.
  - It is also practical: shallower sequencing is the cost lever of a surveillance programme.
- **B. Data inventory.** How many plant-level longitudinal samples exist publicly, by protocol class?

No result of either probe is known. A builds on `data/processed/tx_genus_counts.npz` (826 samples × 4,448
genera, raw counts; genus-assigned reads per sample: minimum 2.01M, 5th–95th percentile 5.9M–46.8M; 25 plants, the
10 plants of 2022-23 all reappear in 2024). B uses ENA run metadata
only.

## Probe A — low-depth reconstruction

### Data and task

- **Samples.** All 826 TX samples (both campaigns), one row per sequenced sample. Every sample has
  ≥ 2.01M genus-assigned reads, so N ≥ 2D holds at every depth below; a sample with N < 2D would be skipped at
  that depth.
- **Thinning.**
  - Each sample's counts over all 4,448 genera are binomially thinned to a total depth of
    D ∈ {10⁴, 10⁵, 10⁶} reads, with a stored seed per (sample, D).
  - Only then is the genus set applied (below) and the CLR taken, as in a real shallow run.
- **Genus set.** Genera present in ≥ 50% of the training fold's full-depth samples.
- **Inputs and target.**
  - Input: the thinned CLR, using the adaptive pseudocount of `wwdl.transform.clr_transform`, plus log D and
    campaign.
  - Target: the full-depth CLR.
- **Folds.** 5 folds grouped by plant, so no plant appears in both training and test. The 10 plants present in
  both campaigns keep all their samples in one fold. Folds are balanced so that every training set holds samples
  of both campaigns.
- **Training.** Every model is fitted on training-fold samples only.

### Models

All models see the same inputs: thinned CLR, log D and campaign. No model sees plant identity.

| Id | Model |
|---|---|
| `naive` | Thinned CLR as the estimate (floor). |
| `lin_ridge` | Per-depth multi-output ridge from the thinned CLR (plus a campaign indicator and an intercept) to the full-depth CLR. Dual form; λ by inner CV over training plants. This is the best linear map from the inputs. It corrects, from data: the mean shift caused by zeros in the CLR row mean, the slope compression at the zero floor, the correlated CLR noise, and every linear cross-genus covariance. |
| `lin_ridge_z` (**primary linear baseline**) | `lin_ridge` with one more input per genus: the indicator that the thinned count is 0. This captures the one-dimensional kink of log(count + pseudocount) at zero. A gain of the MLP over it is therefore not just a fix of that kink. |
| `mlp` | Residual MLP anchored on `lin_ridge_z`: prediction = `lin_ridge_z` + g · f(x), with g a learned scalar gate initialised at 0. f has 2 hidden layers of 512, GELU and dropout 0.1, with the same inputs. Untrained, it equals the linear baseline. Training details below. |

`mlp` training:

- inputs are thinned afresh every epoch, with D drawn log-uniformly over [5 × 10³, 2 × 10⁶] so that the test
  depths sit inside the training range;
- `lin_ridge_z` is refitted per depth draw, through its closed form on the training fold;
- early stopping on a held-out 10% of training plants;
- 3 seeds averaged.

The `naive` and `lin_ridge` rows are reported for context. The decision uses `lin_ridge_z`.

### Metrics

- **MSE in CLR units over all genera** (primary), per depth.
- **The 10 virus genera of ADR-007** (the public-health panel), reported separately per depth.
- **Abundance quintiles**, from training-fold mean CLR.
- **Depth / batch control.** The MLP-vs-linear gain is decomposed onto the top-k (k = 1, 3) principal
  directions of the out-of-fold residuals of `lin_ridge_z`, from inner folds over the training plants. The share of the MSE gain inside that subspace is
  reported. A gain that sits mostly in the top directions is a recovered sample-level depth or batch effect,
  not genus-level structure.
- **Uncertainty.** Plant-cluster bootstrap, 2,000 draws.

### Decision rule (per depth)

The **nonlinear model is useful** if `mlp` skill vs `lin_ridge_z` (1 − MSE ratio, all genera) is > 0.03, with
bootstrap CI lower bound > 0, at at least one depth. The share of that gain inside the top-3 residual
directions must also be < 50%.

If no depth passes, the conclusion is that the linear factor model is enough for low-depth reconstruction on
these data. The virus-panel result is reported either way. It is not gated.

### Toy check (before real data)

A synthetic count generator gives samples whose latent log-abundances come from:

- (i) a linear-Gaussian low-rank model;
- (ii) the same model plus a nonlinear component: a two-state switch per sample that turns a block of 30
  genera on or off. This is the kind of structure a linear model averages over.

Multinomial sampling at a full depth of 2 × 10⁷ follows, then the same thinning and pipeline.

| Toy | Requirement |
|---|---|
| (i) linear | `mlp` within 0.01 of `lin_ridge_z` at every depth. Multinomial thinning of a linear latent still has the zero kink; `lin_ridge_z` covers it |
| (ii) nonlinear | `mlp` skill vs `lin_ridge_z` > 0.03 at 10⁵ |

If either fails, the real step does not run.

### Leakage tests

- Test-fold samples never enter: the genus set, ridge weights or λ, the MLP weights, early stopping or the
  residual directions.
- Corrupting a test sample's full-depth counts does not change its prediction. The prediction sees only the
  thinned counts, which are drawn before the corruption from a stored seed.

### Limits stated in advance

- The full-depth profile is itself a sample at 6–47M reads, not the truth. Errors for rare genera include its
  own sampling noise.
- Thinning simulates shallower sequencing of the same library. It does not model library-preparation
  differences.
- 826 samples from 25 plants is small for a deep model. A negative result here does not rule out a gain at
  pretraining scale; that is what probe B sizes.

## Probe B — longitudinal data inventory (metadata only)

The survey of 2026-11-18 (`docs/04_data_survey_pretraining.md`, `data/external/ena_survey/`) counted
community-type wastewater runs in ENA. It did not classify the site-level longitudinal structure by protocol.
This probe adds that, from ENA run metadata only. No reads are downloaded.

### Steps

1. **Protocol class.** Each run is assigned one class from `library_strategy` / `library_selection` /
   `library_source`:
   - viral hybrid capture;
   - shotgun DNA (RANDOM, genomic);
   - shotgun RNA (transcriptomic);
   - other / amplicon (excluded).
2. **Site.** Taken from sample metadata where present: `sample_title`, `lat` / `lon`, BioSample attributes. A
   series is (study, site) with a stated site key.
3. **Longitudinal series.** A series counts if it has ≥ 20 distinct collection dates. A study counts as
   multi-site longitudinal if it has ≥ 3 such series.

### Outputs

`experiments/data_inventory_v1/`:

- `series.csv`: study, site, protocol class, dates, span, median gap, median reads;
- `summary.csv`: per protocol class, the number of studies, series and samples, and the median series length;
- a figure of series length vs number of sites per study, coloured by protocol.

Site keys that had to be inferred, and are not stated, are flagged.

### Decision rule

Probe B sets the data plan of paper 2. It is not a pass / fail.

- **Protocol-matched plan.** Chosen if viral hybrid capture has ≥ 1,000 samples in multi-site longitudinal
  series from ≥ 2 studies other than ours. Paper 2 then pretrains on capture data only.
- **Cross-protocol plan.** Otherwise. Paper 2 pretrains on shotgun DNA with protocol as explicit conditioning and
  whole-study held-out validation (`docs/04`, point 3).

RNA is excluded either way. This follows ADR-003's withdrawal: RNA is too different from our DNA capture data.

## After the probes

Paper 2 gets its own repository and ADR series only if:

- probe A's nonlinear rule passes at some depth, or
- probe B finds enough longitudinal volume for a pretraining-scale study.

If neither, the deep-learning question moves to the low-depth task at pretraining scale, using probe B's data
plan, with a new ADR. A null probe A on 826 samples does not close that.

## Outputs

- `experiments/lowdepth_v1/{toy,real}/`: config, tables, figures and decision_readout.md.
- `notebooks/10_lowdepth_v1.ipynb`.
- `experiments/data_inventory_v1/`, with its readout.
- SLURM jobs with e-mail notification.
