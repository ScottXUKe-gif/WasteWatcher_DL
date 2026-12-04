# ADR-012: Paper-1 applications — (A) sample QC by factor decomposition; (C) abundance-stratified synchrony by taxon group

Status: **accepted** 2026-12-04 by the project lead. Descriptive applications of models already fitted under ADR-006 / 006a and
headroom_v3. No method is adopted or replaced. Every comparison and threshold below is fixed before any result.

## A. Sample-level QC: shared-factor vs idiosyncratic deviation

### Context

headroom_v3 found one large structure after `ridge_combo`: a static, heavy-tailed, low-rank co-variation of the
genera within a plant-week. Its factor scores jump from week to week and are not shared by the other plants that
week. The readout's reading was "sample processing (extraction, depth, dilution) rather than shared community
dynamics". That reading has not been tested. A tests it and turns the decomposition into a QC score.

### Decomposition (exact)

**Residuals.** For each hidden cell of the impute_v1a folds (task A; each cell appears in one fold's test set at most; coverage of the panel is reported):
- e is the out-of-fold `ridge_combo` residual (z scale);
- Σ = W Wᵀ + D is the shrunk low-rank covariance fitted inside the fold on its pseudo targets, with K, α and ν chosen
  as in headroom_v3.

**Decomposition.** With M = I + Wᵀ D⁻¹ W, the factor score is f̂ = M⁻¹ Wᵀ D⁻¹ e and the remainder is r = e − W f̂. Then:

  eᵀ Σ⁻¹ e = f̂ᵀ f̂ + rᵀ D⁻¹ r = δ²_∥ + δ²_⊥

- δ²_∥ is the shared-factor deviation;
- δ²_⊥ is the genus-specific deviation.

**Normalisation.** Each part is divided by its expectation under the fitted Gaussian:
- E δ²_∥ = K − tr(M⁻¹);
- E δ²_⊥ = G − K + tr(M⁻¹).

### Technical covariates (per cell, from the raw counts summed over the cell's samples)

1. log₁₀ total reads (depth);
2. the fraction of panel genera with zero count;
3. the read share of viruses;
4. the read share of Eukaryota.

Each covariate is **centred within plant** (cell minus the plant's median), so plant-level differences are not
read as sample-level effects.

### Analysis (both campaigns)

1. **Association.** Spearman ρ between each normalised part (δ²_∥, δ²_⊥) and each centred covariate, using
   |centred covariate| for depth and the shares. Plant-cluster bootstrap 95% CI (2,000 draws).
2. **Factor scores.** Spearman ρ of the first 3 factor scores (signed) with each signed, centred covariate, with
   the same CI.
   - Each fold fits its own W, whose column signs are arbitrary. Before pooling, column j of fold k is multiplied by
     sign(W_k[:, j] · W_0[:, j]).
   - |cos(W_k[:, j], W_0[:, j])| is reported for each fold. If it is below 0.5 in any fold, the factor is not
     matched across folds, and its ρ is reported per fold only.
3. **Flags.** Cells with eᵀΣ⁻¹e / G > ((ν − 2) / ν) · F₀.₉₉(G, ν), the multivariate-t reference with the fold's ν.
   Σ is the t covariance, so the t scale matrix is ((ν − 2) / ν) Σ, which gives the factor (ν − 2) / ν.
   - If ν = ∞, the reference is χ²_G / G.
   - Each flagged cell is listed with δ²_∥, δ²_⊥, its covariates and its sample IDs. This is
   descriptive; there is no downweighting test.

### Reading rule (fixed now)

- **Technical shared factor.** δ²_∥ has |ρ| ≥ 0.2 with CI excluding 0 for at least one covariate in **both**
  campaigns.
- **Specific to the factor.** The same covariate's |ρ| with δ²_⊥ is smaller than with δ²_∥ in both campaigns.
- If neither holds, paper 1 reports that the shared factor is not explained by the available technical covariates.

### Toy check (before real data)

Synthetic residuals e = W f + noise with known W, d (K = 5, G = 300, 400 cells).
- The first factor is driven by a planted "depth deviation" covariate, f₁ = 1.5 · x + N(0, 1). The other factors
  and the noise are independent of x.

| Requirement |
|---|
| The decomposition identity holds to 1e-8 |
| Spearman ρ(δ²_∥, \|x\|) ≥ 0.3 |
| \|ρ(δ²_⊥, \|x\|)\| ≤ 0.1 |
| \|ρ(f̂₁, x)\| ≥ 0.6 |

W and D are fitted with the same `fit_lowrank` routine, not given as truth.

## C. Abundance-stratified spatial-borrowing spectrum by taxon group

### Question

Which taxon groups gain most from cross-plant borrowing? Abundance (signal-to-noise) is held fixed.

### Measure

**Borrowing gain.** For each genus g and campaign, from the local impute_v1a fold predictions (gitignored `.npz`, reproducible with the committed `scripts/run_impute.py` and config) (task B, all 5
folds pooled):

  b_g = 1 − SSE(`ridge_combo`) / SSE(`local_level`)

- `ridge_combo` uses the city and state means;
- `local_level` uses the plant only.

**Tier.** Each genus's abundance quintile comes from its mean CLR over the observed cells of the panel, as in
impute_v1a's `tier_skill`.

### Groups (fixed now)

| Group | Rule |
|---|---|
| Bacteria | domain Bacteria |
| Archaea | domain Archaea |
| Eukaryota | domain Eukaryota |
| Phage | viral class in {Caudoviricetes, Leviviricetes, Microviricetes, Faserviricetes, Tectiliviricetes, Vidaverviricetes} |
| Human-virus panel | the 10 ADR-007 genera (descriptive only: too few for strata) |
| Other virus | every other virus, mostly eukaryote-infecting (plant, insect, vertebrate) |

### Analysis

1. **Within each quintile:** the mean b_g per group, with a genus bootstrap CI (2,000 draws).
2. **Stratified difference vs Bacteria**, for Phage, Other virus, Archaea and Eukaryota:

   Δ = Σ_q w_q (mean b_g of the group in q − mean b_g of Bacteria in q)

   - w_q is proportional to the group's genus count in quintile q.
   - The bootstrap resamples genera within each quintile and group.
3. **Human-virus panel:** b_g per genus, with its quintile and the quintile's Bacteria mean.

### Reading rule (fixed now)

- A group **differs from Bacteria** if the stratified Δ has a CI excluding 0 in **both** campaigns, with the same
  sign.
- Otherwise the difference is not established.

**Limit.** Genera are not independent: they share plants, weeks and samples. The genus bootstrap therefore treats
genus-level noise as independent and understates uncertainty. This is reported with the result.

### Toy check

None. C uses no new model: it re-reads committed out-of-fold predictions. A unit test checks the group
assignment against the fixed class list and the stratified-difference arithmetic on a hand-made table.

## Leakage

- **A** uses only out-of-fold residuals and fold-internal covariance fits (ADR-006a). The covariates are not model
  inputs.
- **C** uses only out-of-fold predictions. Neither application feeds anything back into a model.

## Outputs

- `experiments/qc_decomp_v1/{toy,real}/` and `experiments/synchrony_v1/`, each with tables, figures and a
  decision_readout.md.
- Notebook `13_applications_qc_synchrony.ipynb`, with the analysis inline.

## Out of scope

- Downweighting flagged samples.
- Any change to the point or interval model.
- External cohorts.
