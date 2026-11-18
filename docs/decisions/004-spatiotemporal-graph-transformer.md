# ADR-004: Spatio-temporal graph transformer on the TX plant panels (`gt_v1`)

Status: **accepted** 2026-11-18 by the project lead, before any code or result.
(ADR-003 was withdrawn; its number is not reused.)

## Question

Can a deep model that is shared across all plants and genera (1) learn **temporal patterns** within
series that per-series linear models cannot exploit, and/or (2) use **cross-plant structure**
non-linearly, so that it beats EWMA on the TX data? And what dynamics does it learn?

## Context

baseline_v2 (ADR-002) found no model beating EWMA; cross-plant information was worth 1–3% to a linear
model. The literature (docs/03) reports no deep model beating naive baselines at this data size. The
expected outcome is a tie with EWMA; the experiment is designed so that a tie, a loss or a win are all
interpretable, and so that what the model learns can be inspected.

## Data and protocol

Exactly as baseline_v2 (ADR-002): TX plant × week panels per campaign (2022–23: 10 plants × 40 weeks;
2024: 21 plants × 22 weeks), same genus sets, same z-scoring on the training window, forward-filled
inputs, targets only at observed plant-weeks, rolling origins (`min_train` 16 / 10), h ∈ {1, 2, 4}.

## Model

One graph per (origin, genus); nodes = usable plants of the campaign.

1. **Node input**: the last L = 12 weeks of the plant's z-scored CLR (zero-padded before its first week),
   an observed/forward-filled flag per week, and the plant's EWMA level at the origin.
2. **Temporal encoder** (per node, shared): linear embedding per week + learned lag position embedding,
   1 self-attention layer over the 12 weeks (d = 32, 4 heads), pooled to one node vector.
3. **Spatial encoder** (across nodes): 1 self-attention layer over plants with an additive attention bias
   per head: w₁·[same city] + w₂·exp(−distance / 100 km). Plant coordinates: ENA `lat/lon` of the 2024
   runs (2022–23 runs carry the city centre only).
4. **Embeddings**: learned plant embedding (d = 8). Variant (iv) adds a taxonomy embedding of the genus
   = sum of learned embeddings of its phylum, class, order, family and genus (genus-level ids only for
   genera seen in training).
5. **Heads**: mean of the residual (target − EWMA) for the point forecast, and quantiles 0.1 / 0.5 / 0.9.
   Loss = MSE(mean) + pinball(quantiles). Forecast = EWMA + predicted mean residual.
6. Size ≈ 20–30k parameters. AdamW, lr 1e-3, weight decay 1e-2, dropout 0.1, batch 256 graphs.

**Variants (ablation ladder)**

| id | temporal | spatial attention | graph bias | taxonomy |
|---|---|---|---|---|
| `gt_temporal` | ✓ | – | – | – |
| `gt_spatial` | ✓ | ✓ | – | – |
| `gt_graph` | ✓ | ✓ | ✓ | – |
| `gt_graph_tax` | ✓ | ✓ | ✓ | ✓ |

## Training per outer origin (no leakage)

For outer origin o and horizon h, training graphs come from inner origins o′ with target week
o′ + h − 1 ≤ o − 1, built from the history before o only (z-scores fitted on weeks < o). The latest
inner origin is held out for early stopping (max 60 epochs, patience 8). 5 seeds per variant; the
forecast is the mean over seeds. The model is refit at every outer origin.
Control: `gt_graph` refit on a time-shuffled history (`shuffle__gt_graph`).

## Step 1 — toy validation (gate before real data)

Synthetic panels with the shape of TX 2022–23 (10 plants in 2 cities, 40 weeks, 300 genera, 15% missing
weeks) and observation noise set so that persistence is ~40% worse than EWMA (as measured on NHV and TX).
Four settings: **null** (level + noise only), **temporal** (latent AR(2) with a ~6-week oscillation),
**cross** (city shock that one leader plant receives at t and the others at t + 1), **both**.
Each setting has an oracle forecast that knows the generating process.

Gates (all at h = 1, mean over 3 toy seeds):
- (T1) In every setting with signal, the best variant reaches ≥ 50% of the oracle's skill vs EWMA.
- (T2) In `null`, no variant beats EWMA by more than 0.01, and none is worse by more than 0.05.
- (T3) In `temporal`, the model's impulse response (section "Analysis") correlates r ≥ 0.8 with the true one.
- (T4) In `cross`, a spatial variant beats `gt_temporal` and `cross_ar1` is beaten or matched (≥ −0.01).
If a gate fails, the real-data step does not run; a new ADR explains the failure.

## Step 2 — real data decision rule (h = 1, per campaign, all genera)

Signal for a variant if (a) skill vs `ewma` > 0.05 with block-bootstrap 95% CI lower bound > 0,
(b) wins on ≥ 70% of origins vs `ewma`, (c) `shuffle__gt_graph` within ± 0.05 of `train_mean`
(for `gt_graph` only), and (d) skill vs `shrunk_ewma` (best ADR-002 model) has CI lower bound > 0.
Secondary (not part of the decision): pinball loss and 80% interval coverage (q0.1–q0.9) vs EWMA with
historical-innovation intervals; h = 2, 4.

## Analysis of what is learned (reported regardless of outcome)

- **Impulse response**: feed a series that is 0 for 11 weeks and +1 at the last week (and variants with
  the impulse at lags 1–6), read the predicted residual for h = 1, 2, 4 → the model's implied dynamics,
  compared with EWMA's implied response.
- **Temporal attention** weights over lags, averaged over genera, per campaign.
- **Spatial attention** between plants (same city vs other) and the learned graph-bias weights.
- Per-genus skill vs EWMA by abundance tercile; forecast trajectories for the ADR-002 plant × genus panel.

## Outputs

`experiments/gt_v1/{toy/, real/}` with `config.yaml`, `predictions/`, `tables/`, `decision_readout.md`;
notebook `notebooks/04_gt_v1.ipynb` (analysis + figures inline). SLURM GPU jobs with e-mail notification.
