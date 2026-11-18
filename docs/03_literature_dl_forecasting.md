# Literature: forecasting microbial communities and short noisy series (review of 2026-11-18)

Scope: what the literature says about forecasting genus-level wastewater / microbial community
composition from many short (≤ 43 points), noisy, weekly series, and which models and baselines a
credible study needs. Sources were found by web search; several 2026 items (NeurIPS posters, a
medRxiv preprint) were read at abstract level only and are marked as such. Treat them as leads,
not settled evidence.

## Main finding

No published study found shows a deep model beating a naive baseline (last value, moving average,
EWMA) for microbial community forecasting under a time-ordered evaluation. The two most-cited deep
microbiome forecasting papers report no naive baseline at all. Where naive or simple models were
included (ecology, wastewater viral load, influenza), they are usually the hardest to beat on short,
noisy series. Our baseline_v1 result (`experiments/baseline_v1/decision_readout.md`) is consistent with this.

## Key papers

| # | Paper | Data | Model | Naive baseline? | Protocol | Result / credibility |
|---|---|---|---|---|---|---|
| 1 | Andersen, Zhao et al. 2025, *Nat Commun* 16:9124, [PMC12521489](https://pmc.ncbi.nlm.nih.gov/articles/PMC12521489/) | 24 Danish activated-sludge plants, 92–344 samples per plant (~10-day), top-200 ASVs | GNN + temporal conv, one model per plant | **No** (only "better than LSTM") | chronological 80/5/15 | Bray-Curtis 0.147; authors say whole-community prediction unreliable, no transfer between plants. 3–10× more points per series than ours |
| 2 | Dörr, Imangaliyev et al. 2025, *Sci Rep*, [doi](https://www.nature.com/articles/s41598-025-01781-x) | gut (4 people) + wastewater (monthly / ~1 yr weekly) | LSTM, GRU, RF | **No** (only VARMA) | 80/20, validation unclear | Abstract says LSTM best; own tables show RF beating LSTM on wastewater |
| 3 | Delogu … Wilmes 2023, *Nat Ecol Evol* 8:32, [PMC10781640](https://pmc.ncbi.nlm.nih.gov/articles/PMC10781640/) | 1 plant, 51 weekly multi-omic samples | SVD → ARIMA/Prophet/NNETAR + env | **No** | selection by training RMSE | Poor test fit for 10/17 signals; closest analogue to our size; effectively negative |
| 4 | Gibson et al. 2025, *Nat Microbiol* (MDSINE2), [PMC12488492](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12488492/) | gnotobiotic mice, dense + perturbations | Bayesian gLV | other dynamical methods | held-out subjects | Independent benchmark (Sankaran & Jeganathan 2023, [arXiv 2306.06364](https://arxiv.org/pdf/2306.06364)) found it worse than fido/mbtransfer |
| 5 | Joseph et al. 2020, *PLoS Comput Biol* (cLV), [PMC7325845](https://pmc.ncbi.nlm.nih.gov/articles/PMC7325845) | gut / mouse | compositional LV in ALR space | linear log-ratio model | held-out trajectories | principled compositional dynamical baseline |
| 6 | Ji et al. 2020, *Nat Microbiol* 5:768, [PMC7410486](https://pmc.ncbi.nlm.nih.gov/articles/PMC7410486) | 4 people, 1 yr daily | stochastic logistic / macroecology | n/a | n/a | fluctuations ≈ noise around a carrying capacity → explains why a shrunk local mean is the best point forecast |
| 7 | Ward, Holmes et al. 2014, *Oikos* 123:652, [pdf](https://eeholmes.github.io/publications/Wardetal2014.pdf) | 2,379 short noisy population series | 49 models | yes | out-of-sample | complex models worse except for cyclic series; hierarchical pooling reduces but does not remove the penalty |
| 8 | Montero-Manso & Hyndman 2021, *IJF* 37:1632, [arXiv 2008.00444](https://arxiv.org/abs/2008.00444) | theory + M competitions | local vs global | yes | holdout | simple *global linear* AR models are competitive → pool across plants with linear models first |
| 9 | Makridakis et al. 2020, M4, *IJF* | 100k series | ML/NN vs statistical | Naive2 | holdout | pure ML/NN worse than ETS/ARIMA combinations; winner was a hybrid (ES-RNN) |
| 10 | Zeng et al. 2023, AAAI, [arXiv 2205.13504](https://arxiv.org/abs/2205.13504) | long-horizon benchmarks | DLinear vs Transformers | linear | chronological | one linear layer beats most Transformers |
| 11 | Ansari et al. 2024, Chronos, TMLR, [arXiv 2403.07815](https://arxiv.org/html/2403.07815v3); Chronos-2 2025, [arXiv 2510.15821](https://arxiv.org/abs/2510.15821v1) | 42 benchmarks | pretrained foundation models; Chronos-2 takes covariates in context | seasonal naive | zero-shot | strong on long regular series; little evidence at 20–40 points |
| 12 | Wang, Li, Perra 2026, medRxiv (abstract + full text), [link](https://www.medrxiv.org/content/10.64898/2026.05.11.26352889v1.full) | weekly ILI, 9 countries, < 30 points/season | naive, ARIMA, SEIR, LSTM/DLinear, TabPFN-TS | **yes** | rolling origin, 1–4 wk | trained DL often failed to beat naive at 4 wk; zero-shot TabPFN-TS beat naive in 8/9. Preprint |
| 13 | Wei 2026, NeurIPS WiML poster (abstract only), [link](https://neurips.cc/virtual/2026/163823) | weekly SARS-CoV-2 wastewater, 1 site | persistence, EWMA, RF, XGB, LSTM, GRU | yes | 5 origins | **EWMA best**; best learned model ~13% worse; LSTM/GRU unstable over seeds |
| 14 | Alhassan, Chowell et al. 2025, [arXiv 2512.01074](https://arxiv.org/html/2512.01074v2) | CDC NWSS, weekly 2022–24 | ensembles, ARIMA, GAM, Prophet | **no** (vs linear regression) | rolling origin | 40–55% better than linear regression; weak reference |
| 15 | Li … van Loosdrecht 2023, *Nat Commun* 14:4548, [PMC10382499](https://pmc.ncbi.nlm.nih.gov/articles/PMC10382499/) | 159 US counties | RF / LSTM | **no** | **random split over counties and time** | leakage red flag, typical of wastewater ML |

Also: MicroCastBench (Sergeev … Rätsch, NeurIPS 2026 poster, abstract only): mechanistic priors win
for small cohorts / short trajectories; meta-learning wins with more data. NEON forecasting challenge:
day-of-year mean null models were hardest to beat (Wheeler et al. 2024).

## Implications for this project

1. **Short noisy series favour low-complexity models.** Pooling across sites helps, but mainly through
   *global linear* or hierarchical-shrinkage models (#7, #8, #9), not pure deep models.
2. **The minimal pooling model to beat** is a hierarchically shrunk mean (plant level shrunk toward the
   city / panel genus mean, empirical Bayes), plus a global pooled linear AR.
3. **Zero-shot foundation models are the only deep family that plausibly fits this regime**, because
   nothing is trained: Chronos-Bolt / Chronos-2 (Apache-2.0; Chronos-2 can take other plants as
   in-context covariates), TimesFM 2.x (Apache-2.0), TabPFN-TS (check licence). Expect at best parity
   with EWMA. TimeGPT is a closed API and would send data off-site: excluded.
4. **If anything is trained**: one global model over all plant × genus series (DLinear / N-HiTS /
   ES-RNN-style hybrid), predicting the *residual from EWMA*. Transformers, graph/delay attention and
   VAEs are not supported by any evidence at this data size.
5. **Compositional**: no validated neural forecaster with a Dirichlet/multinomial output was found.
   Principled statistical options: multinomial logistic-normal DLMs (MALLARD / `fido`, R), cLV.
   Score in CLR space and after back-transform (Aitchison, Bray–Curtis).
6. **Evaluation red flags to avoid** (Hewamalage, Bergmeir & Bandara 2023, *Data Min Knowl Discov*):
   no naive baseline; random splits; tuning on test origins; abstracts contradicting tables;
   community Bray–Curtis without the persistence Bray–Curtis between consecutive samples as reference.
   Use rolling origins, skill relative to naive/EWMA, and bootstrap or Diebold–Mariano tests across origins and plants.
