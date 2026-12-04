# sentinel_online_v1 — ADR-011 step 0 readout (real-data oracle headroom)

**Run.** SLURM 17083598, commit c566781 plus the real mode of `scripts/diag_online_oracle.py`. Source:
`design/oracle_beta_{2024,2022-23}.csv`; P-random is averaged over its 50 draws.

**What is measured.** The oracle refits the 7 `ridge_combo` weights β on the evaluation targets themselves
(non-causal, in-sample). Skill is 1 − MSE(oracle β) / MSE(frozen β) on the same target cells, task B.
- **CLR scale** (gated): the oracle is the SD²-weighted β, which is optimal for CLR MSE.
- **z scale**: reported for comparison.
- **2nd half**: β refitted on the second half of the evaluation weeks only.

## Stop rule (ADR-011): full-window CLR oracle skill ≥ 0.03 in ≥ 4 of 6 scenarios

| Campaign | Scenario | CLR, full | CLR, 2nd half | z, full | z, 2nd half | ≥ 0.03 |
|---|---|---|---|---|---|---|
| 2024 | C50 | 0.0507 | 0.0678 | 0.0593 | 0.0967 | yes |
| 2024 | C33 | 0.0539 | 0.0811 | 0.0648 | 0.1047 | yes |
| 2024 | P-sentinel | 0.0400 | 0.0583 | 0.0918 | 0.1404 | yes |
| 2024 | P-random (mean of 50; range 0.007–0.049) | 0.0210 | 0.0286 | 0.0359 | 0.0625 | no |
| 2022-23 | C50 | 0.0040 | 0.0046 | 0.0097 | 0.0148 | no |
| 2022-23 | C33 | 0.0125 | 0.0178 | 0.0174 | 0.0307 | no |

**3 of 6 scenarios reach 0.03. Under ADR-011, the online method (step 1) is not built.**

## Reading (descriptive)

1. **The two campaigns differ.**
   - **2022-23.** Even a perfect refit gains at most 1.3%, so the frozen weights are not stale.
   - **2024.** The upper bound is 4–5% over the window and 6–8% in the second half, so the frozen weights do go
     partly stale. This agrees with the 2024 coverage drop (0.932 → 0.873).
   - **Caveat on wording.** ADR-011 anticipated the sentence "the frozen linear weights are not the bottleneck".
     That holds for 2022-23 only. For 2024, paper 1 should state the bound rather than claim there is none.
2. **A level drift is visible in 2024** (z scale, β frozen → oracle, mean over
   scenarios). The intercept moves from about 0 to 0.03–0.12, positive in every scenario: in the evaluation
   window, targets sit above what the calibration-window normalisation and the features predict.
   - The weight shifts from prev / state to ewma / local_level. Those features are collinear. How the gain splits
     between the intercept and the re-mixing is not decomposed here.
   - A level drift relative to the calibration means is the case that ADR-011 explicitly left out of scope
     (online normalisation updates). It is not tested here.
3. **CLR vs z.** The z-scale bound is larger, up to 14% in P-sentinel's second half. z MSE weighs all genera
   equally and CLR MSE weighs them by SD², so the extra z gain must come from genera with small calibration SD.
4. **P-random spreads widely across draws** (0.007–0.049). How stale the model goes depends on which plants are
   dropped.

## For paper 1

- **Point model.** The frozen `ridge_combo` is kept.
- **Limit.** Weight staleness in 2024 is reported as a limit with this bound: at most 4–5% CLR MSE over the window,
  6–8% in the second half; ≤ 1.3% in 2022-23.
- **Intervals.** The interval-side remedy for the drift is `S` (ADR-008), which restores pooled coverage.
- **Open question.** Whether an online level update (not a β refit) captures the 2024 bound is not covered by
  any accepted ADR.
