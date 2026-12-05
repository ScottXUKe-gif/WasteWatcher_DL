# impute_v1 — superseded

**Superseded by `experiments/impute_v1a/`** (ADR-006a).

`impute_v1` (ADR-006) had a training-target normalisation bug:
- Pseudo targets were left in their own plant's mean and SD.
- As a result, temporal features were anti-correlated with the target in training but not at test time.

Its outputs were deleted once the bug was found (commit `5b3b9c4`). Only `config.yaml` and the two `run.sbatch` files are kept, as
the record of the design that ADR-006a amends.
