# single_site_v1 — ADR-015 native parity readout

**Run.** Native `wwdl.single_site` in the single `wwdl` conda environment (`Python 3.10.16`, `numpy 1.26.4`,
`pandas 2.0.3`, `scipy 1.15.2`, `h5py 3.13.0`, no `pyarrow`, no `.venv-mq`).

```bash
python scripts/run_single_site.py --config experiments/single_site_v1/config.yaml --only all
python scripts/check_single_site_parity.py --new experiments/single_site_v1/tables --out experiments/single_site_v1/tables
```

**Unit & leakage tests.** `pytest tests/test_single_site.py`: 12/12 passed, including strict future-corruption
invariance for both the classical shrinkage ensemble/comparators and `LocalLevelPLN`.

## Parity against archived reference (`tables/parity_class.csv`, `tables/parity_coverage.csv`)

Every non-frozen row across all 7 New Haven and Texas tables plus `texas/decision.json` matches 100% (`ref_only = 0`,
`new_only = 0`, `nan_mismatch = 0`).

| Class | Quantity | Columns | Max \|native − reference\| | Gate | Passed |
|---|---|---:|---:|---|---|
| 1 | Deterministic point estimates (non-PLN) | 29 | `1.39e-13` | < 1e-10 | **yes** |
| 2 | `LocalLevelPLN` (Nelder–Mead) | 26 | `9.56e-13` | reported | exact to 12+ digits |
| 3 | Bootstrap CIs & p-values (non-PLN) | 8 | `5.55e-15` | < 1e-10 | **yes** |

- `texas/decision.json`: identical (`validated = True`, 28 series, 247 targets).
- `new_haven/`: 14,229 reference units, 25 targets, 16 models (frozen `AutoARIMA` and `TimesFM 3.0` stay archived in
  `experiments/mq_reference/tables/new_haven/` and are not rerun).

## Outcome

All parity gates pass (`0` failures across all 63 file × column checks). Single-site forecasting (`LocalLevelPLN`,
4-way shrinkage ensemble, and classical comparators) now lives natively inside `src/wwdl/single_site/` and executes in
the single `wwdl` environment.
