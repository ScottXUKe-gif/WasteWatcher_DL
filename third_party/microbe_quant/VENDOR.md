# Vendored: microbe-quant forecasting core (ADR-013)

**Read-only.** Nothing under this folder is edited in this repository (`docs/01_rules.md`, third-party
exception). A fix is made upstream and re-vendored with a new manifest, under a new ADR.

## Source

| Field | Value |
|---|---|
| Repository | `/gpfs/gibbs/project/gerstein/kx44/microbe-quant` |
| Commit | `23bdd4b` (2026-11-18 22:16:41 -0500) |
| Extracted | 2026-12-05 |

Extraction command, run from this repo's root (`$P` is the list of paths below):

```bash
git -C /gpfs/gibbs/project/gerstein/kx44/microbe-quant archive 23bdd4b $P | tar -x -C third_party/microbe_quant
```

**Check.** Every hash below equals `git -C <repository> show 23bdd4b:<path> | sha256sum`. This was checked at
extraction, with 0 mismatches of 28.

## Running

The stages and tests run in this repository's `.venv-mq/` (gitignored):
- Python 3.12.3, from `/vast/palmer/apps/avx2/software/Python/3.12.3-GCCcore-13.3.0`;
- pins in `envs/mq-requirements.txt`, which match the upstream `.venv`'s `pip freeze`.

Set `PYTHONPATH=<repo>/third_party/microbe_quant/src`. Nothing is installed, so `config.PROJECT_ROOT` resolves to
this folder, and outputs go to `third_party/microbe_quant/outputs/` (gitignored).

**Tests at extraction.** 17 passed and 3 were skipped. The skips are in `test_regression.py`: the upstream
`data/frozen/` fixtures are not vendored.

## External inputs (absolute paths, read only)

| Config | Key | Path |
|---|---|---|
| `configs/default.yaml` | `paths.raw_h5ad` | `/gpfs/gibbs/pi/gerstein/kx44/project/Microbiome_Time_Series/Data/Processed/updated_microbe_time_series.h5ad` (New Haven) |
| `configs/texas.yaml` | `paths.counts_csv` | `/gpfs/gibbs/pi/gerstein/kx44/project/WasteWatcher_DL/data/raw/tx_bracken_genus_data.csv` |
| `configs/texas.yaml` | `paths.run_metadata` | `/gpfs/gibbs/pi/gerstein/kx44/project/WasteWatcher_DL/data/raw/sra_metadata/ena_runs.tsv` |

## Files (SHA-256, lines, path)

| SHA-256 | Lines | Path |
|---|---|---|
| `89e5227506dd061218234550e8d9a6981b560a1c6f9b94a874774c58bc640c38` | 2 | `src/microbe_quant/__init__.py` |
| `54bdb4aba28d08c58dd0a7ba3caefcf0ee32dbb4cb314200aed7d2832e75206e` | 18 | `src/microbe_quant/cli.py` |
| `c2d490945b222eb007a3be807184ffce5e581f1b9cc79380b2269a2ccb38a9d5` | 92 | `src/microbe_quant/config.py` |
| `2382834546fa519932418a38967bccbd007636899140dd736b7e529581986413` | 1 | `src/microbe_quant/data/__init__.py` |
| `6febcac8154e73b7220976d18124cc1aee63c38c00dea950a7c369ad01717488` | 98 | `src/microbe_quant/data/dataset.py` |
| `91cf71ac8eb93fd5434ec15d36c5f0b73981f022fb4dc90bb7e73a64598a9401` | 109 | `src/microbe_quant/data/io.py` |
| `439dae527ac022960d8a6ff66250f89936d1fb86d634e26036da199baf932bae` | 69 | `src/microbe_quant/data/texas.py` |
| `2382834546fa519932418a38967bccbd007636899140dd736b7e529581986413` | 1 | `src/microbe_quant/evaluation/__init__.py` |
| `2698cc3239662415cb4b886005cf178b46402bd6f2b791dff4ce0187af1f6423` | 59 | `src/microbe_quant/evaluation/inference.py` |
| `09aad1ed823177f6de420bf316c5b09a4924ec286f221c9447ee514866caa796` | 84 | `src/microbe_quant/evaluation/metrics.py` |
| `a600454d1433465522c781756d74d429dc00ee4adca47d275320784907bbff00` | 61 | `src/microbe_quant/evaluation/rolling.py` |
| `7a90735c378e02a2ba3b7a31c65141e91d2d00c4a73c7ef53f45697e3d26c89f` | 66 | `src/microbe_quant/evaluation/strata.py` |
| `2382834546fa519932418a38967bccbd007636899140dd736b7e529581986413` | 1 | `src/microbe_quant/models/__init__.py` |
| `b2a4b3437db9fc2307efe87e4bd993ce62c9ab67cf509c3f61e10938327078da` | 67 | `src/microbe_quant/models/benchmarks.py` |
| `7d59683b97627fa121972acf007205ba751ee0eba98b5370164738c97859ce0a` | 135 | `src/microbe_quant/models/components.py` |
| `92e67a93b1f7dccf81d5f5ac480e1aeb2e04a837d9944f51863f4592d220f23f` | 110 | `src/microbe_quant/models/count_state_space.py` |
| `9c5afd1f84e99adfe0da39c344473ee351e27a33bf5f6f62b08f706b0f9f7788` | 100 | `src/microbe_quant/models/ensemble.py` |
| `5d2cf5383b767eb351091824f27e62b2a66ac47a459ffe178bd6ef7f0e9127dc` | 36 | `scripts/01_build_dataset.py` |
| `d8d2ef8300fb21b64069a499b11088e70ff14f00ee4b9d277e15c7f70eaa6d37` | 52 | `scripts/02_backtest_classical.py` |
| `50f177b71fa06c9d8af6f63bfa200f5befa44d1601e0e86414087a036d8b172e` | 36 | `scripts/03_backtest_count_model.py` |
| `389a4b51c7e712b099c430df0ad8f27aa8ddffe587fcb04716fde7273ad70184` | 53 | `scripts/05_evaluate.py` |
| `7e6583671d1751fdbdf923300d148c7c45b212b25d6672d765e18cc192085866` | 134 | `scripts/12_external_validation_tx.py` |
| `a3a4eb9826e4ed11569a0980fb1a73960e9332602ef134d6e8cf13ce4650942e` | 38 | `configs/default.yaml` |
| `63cb83d8582e2159adadead23f11e7ef8eaa5c525fb6a9ad59334392ee443533` | 21 | `configs/texas.yaml` |
| `a7f88a2a64c28e1f274713f073d3ed12919b229ebdf68bf33b27fff9992b8c62` | 106 | `tests/test_models.py` |
| `77dab5021b4e4fcc569d31c8c8f40d93dd101bb2bd3785862aa09385e93a7ab4` | 54 | `tests/test_texas.py` |
| `268b37957cd36b45b859ca8212b7865a68bd9870521872f8981e0bf2e233ef22` | 75 | `tests/test_regression.py` |
| `03e6bf00df2f42b339f7fea60ec303ce1a292ea37cd1f047c41267784ba75283` | 37 | `pyproject.toml` |
