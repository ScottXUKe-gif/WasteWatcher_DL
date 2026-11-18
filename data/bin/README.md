# Data in this repository: what it is and how it was obtained

Every dataset under `data/` is listed here with its source and the command that reproduces it.
Run commands from the repository root. Large files are gitignored (see `.gitignore`); this README
and the scripts in `data/bin/` are tracked.

| Path | What | Source | Obtained | Size | How to reproduce |
|---|---|---|---|---|---|
| `data/raw/nhv_filtered.h5ad` | New Haven wastewater metagenomics, 20,054 taxa × 42 weekly samples (2022-09-07 → 2023-06-28); layers `counts/clr/log1p/z_score`; 5 covariates | Copied from `Microbiome_Time_Series/Data/Processed/nhv_filtered.h5ad` (lab data) | 2026-11-18 | 36 MB | `cp /gpfs/gibbs/pi/gerstein/kx44/project/Microbiome_Time_Series/Data/Processed/nhv_filtered.h5ad data/raw/` |
| `data/raw/VSP_metadata_updated.csv` | NHV sample metadata (dates, COVID load, temperature, precipitation) | Copied from `Microbiome_Time_Series/Data/` | 2026-11-18 | 4 KB | `cp /gpfs/gibbs/pi/gerstein/kx44/project/Microbiome_Time_Series/Data/VSP_metadata_updated.csv data/raw/` |
| `data/raw/tx_bracken_genus_data.csv` | Texas wastewater, Bracken genus counts in long format: 826 samples × 4,448 genera, 10 cities, 2022-05 → 2025-01 | Google Drive file shared by the data provider (owner kate.bowie@yale.edu), `tx_bracken_genus_data.csv` | 2026-11-18, downloaded manually by the project lead | 725 MB | Download from Drive (file id `19fJn_t_AjgOkD22htAgniQVdez7wHa7b`) into `data/raw/` |
| `data/raw/sra_metadata/ena_runs.tsv` | Public run metadata for the 826 TX runs (plant code `sample_title`, coordinates, library strategy) | ENA portal API, study PRJNA966185 | 2026-11-18 | 256 KB | `python -I data/bin/fetch_tx_sra_metadata.py` |
| `data/processed/tx_samples.csv`, `tx_genus_counts.npz` | Cache built from the TX CSV (sample table + 826 × 4,448 count matrix) | `wwdl.tx_data.build_cache` | on first `load_tx()` call | 4 MB | `python -c "from wwdl.tx_data import load_tx; load_tx('.', rebuild=True)"` |
| `data/external/naturalearth/*.zip` | Natural Earth 1:110m countries and US states (public domain), for the Texas map | naciscdn.org | 2026-11-18 | 270 KB | `bash data/bin/fetch_naturalearth.sh` |
| `data/external/ena_survey/*` | ENA run metadata for all public wastewater / activated-sludge WGS and capture runs, plus CASPER (PRJNA1247874); per-study summaries | ENA portal API | 2026-11-18 | 19 MB | `bash data/bin/query_ena_survey.sh` |

## Notes

- **TX data are viral hybrid-capture sequencing** (Twist Comprehensive Viral Research Panel; Tisza et al.
  2023 *Nat Commun*; `library_strategy = Targeted-Capture` for all runs). Genus profiles of bacteria come
  from off-target reads.
- **Plant IDs** for TX come from ENA `sample_title` (e.g. `HOU R5`), joined in `wwdl.tx_data.attach_plants`.
- **Not downloaded**: CASPER reads (PRJNA1247874), decided against on 2026-11-18 (ADR-003, withdrawn).
- Only public accession numbers and taxonomy IDs are sent to ENA; requests use a generic client name.
