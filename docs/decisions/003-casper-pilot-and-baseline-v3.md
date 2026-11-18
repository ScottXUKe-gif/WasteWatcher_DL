# ADR-003: CASPER pilot — longer series, same baseline protocol (`baseline_v3`)

Status: **WITHDRAWN** 2026-11-18 by the project lead before any download: CASPER is untargeted RNA-Seq and
too different from our DNA viral-capture data to be worth processing. Kept as a record; the ADR number
is not reused.

## Question

baseline_v1 (NHV, 42 weeks) and baseline_v2 (TX, ≤ 40 weeks per plant) found no signal beyond EWMA.
Both datasets are shorter than one year, so they cannot contain seasonality, and they may be too short
for any dynamics to be learnable. **On longer wastewater series (50–130 sampling dates, spanning more
than a year), is there predictable signal beyond EWMA, in particular seasonal signal?**

## Why this dataset

CASPER (PRJNA1247874; Justen et al. 2026, medRxiv) is the only public multi-site wastewater metagenome
set with sites sampled for more than a year (`docs/04_data_survey_pretraining.md`). ENA snapshot of
2026-11-18 (`data/external/ena_survey/casper_sites.csv`): 3,130 runs / 2,986 samples, untargeted
RNA-Seq, median 860M reads; 1,064 runs carry no location and are excluded.

## Sites (fixed now)

The 11 sites with ≥ 50 distinct sampling dates (location aliases merged, e.g. the four spellings of
Boston Deer Island North):

| site | samples | dates | span (weeks) | median gap (d) | max gap (d) | max samples per date |
|---|---|---|---|---|---|---|
| Southern California, CA | 166 | 131 | 76 | 3.5 | 59 | 3 |
| Riverside, CA | 119 | 119 | 93 | 4 | 175 | 1 |
| Columbia, MO | 104 | 104 | 143 | 7 | 287 | 1 |
| Chicago, IL | 144 | 93 | 58 | 6 | 14 | 4 |
| Boston DITP North | 134 | 85 | 132 | 7 | 175 | 3 |
| Boston DITP South | 130 | 81 | 132 | 7 | 216 | 3 |
| Boise RWF, ID | 79 | 79 | 99 | 7 | 119 | 1 |
| Ottumwa, IA | 69 | 69 | 84 | 7 | 112 | 1 |
| Chicago CHI-D1 | 54 | 53 | 80 | 7 | 182 | 2 |
| Chicago CHI-D2 | 54 | 53 | 80 | 7 | 182 | 2 |
| Monett, MO | 53 | 53 | 68 | 7 | 119 | 1 |

≈ 1,100 samples. The exact run list is frozen in `data/external/casper/run_list.tsv` before any
download (CASPER keeps uploading; later runs are not added).

## Step 1 — processing pilot (10 samples, gate before the full download)

- Reads: `fastq-dump -X 20000000 --split-spot` streams the first 20M spots of a run from SRA
  (SRA-Toolkit 3.2.0 module). Full runs (~860M reads) are never downloaded. Note: the first N spots are
  not a random subsample; the pilot checks whether this matters (below).
- Classification: Kraken2 2.1.3 (module) with the cluster's shared RefSeq standard index
  `/gpfs/gibbs/data/db/kraken2/k2_standard_20240904`, then Bracken at genus level with the matching
  k-mer distribution for the observed read length, threshold 10 reads.
- Temporary FASTQ files go to scratch and are deleted after classification; only Kraken reports and
  Bracken tables (a few MB per sample) are kept on gibbs.
- **Pilot gate** (10 samples from 3 sites): (a) ≥ 30% of reads classified; (b) for 3 of the samples,
  genus profiles from the first 20M spots vs 20M spots taken from the middle of the run (`-N`/`-X` offset)
  agree with Aitchison distance below the median between-week distance of the same site; (c) measured
  time per sample and memory, to size the full run. If (a) or (b) fails, stop and write a new ADR.

## Step 2 — full processing

SLURM array jobs (account `gerstein`, mail on BEGIN/END/FAIL), ~20 samples per task so the 86 GB index
is loaded once per task. Outputs: `data/processed/casper/bracken_genus/<run>.tsv` + a merged
sample × genus count matrix.

## Step 3 — `baseline_v3` (preregistered here)

Protocol identical to ADR-002 unless stated:

- **Unit = site × week.** Samples in the same calendar week are merged by summing counts (this also
  covers the sites with several samples per date). Missing weeks are forward-filled for inputs only;
  targets are evaluated only at observed weeks.
- **Genus set**: prevalence ≥ 50% over observed site-weeks of the first `min_train` weeks.
- Per (site, genus) z-score on the training window. All sites are one panel (no campaigns).
- **Splits**: expanding window on the weekly grid, `min_train` = 26 weeks, horizons h ∈ {1, 2, 4, 8}.
- **Models**: all ADR-002 models (trivial, per-site, pooled, cross-site, Chronos-Bolt, Chronos-2 with all
  sites in context, shuffle controls), plus a new **(S) seasonal group**:
  - `seasonal_naive`: the site's value 52 weeks before the target (nearest observed week within ± 2);
  - `ewma_seasonal`: EWMA + the site's anomaly (value − its EWMA level) at the same week one year earlier, scaled by a weight chosen by inner rolling validation.
  (S) is evaluated only on origins where the site has an observation 52 ± 2 weeks before the target.
- **Decision rule** (same as ADR-002): a group shows signal if some model has, at h = 1 and separately
  at h = 4, skill vs `ewma` > 0.05 with bootstrap 95% CI lower bound > 0, wins on ≥ 70% of origins, and
  its shuffle control is within ± 0.05 of `train_mean`. (S) is tested on its own eligible origins against
  `ewma` on the same origins. h = 4 is added because seasonal signal, if any, should show at longer horizons.
- **DL gate**: if any group shows signal, ADR-004 may propose a trained deep model (global residual model,
  optionally with site graph / seasonal inputs), with the best model here as its target. If none does,
  the three-dataset negative result (NHV, TX, CASPER) is the main finding.

## Known caveats

1. CASPER is **RNA** (metatranscriptomic); our TX data is DNA viral capture. Results are not directly
   comparable across datasets; each dataset is analysed on its own.
2. Site labels come from free-text location fields; aliases were merged by hand (`casper_sites.csv`).
   "Southern California, CA" and "Chicago, IL" have up to 3–4 samples per date and may pool several plants.
3. Long gaps (up to 9 months at Columbia) mean fewer usable origins than the date counts suggest.
4. First-N-spots subsampling (checked in the pilot).

## Cost estimate (to be confirmed by the pilot)

~1,100 samples × (download 20M spots + Kraken2) ≈ 10 min each ≈ 180 CPU-hours of task time, split into
~55 array tasks of 20 samples (≈ 3–4 h wall each, 16 cores, ~100 GB RAM for the index). Transient scratch
≈ 5 GB per sample; kept outputs < 5 GB in total. Models (baseline_v3) ≈ minutes on one GPU, as baseline_v2.
