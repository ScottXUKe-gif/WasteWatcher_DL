# Public wastewater metagenome data for pretraining (survey of 2026-11-18)

Two sources: (1) a direct query of ENA run metadata (`data/external/ena_survey/`), and (2) a literature /
portal survey by a research agent. Figures marked *(lit)* come from papers and were not re-checked against
ENA; figures marked *(ENA)* were counted from ENA on 2026-11-18.

## 1. What ENA holds (ENA)

| | runs | samples | note |
|---|---|---|---|
| all `wastewater metagenome` (tax 527639) | 321,779 | | mostly SARS-CoV-2 amplicons |
| … labelled WGS | 64,275 | | ~50k of these are RT-PCR/PCR viral enrichment, not community data |
| **community-type** (RANDOM / RANDOM PCR / Hybrid Selection, incl. `activated sludge metagenome`) | **19,843** | **17,731** | 810 studies; 13,586 samples with ≥ 5M reads |
| studies with a site sampled ≥ 20 times | | | 31 studies, ~82 site series (WGS / capture only; RNA-Seq not included) |

The organism label "wastewater metagenome" cannot be used alone: filter on `library_selection`.

## 2. Datasets that matter

| Dataset | Accession | Type | Samples | Sites × points | Years | Notes |
|---|---|---|---|---|---|---|
| **CASPER** (SecureBio / U. Missouri; Justen et al. 2026 medRxiv) | PRJNA1247874 (+ pilot PRJNA1198001) | untargeted **RNA-Seq**, median **860M reads** (ENA) | **2,986** (ENA, still growing) | dozens of US plants, weekly; several sites ≥ 150 samples (ENA, site names inconsistent) | 2024-01 → 2026-09 (ENA) | Longest multi-site weekly series available; seasons repeat ≥ 2×. Kraken2 run in their pipeline; processed profiles not confirmed public |
| **Ours** (Tisza et al. 2023 *Nat Commun* + 2024 campaign) | PRJNA966185 | Twist viral hybrid capture | 826 | 25 plants, ≤ 43 points | 2022–2025 | Largest multi-site longitudinal DNA capture set in ENA |
| WastewaterSCAN capture (Wolfe et al. 2026 AEM) | PRJNA1438722 | **same Twist panel as ours** | 459 runs (ENA) | 15–16 plants, ~3×/week for ~12 weeks *(lit)* | 2025–26 | Only protocol match; low depth (4.7M reads) |
| Global Sewage Surveillance (Munk et al. 2022 *Nat Commun*) | PRJEB40798 / 40815 / 40816 / 27621 / 51229 | shotgun DNA, ~80M reads (ENA) | ~757 *(lit)* | 243 cities, mostly cross-sectional | 2016–19 | Global diversity |
| Copenhagen 3-year (Brinch et al. 2020 mSystems) | PRJEB34633 | shotgun DNA, 15.5M reads | 277 runs (ENA) | 3 inlets × up to 122 dates | 2015–18 | Long, clean DNA series |
| VEO 5-city (Becsei et al. 2024 *Nat Commun*) | PRJEB68319 | shotgun DNA, 93M reads | 238 samples (ENA) | 7 plants × ≤ 41, biweekly | 2019–21 | Curated DB, CC BY 4.0 |
| Southern California (Rothman et al. 2022) | PRJNA729801 | RNA-Seq + capture | 640 runs (ENA) | 8 plants, ~weekly | 2020–21 | RNA |
| Welsh national programme | PRJNA1259946 | shotgun, 71M reads | 630 (ENA) | 55 sites × ≤ 50 | 2022–23 | Not in the lit survey; worth checking |
| CIWARS Virginia | PRJNA1083020 | shotgun, 100M reads | 231 (ENA) | 3 × ≤ 103 | 2019–22 | |
| MiDAS 4 / Danish series (Dueholm 2022; Peces 2022) | — | **16S amplicon**, activated sludge | 740 plants; 4 plants every 7–10 d for 3–5 yr *(lit)* | | 2015–20 | Different ecosystem and assay |

## 3. Existing microbiome foundation models *(lit, not verified)*

- **Waypoint / Atlas** (Outpost Bio, bioRxiv 2026): GPT-2-style model on 539k MGnify genus profiles, 6M–170M parameters, code `github.com/Outpost-Bio/waypoint`, gated weights on Hugging Face. Covers environmental samples.
- **MGM** (HUST, bioRxiv 2024): causal transformer on ~263k MGnify samples, `github.com/HUST-NingKang-Lab/MGM`.
- A 2026 benchmark ("Does pretraining pay off?") found no consistent benefit of pretraining over tree models on taxa counts; Waypoint reports gains only above ~10k training samples.

## 4. Implications

1. **Long series exist only in CASPER.** Everything else that is longitudinal is ≤ ~120 points at 1–8 sites.
   CASPER (weekly, dozens of plants, 2+ years) is the one dataset that could change the forecasting answer,
   because it contains repeated seasons, which our data never do.
2. **Cross-sectional volume** for representation learning: ~13–18k community-type samples in ENA, but
   across DNA shotgun, viral capture and RNA protocols that profile very differently.
3. **Protocol mismatch is the main risk.** Ours is viral capture; CASPER is RNA; Global Sewage / Copenhagen /
   VEO are DNA shotgun. Pooled pretraining needs study/protocol as explicit conditioning and
   whole-study held-out validation.
4. **Uniform reprocessing is required** (Kraken2 + Bracken on a full genome database, same read length);
   the studies' own profiles (KMA/SILVA, mOTUs) are not comparable. CASPER's depth (860M reads/sample)
   means reads must be subsampled (e.g. to ~20M) before classification, both for compute and to avoid
   learning depth artefacts.
