# data_inventory_v1 — ADR-009 probe B readout

**Inputs.** ENA run metadata of 2026-11-18 (`data/bin/query_ena_survey.sh`): wastewater metagenome WGS +
Targeted-Capture, and activated sludge WGS; 70,414 runs. For PRJEB102331, sample-level metadata as well
(`data/bin/fetch_ena_sample_attrs.sh`, `data/external/ena_survey/samples/PRJEB102331.tsv`).

**Code.** `scripts/inventory_ena.py`, run locally (metadata only, under a minute). Uncommitted at the time of
writing; based on commit a23dcea.

## Classification and site keys

**Protocol class per run** (`tables/runs_classified.csv`):

| Class | Runs |
|---|---|
| hybrid capture DNA | 3,826 |
| hybrid capture RNA | 465 |
| shotgun DNA | 14,164 |
| RNA | 1,077 |
| other | 50,882 |

Amplicon libraries (PCR / RT-PCR, mostly SARS-CoV-2) are classed as "other" before anything else.

**Capture rule.** Capture is `library_strategy = Targeted-Capture` or `library_selection = Hybrid Selection`.
Our own study (PRJNA966185) is labelled Targeted-Capture / RANDOM, so a selection-only rule would miss it. A first
version of the script had exactly that bug and was fixed before any readout.

**Site key.** A site is the stated coordinates plus the sample-title stem (dates, month names and numbers
removed). The key is flagged as inferred wherever the title splits one coordinate pair. Two checks:

- **Validation on our data.** PRJNA966185 yields 25 longitudinal series with at most 42 dates. This matches the
  known 25 plants and ≤ 43 time points (`tables/series.csv`). Coordinates alone fail here: two Houston plants
  share one coordinate pair.
- **PRJEB102331 (India)** has no coordinates. Its sample titles encode type, site code and week, e.g. `R-RP18`
  and `D-AD20`. Parsing them gives:
  - 24 site codes, each with R and D samples on 19–24 dates;
  - 23 sites with ≥ 20 dates, holding 1,047 samples.

  The survey of 2026-11-18 had counted this study as 1 site; that count is superseded. Whether R and D are two
  matrices at the same site is not stated in the metadata. The sample count is the same either way.

## Multi-site longitudinal volume (≥ 3 sites with ≥ 20 dates; `tables/summary.csv`, `tables/studies.csv`)

| Protocol | Studies | Series | Samples | Median dates per series |
|---|---|---|---|---|
| hybrid capture DNA (all) | 4 | 90 | 2,272 | 23 |
| … not ours | 3 | 65 | 1,593 | 23 |
| shotgun DNA | 5 | 19 | 925 | 37 |
| hybrid capture RNA | 1 | 3 | 213 | 77 |
| RNA | 1 | 16 | 646 | 37 |

The three capture studies other than ours:

| Study | Description | Sites | Samples | Median dates |
|---|---|---|---|---|
| PRJEB102331 | India virome atlas | 23 | 1,047 | 22 |
| PRJNA1438722 | WastewaterSCAN, same Twist panel as ours | 14 | 426 | 30.5 |
| PRJNA1421147 | MiWaGen Finland, Twist-enriched | 5 | 120 | 24 |

## Decision (ADR-009 rule; `tables/decision.csv`)

Hybrid capture DNA, other than ours, has 1,593 samples in multi-site longitudinal series from 3 studies. The
rule's thresholds are 1,000 samples and 2 studies. **Plan: protocol-matched.** Paper 2 pretrains on capture
data only.

## Caveats

- **The decision rests on PRJEB102331.**
  - Without it, capture has 546 samples from 2 studies, and the plan would be cross-protocol.
  - Its capture panel is not stated in the run metadata. "Protocol-matched" here means hybrid capture DNA, not
    necessarily the Twist panel. Only WastewaterSCAN and MiWaGen state Twist.
  - Before any reads are processed, the panel should be checked in its paper or BioProject description.
- **Scale.** 2,272 capture samples in multi-site longitudinal series is about 2.7 times our data. It is enough
  for a model with cross-study validation, but it is not pretraining scale in the sense of `docs/04`
  (Waypoint reports gains above about 10k samples).
- **Cross-sectional volume is not counted.** Most shotgun DNA runs are cross-sectional and are excluded by
  design. A representation-learning plan that does not need series would count them; that is a different
  question.
- **Site keys are heuristic.** Where they had to be inferred, they are flagged in `tables/series.csv`
  (`site_inferred`).
