"""Texas wastewater plants (PRJNA966185): long Bracken table -> one count series per plant and campaign.

Used only for the external validation of the frozen v1 (scripts/12_external_validation_tx.py). Pure functions:
the script reads the files and passes data frames in.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd


@dataclass
class PlantSeries:
    """One plant in one campaign. counts: (T, G) genus counts in date order; genera: (G,) taxon IDs."""

    plant: str
    campaign: str
    city: str
    dates: pd.DatetimeIndex
    counts: np.ndarray
    genera: np.ndarray

    @property
    def name(self) -> str:
        return f"{self.plant} {self.campaign}"


def city_of(location: pd.Series) -> pd.Series:
    """'USA: Houston, TX' / 'USA:Lubbock, TX' -> 'Houston'."""
    return (location.str.replace(r"^USA:\s*", "", regex=True)
            .str.replace(r",\s*TX$", "", regex=True).str.strip())


def long_to_wide(long: pd.DataFrame) -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    """Long table -> (samples [Sample, date, city], counts (S, G), genera (G,)), samples sorted by Sample ID."""
    samples = (long.drop_duplicates("Sample")[["Sample", "Collection_Date", "geo_loc_name"]]
               .assign(date=lambda d: pd.to_datetime(d.Collection_Date), city=lambda d: city_of(d.geo_loc_name))
               [["Sample", "date", "city"]].sort_values("Sample").reset_index(drop=True))
    genera = np.sort(long["OTU"].astype(str).unique())
    si = pd.Index(samples.Sample).get_indexer(long.Sample)
    gi = pd.Index(genera).get_indexer(long.OTU.astype(str))
    counts = np.zeros((len(samples), len(genera)))
    np.add.at(counts, (si, gi), long.Abundance.to_numpy(float))
    return samples, counts, genera


def attach_plants(samples: pd.DataFrame, runs: pd.DataFrame, campaign_split: str) -> pd.DataFrame:
    """Add plant (ENA sample_title) and campaign ('2022-23' before campaign_split, '2024' after)."""
    title = runs.set_index("run_accession").sample_title
    out = samples.assign(plant=samples.Sample.map(title))
    if out.plant.isna().any():
        raise ValueError(f"{int(out.plant.isna().sum())} samples have no plant in the run metadata")
    return out.assign(campaign=np.where(out.date < pd.Timestamp(campaign_split), "2022-23", "2024"))


def plant_series(samples: pd.DataFrame, counts: np.ndarray, genera: np.ndarray,
                 min_dates: int) -> list[PlantSeries]:
    """One series per (plant, campaign) with >= min_dates sampling dates; same-date samples are summed."""
    out = []
    for (plant, campaign), g in samples.groupby(["plant", "campaign"], sort=True):
        days = pd.DatetimeIndex(sorted(g.date.unique()))
        if len(days) < min_dates:
            continue
        rows = np.stack([counts[g.index[g.date == d]].sum(axis=0) for d in days])
        out.append(PlantSeries(plant, campaign, g.city.iloc[0], days, rows, genera))
    return out
