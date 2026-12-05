"""Build the frozen forecasting dataset: site series, reference units, pseudocount and CLR.

All fixed choices (reference membership, pseudocount) use only the first
`calibration_samples` observations, which precede every forecast target.
The CLR denominator is the total of all deduplicated raw features in a sample,
including features outside the reference; it is not a verified library size.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from microbe_quant.config import DatasetConfig
from microbe_quant.data.io import RawCounts, deepest_rank


@dataclass(frozen=True)
class SiteSeries:
    """One site's chronologically sorted series restricted to the reference units.

    counts: (T, p) raw counts of reference units; depth: (T,) total raw counts per sample;
    z: (T, p) CLR coordinates centered over the reference; taxa: p rows of annotation.
    """

    dates: pd.DatetimeIndex
    counts: np.ndarray
    depth: np.ndarray
    z: np.ndarray
    taxa: pd.DataFrame
    pseudocount: float

    @property
    def taxon_ids(self) -> np.ndarray:
        return self.taxa.index.to_numpy()

    @property
    def gap_days(self) -> np.ndarray:
        return np.diff(self.dates.values).astype("timedelta64[D]").astype(float)

    def save(self, directory: Path) -> None:
        directory.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(directory / "series.npz", counts=self.counts, depth=self.depth, z=self.z,
                            dates=self.dates.values.astype("datetime64[D]"), pseudocount=self.pseudocount)
        self.taxa.to_parquet(directory / "taxa.parquet")

    @classmethod
    def load(cls, directory: Path) -> SiteSeries:
        arr = np.load(directory / "series.npz")
        return cls(dates=pd.DatetimeIndex(arr["dates"]), counts=arr["counts"], depth=arr["depth"],
                   z=arr["z"], taxa=pd.read_parquet(directory / "taxa.parquet"),
                   pseudocount=float(arr["pseudocount"]))


def select_site(raw: RawCounts, site: str, sample_type: str) -> tuple[np.ndarray, pd.DataFrame]:
    """Columns of one site and sample type, sorted by date. Returns (counts, samples)."""
    mask = raw.samples["Sample_Type"].eq(sample_type) & raw.samples["Location"].eq(site)
    samples = raw.samples.loc[mask].sort_values("Date", kind="stable")
    cols = raw.samples.index.get_indexer(samples.index)
    return raw.counts[:, cols], samples


def reference_mask(counts: np.ndarray, n_calibration: int, min_prevalence: float) -> np.ndarray:
    """Units with a positive count in at least `min_prevalence` of the calibration samples."""
    return (counts[:, :n_calibration] > 0).mean(axis=1) >= min_prevalence


def calibration_pseudocount(counts: np.ndarray, reference: np.ndarray, n_calibration: int,
                            quantile: float, factor: float) -> float:
    """factor x quantile of positive reference relative abundances in calibration samples."""
    fractions = counts[:, :n_calibration] / counts[:, :n_calibration].sum(axis=0)
    values = fractions[reference]
    return float(factor * np.quantile(values[values > 0], quantile))


def clr_transform(ref_counts: np.ndarray, depth: np.ndarray, pseudocount: float) -> np.ndarray:
    """(T, p) log(c / N + eps), centered across the p reference units in each sample."""
    logs = np.log(ref_counts / depth[:, None] + pseudocount)
    return logs - logs.mean(axis=1, keepdims=True)


def build_site_series(raw: RawCounts, cfg: DatasetConfig) -> SiteSeries:
    counts, samples = select_site(raw, cfg.site, cfg.sample_type)
    n_cal = cfg.calibration_samples
    ref = reference_mask(counts, n_cal, cfg.min_initial_prevalence)
    eps = calibration_pseudocount(counts, ref, n_cal, cfg.pseudocount_quantile, cfg.pseudocount_factor)
    depth = counts.sum(axis=0)
    ref_counts = counts[ref].T
    taxa = raw.taxa.loc[ref].copy()
    taxa["deepest_rank"] = deepest_rank(taxa)
    cal = ref_counts[:n_cal] / depth[:n_cal, None]
    taxa["initial_prevalence"] = (ref_counts[:n_cal] > 0).mean(axis=0)
    taxa["initial_rel_abundance"] = cal.mean(axis=0)
    return SiteSeries(dates=pd.DatetimeIndex(samples["Date"]), counts=ref_counts, depth=depth,
                      z=clr_transform(ref_counts, depth, eps), taxa=taxa, pseudocount=eps)
