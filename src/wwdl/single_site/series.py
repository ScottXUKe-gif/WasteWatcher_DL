"""Single-site series construction: reference filtering, calibration pseudocount, and CLR."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .config import DatasetConfig, EvalConfig
from .io import RawCounts, deepest_rank


@dataclass(frozen=True)
class SiteSeries:
    """Chronologically sorted single-site count and CLR series restricted to reference units."""

    dates: pd.DatetimeIndex
    counts: np.ndarray  # (T, G)
    depth: np.ndarray  # (T,)
    z: np.ndarray  # (T, G)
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
        np.savez_compressed(
            directory / "series.npz",
            counts=self.counts,
            depth=self.depth,
            z=self.z,
            dates=self.dates.values.astype("datetime64[D]"),
            pseudocount=self.pseudocount,
        )
        self.taxa.to_csv(directory / "taxa.csv")

    @classmethod
    def load(cls, directory: Path) -> SiteSeries:
        arr = np.load(directory / "series.npz")
        taxa = pd.read_csv(directory / "taxa.csv", index_col=0, dtype={"taxon_id": str}, keep_default_na=False)
        taxa.index = taxa.index.astype(str)
        for col in ("initial_prevalence", "initial_rel_abundance"):
            if col in taxa.columns:
                taxa[col] = taxa[col].astype(float)
        return cls(
            dates=pd.DatetimeIndex(arr["dates"]),
            counts=arr["counts"],
            depth=arr["depth"],
            z=arr["z"],
            taxa=taxa,
            pseudocount=float(arr["pseudocount"]),
        )


def reference_mask(counts: np.ndarray, n_calibration: int, min_prevalence: float) -> np.ndarray:
    """Taxa (rows) with positive counts in >= min_prevalence of the first n_calibration samples."""
    return (counts[:, :n_calibration] > 0).mean(axis=1) >= min_prevalence


def calibration_pseudocount(
    counts: np.ndarray, reference: np.ndarray, n_calibration: int, quantile: float, factor: float
) -> float:
    """factor * quantile of positive reference relative abundances in the calibration window."""
    fractions = counts[:, :n_calibration] / counts[:, :n_calibration].sum(axis=0)
    values = fractions[reference]
    return float(factor * np.quantile(values[values > 0], quantile))


def clr_transform(ref_counts: np.ndarray, depth: np.ndarray, pseudocount: float) -> np.ndarray:
    """(T, G) log(c / N + eps) centered across reference units within each sample."""
    logs = np.log(ref_counts / depth[:, None] + pseudocount)
    return logs - logs.mean(axis=1, keepdims=True)


def build_site_series(raw: RawCounts, cfg: DatasetConfig) -> SiteSeries:
    """Extract one site from RawCounts and build its calibrated CLR SiteSeries."""
    mask = raw.samples["Sample_Type"].eq(cfg.sample_type) & raw.samples["Location"].eq(cfg.site)
    samples = raw.samples.loc[mask].sort_values("Date", kind="stable")
    counts = raw.counts[:, raw.samples.index.get_indexer(samples.index)]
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
    return SiteSeries(
        dates=pd.DatetimeIndex(samples["Date"]),
        counts=ref_counts,
        depth=depth,
        z=clr_transform(ref_counts, depth, eps),
        taxa=taxa,
        pseudocount=eps,
    )


def prepare_series(counts: np.ndarray, genera: np.ndarray, dc: DatasetConfig, ec: EvalConfig) -> dict:
    """Apply the frozen single-site calibration recipe to any (T, G) count matrix."""
    c = counts.T
    ref = reference_mask(c, dc.calibration_samples, dc.min_initial_prevalence)
    eps = calibration_pseudocount(c, ref, dc.calibration_samples, dc.pseudocount_quantile, dc.pseudocount_factor)
    depth = c.sum(axis=0)
    rc = c[ref].T
    rel = (rc[: dc.calibration_samples] / depth[: dc.calibration_samples, None]).mean(axis=0)
    tiers = pd.qcut(pd.Series(rel), list(ec.abundance_tiers), labels=list(ec.abundance_tier_labels)).astype(str).to_numpy()
    return dict(counts=rc, depth=depth, eps=eps, z=clr_transform(rc, depth, eps), genera=genera[ref], tiers=tiers)
