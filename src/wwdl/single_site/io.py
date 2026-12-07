"""Single-site raw data readers: AnnData h5ad and multi-plant count tables."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

TAXONOMY_RANKS = ("Superkingdom", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")


@dataclass(frozen=True)
class RawCounts:
    """Deduplicated raw counts (n_taxa, n_samples) with taxa and sample metadata."""

    counts: np.ndarray
    taxa: pd.DataFrame
    samples: pd.DataFrame


@dataclass
class PlantSeries:
    """One plant's raw genus count series (T, G) in date order."""

    plant: str
    campaign: str
    city: str
    dates: pd.DatetimeIndex
    counts: np.ndarray
    genera: np.ndarray

    @property
    def name(self) -> str:
        return f"{self.plant} {self.campaign}"


def _decode(group: h5py.Group, key: str) -> np.ndarray:
    item = group[key]
    if isinstance(item, h5py.Group):
        cats = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in item["categories"][()]])
        codes = item["codes"][()]
        return np.where(codes < 0, "", cats[np.clip(codes, 0, None)])
    values = item[()]
    if values.dtype.kind in "SO":
        return np.array([v.decode() if isinstance(v, bytes) else str(v) for v in values])
    return values


def _frame(group: h5py.Group) -> pd.DataFrame:
    index_key = group.attrs["_index"]
    index_key = index_key.decode() if isinstance(index_key, bytes) else index_key
    cols = [k for k in group.keys() if k != index_key and k != "__categories"]
    frame = pd.DataFrame({k: _decode(group, k) for k in cols})
    frame.index = pd.Index(_decode(group, index_key).astype(str), name=index_key)
    return frame


def _matrix(group: h5py.Group | h5py.Dataset) -> np.ndarray:
    if isinstance(group, h5py.Dataset):
        return np.asarray(group[()], dtype=float)
    kind = group.attrs["encoding-type"]
    kind = kind.decode() if isinstance(kind, bytes) else kind
    cls = sparse.csr_matrix if kind == "csr_matrix" else sparse.csc_matrix
    return cls(
        (group["data"][()], group["indices"][()], group["indptr"][()]), shape=tuple(group.attrs["shape"])
    ).toarray()


def read_h5ad_counts(path: str | Path) -> RawCounts:
    """Read an AnnData h5ad file (obs = taxa, var = samples), collapsing identical duplicate taxIDs."""
    with h5py.File(path, "r") as f:
        taxa, samples, counts = _frame(f["obs"]), _frame(f["var"]), _matrix(f["X"])
    duplicated = taxa.index.duplicated(keep=False)
    if duplicated.any():
        for tid in taxa.index[duplicated].unique():
            rows = counts[taxa.index == tid]
            if not (rows == rows[0]).all():
                raise ValueError(f"Repeated taxID {tid} has non-identical counts")
    keep = ~taxa.index.duplicated()
    taxa = taxa.loc[keep].replace({"nan": "", "NaN": "", "None": ""})
    taxa.index.name = "taxon_id"
    samples = samples.copy()
    samples["Date"] = pd.to_datetime(samples["Date"], format="%m/%d/%y")
    samples.index.name = "sample_id"
    counts = counts[keep]
    if not (np.isfinite(counts).all() and (counts >= 0).all()):
        raise ValueError("Counts must be finite and nonnegative")
    return RawCounts(counts=counts, taxa=taxa, samples=samples)


def deepest_rank(taxa: pd.DataFrame) -> pd.Series:
    """Most specific non-empty taxonomic rank for each taxon ('none' if unannotated)."""
    out = pd.Series("none", index=taxa.index, dtype=object)
    for rank in TAXONOMY_RANKS:
        if rank in taxa.columns:
            out[taxa[rank].ne("")] = rank
    return out


def tx_plant_series(samples: pd.DataFrame, counts: np.ndarray, genera: np.ndarray, min_dates: int) -> list[PlantSeries]:
    """Group sample table (plant, campaign, city, date) into per-(plant, campaign) PlantSeries."""
    out = []
    for (plant, campaign), g in samples.groupby(["plant", "campaign"], sort=True):
        days = pd.DatetimeIndex(sorted(g.date.unique()))
        if len(days) < min_dates:
            continue
        rows = np.stack([counts[g.index[g.date == d]].sum(axis=0) for d in days])
        out.append(PlantSeries(str(plant), str(campaign), str(g.city.iloc[0]), days, rows, genera))
    return out
