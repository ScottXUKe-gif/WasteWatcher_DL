"""Read the raw AnnData count file with h5py (no anndata dependency).

The file stores taxa as observations (rows) and samples as variables (columns).
Repeated taxIDs are verified to be identical and collapsed to one row.
"""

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
    """Deduplicated raw counts.

    counts: (n_taxa, n_samples) nonnegative counts.
    taxa: one row per taxon, indexed by taxID string, with taxonomy columns.
    samples: one row per sample with Date (datetime64), Location, Sample_Type and weather fields.
    """

    counts: np.ndarray
    taxa: pd.DataFrame
    samples: pd.DataFrame


def _decode(group: h5py.Group, key: str) -> np.ndarray:
    item = group[key]
    if isinstance(item, h5py.Group):  # categorical: codes + categories, code -1 = missing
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
    shape = tuple(group.attrs["shape"])
    return cls((group["data"][()], group["indices"][()], group["indptr"][()]), shape=shape).toarray()


def read_raw_counts(path: str | Path) -> RawCounts:
    """Load counts, collapsing identical repeated taxIDs (raises if repeats differ)."""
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
    """Most specific annotated rank for each taxon ('none' if unannotated)."""
    out = pd.Series("none", index=taxa.index, dtype=object)
    for rank in TAXONOMY_RANKS:
        out[taxa[rank].ne("")] = rank
    return out


def count_nesting(raw: RawCounts) -> dict:
    """Are higher-rank counts cumulative? Compare genus rows with the summed counts of their species rows.

    Cumulative (clade) counts imply genus >= species sum; direct assignment gives ratios far below 1.
    """
    rank = deepest_rank(raw.taxa).to_numpy()
    total = raw.counts.sum(axis=1)
    genus = raw.taxa["Genus"].to_numpy()
    species_sum = pd.Series(total[rank == "Species"]).groupby(genus[rank == "Species"]).sum()
    g = pd.DataFrame({"genus": genus[rank == "Genus"], "count": total[rank == "Genus"]})
    g["species_sum"] = g["genus"].map(species_sum).fillna(0.0)
    g = g[g["species_sum"] > 0]
    return {"genus_rows_with_species": int(len(g)),
            "fraction_genus_count_ge_species_sum": float((g["count"] >= g["species_sum"]).mean()),
            "median_ratio_genus_to_species_sum": float((g["count"] / g["species_sum"]).median())}
