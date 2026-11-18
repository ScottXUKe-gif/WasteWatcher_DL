"""Texas wastewater Bracken genus data: long CSV -> cached sample table + count matrix.

Source: data/raw/tx_bracken_genus_data.csv (one row per genus x sample).
Cache:  data/processed/tx_samples.csv      one row per sample
        data/processed/tx_genus_counts.npz counts (S, G), sample ids, genus ids, taxonomy
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

RANKS = ["domain", "kingdom", "phylum", "class", "order", "family", "genus"]

# Approximate city-center coordinates (lon, lat), for map markers only.
CITY_LONLAT = {
    "El Paso": (-106.44, 31.76),
    "Houston": (-95.37, 29.76),
    "Austin": (-97.74, 30.27),
    "Brownsville": (-97.50, 25.90),
    "Wichita Falls": (-98.49, 33.91),
    "Lubbock": (-101.86, 33.58),
    "Baytown": (-94.98, 29.74),
    "Missouri City": (-95.54, 29.62),
    "Humble": (-95.26, 29.99),
    "Laredo": (-99.51, 27.53),
}


def _read_long(csv_path: Path) -> pd.DataFrame:
    cols = ["OTU", "Sample", "Abundance", "Collection_Date", "geo_loc_name", "SampleSums"] + RANKS
    return pd.read_csv(csv_path, usecols=cols, escapechar="\\",
                       dtype={"OTU": str, "Sample": str, "geo_loc_name": str})


def _city(geo: pd.Series) -> pd.Series:
    """'USA: Houston, TX' / 'USA:Lubbock, TX' -> 'Houston'."""
    return geo.str.replace(r"^USA:\s*", "", regex=True).str.replace(r",\s*TX$", "", regex=True).str.strip()


def build_cache(root: Path) -> None:
    long = _read_long(root / "data/raw/tx_bracken_genus_data.csv")
    long["date"] = pd.to_datetime(long.Collection_Date)

    samples = (long.drop_duplicates("Sample")[["Sample", "date", "geo_loc_name", "SampleSums"]]
               .assign(city=lambda d: _city(d.geo_loc_name))
               .drop(columns="geo_loc_name")
               .sort_values(["city", "date", "Sample"]).reset_index(drop=True))
    dom = long.pivot_table(index="Sample", columns="domain", values="Abundance", aggfunc="sum", fill_value=0)
    for d in dom.columns:
        samples[f"frac_{d}"] = samples.Sample.map(dom[d] / dom.sum(axis=1)).fillna(0.0)

    taxa = long.drop_duplicates("OTU").set_index("OTU")[RANKS].sort_index()
    s_idx = pd.Index(samples.Sample)
    g_idx = pd.Index(taxa.index)
    counts = np.zeros((len(s_idx), len(g_idx)), dtype=np.float64)
    counts[s_idx.get_indexer(long.Sample), g_idx.get_indexer(long.OTU)] = long.Abundance.to_numpy(float)

    out = root / "data/processed"
    out.mkdir(parents=True, exist_ok=True)
    samples.to_csv(out / "tx_samples.csv", index=False)
    np.savez_compressed(out / "tx_genus_counts.npz", counts=counts,
                        samples=s_idx.to_numpy().astype("U16"), genera=g_idx.to_numpy().astype("U16"),
                        taxonomy=taxa.to_numpy().astype("U64"), ranks=np.array(RANKS))


def attach_plants(samples: pd.DataFrame, root: str | Path) -> pd.DataFrame:
    """Add plant ID (ENA sample_title, e.g. 'HOU R5') and campaign to the sample table.

    Requires data/raw/sra_metadata/ena_runs.tsv from data/bin/fetch_tx_sra_metadata.py.
    """
    meta = pd.read_csv(Path(root) / "data/raw/sra_metadata/ena_runs.tsv", sep="\t", dtype=str)
    title = meta.set_index("run_accession").sample_title
    out = samples.copy()
    out["plant"] = out.Sample.map(title)
    if out.plant.isna().any():
        raise ValueError(f"{out.plant.isna().sum()} samples have no plant ID")
    out["campaign"] = np.where(out.date < "2024-01-01", "2022-23", "2024")
    return out


def load_tx(root: str | Path, rebuild: bool = False):
    """Return (samples DataFrame, counts (S, G), taxonomy DataFrame indexed by genus taxID)."""
    root = Path(root)
    cache = root / "data/processed/tx_genus_counts.npz"
    if rebuild or not cache.exists():
        build_cache(root)
    samples = pd.read_csv(root / "data/processed/tx_samples.csv", parse_dates=["date"])
    z = np.load(cache)
    if not np.array_equal(z["samples"], samples.Sample.to_numpy().astype("U16")):
        raise ValueError("sample order in cache does not match tx_samples.csv")
    taxonomy = pd.DataFrame(z["taxonomy"], index=z["genera"], columns=z["ranks"])
    return samples, z["counts"], taxonomy
