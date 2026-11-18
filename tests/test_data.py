"""Sanity checks on the real data file; skipped if it is not present."""
from pathlib import Path

import numpy as np
import pytest

from wwdl.data import load_nhv

PATH = Path(__file__).resolve().parents[1] / "data/raw/nhv_filtered.h5ad"
pytestmark = pytest.mark.skipif(not PATH.exists(), reason="real data not present")


@pytest.fixture(scope="module")
def ds():
    return load_nhv(PATH)


def test_covariates_have_no_missing_values(ds):
    assert not np.isnan(ds.env).any()


def test_weekly_and_chronological(ds):
    gaps = np.diff(ds.dates.values).astype("timedelta64[D]").astype(int)
    assert (gaps > 0).all() and (gaps <= 14).all()


def test_counts_nonnegative_and_shape(ds):
    assert ds.counts.shape == (42, 20054)
    assert (ds.counts >= 0).all()


TX = Path(__file__).resolve().parents[1] / "data/raw/tx_bracken_genus_data.csv"


@pytest.mark.skipif(not TX.exists(), reason="TX data not present")
def test_tx_cache_matches_source():
    from wwdl.tx_data import CITY_LONLAT, load_tx

    samples, counts, taxonomy = load_tx(TX.parents[2])
    assert counts.shape == (826, 4448) and len(taxonomy) == 4448
    assert np.allclose(counts.sum(1), samples.SampleSums.to_numpy(), rtol=1e-6)
    assert set(samples.city) <= set(CITY_LONLAT)
    fr = samples.filter(like="frac_").sum(1)
    assert np.allclose(fr, 1.0)


META = Path(__file__).resolve().parents[1] / "data/raw/sra_metadata/ena_runs.tsv"


@pytest.mark.skipif(not (TX.exists() and META.exists()), reason="TX metadata not present")
def test_every_sample_has_a_plant_inside_its_city():
    from wwdl.tx_data import attach_plants, load_tx

    samples, _, _ = load_tx(TX.parents[2])
    s = attach_plants(samples, TX.parents[2])
    assert s.plant.notna().all()
    assert (s.groupby("plant").city.nunique() == 1).all()  # a plant never spans two cities
    assert s.plant.nunique() == 25
