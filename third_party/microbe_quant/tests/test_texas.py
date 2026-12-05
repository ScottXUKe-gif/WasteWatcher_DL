import numpy as np
import pandas as pd
import pytest

from microbe_quant.data.texas import attach_plants, city_of, long_to_wide, plant_series
from microbe_quant.evaluation.metrics import cluster_indices, cluster_reduction


def toy_long():
    rows = []
    meta = [("R1", "2022-06-01", "USA: Houston, TX"), ("R2", "2022-06-01", "USA: Houston, TX"),
            ("R3", "2022-06-08", "USA:Lubbock, TX"), ("R4", "2024-03-01", "USA: Houston, TX")]
    for k, (s, date, loc) in enumerate(meta):
        for otu, a in [("10", 5 + k), ("20", 1)]:
            rows.append(dict(OTU=otu, Sample=s, Abundance=a, Collection_Date=date, geo_loc_name=loc))
    return pd.DataFrame(rows)


def test_city_of_handles_both_spellings():
    assert city_of(pd.Series(["USA: Houston, TX", "USA:Lubbock, TX"])).tolist() == ["Houston", "Lubbock"]


def test_long_to_wide_counts_and_order():
    samples, counts, genera = long_to_wide(toy_long())
    assert samples.Sample.tolist() == ["R1", "R2", "R3", "R4"] and genera.tolist() == ["10", "20"]
    np.testing.assert_array_equal(counts[:, 0], [5, 6, 7, 8])
    assert samples.city.tolist() == ["Houston", "Houston", "Lubbock", "Houston"]


def test_plants_campaigns_and_same_date_merge():
    samples, counts, genera = long_to_wide(toy_long())
    runs = pd.DataFrame({"run_accession": ["R1", "R2", "R3", "R4"],
                         "sample_title": ["HOU A", "HOU A", "LB", "HOU A"]})
    s = attach_plants(samples, runs, "2024-01-01")
    assert s.campaign.tolist() == ["2022-23", "2022-23", "2022-23", "2024"]
    series = plant_series(s, counts, genera, min_dates=1)
    hou = [x for x in series if x.name == "HOU A 2022-23"][0]
    np.testing.assert_array_equal(hou.counts, [[11, 2]])          # R1 + R2 summed on the same date
    assert len(plant_series(s, counts, genera, min_dates=2)) == 0  # every series has a single date


def test_attach_plants_rejects_unknown_runs():
    samples, _, _ = long_to_wide(toy_long())
    with pytest.raises(ValueError):
        attach_plants(samples, pd.DataFrame({"run_accession": ["R1"], "sample_title": ["X"]}), "2024-01-01")


def test_cluster_reduction_known_values():
    f, c = np.array([0.9, 0.9, 0.9]), np.array([1.0, 1.0, 1.0])
    r = cluster_reduction(f, c, cluster_indices(np.random.default_rng(0), 3, 500))
    assert r["reduction"] == pytest.approx(0.1) and r["ci_low"] == pytest.approx(0.1) and r["p_one_sided"] == 0.0
    assert r["clusters_won"] == 3
    r2 = cluster_reduction(c, f, cluster_indices(np.random.default_rng(0), 3, 500))
    assert r2["reduction"] < 0 and r2["p_one_sided"] == 1.0
