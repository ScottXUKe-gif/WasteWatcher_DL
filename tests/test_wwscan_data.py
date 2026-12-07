"""Unit and no-leakage tests for wwdl.wwscan_data."""

from __future__ import annotations

import numpy as np
import pandas as pd

from wwdl.wwscan_data import build_wwscan_panel, half_week_slots, parse_ktaxonomy, wwscan_site_series


def test_half_week_slots_mon_wed_vs_thu_sun():
    dates = pd.Series(pd.to_datetime(["2026-01-12", "2026-01-13", "2026-01-14", "2026-01-15", "2026-01-16", "2026-01-18"]))
    slots = half_week_slots(dates)
    assert slots.iloc[:3].nunique() == 1 and slots.iloc[0] == pd.Timestamp("2026-01-12")
    assert slots.iloc[3:].nunique() == 1 and slots.iloc[3] == pd.Timestamp("2026-01-15")


def test_build_wwscan_panel_prevalence_no_future_leakage():
    rng = np.random.default_rng(0)
    rows, counts = [], []
    dates = pd.date_range("2026-01-12", periods=14, freq="3D")
    for p, st in [("CA_A", "California"), ("CA_B", "California"), ("TX_A", "Texas")]:
        for d in dates:
            rows.append(dict(Sample=f"{p}_{d.strftime('%m%d')}", date=d, plant=p, state=st, city=p))
            c = rng.integers(10, 100, size=6).astype(float)
            # Taxon 5 is zero in first 6 slots and huge only in later slots
            if d < pd.Timestamp("2026-01-30"):
                c[5] = 0.0
            counts.append(c)
    samples = pd.DataFrame(rows)
    X = np.stack(counts)
    genera = np.array([f"g{i}" for i in range(6)])
    pn0, _, _, _ = build_wwscan_panel(samples, X, genera, min_train=4, min_prevalence=0.5, min_slot_sites=2)
    assert "g5" not in pn0.genera  # absent in first 4 slots -> excluded leak-free

    X_bad = X.copy()
    X_bad[samples["date"] >= pd.Timestamp("2026-02-01"), :] *= 50.0
    pn1, _, _, _ = build_wwscan_panel(samples, X_bad, genera, min_train=4, min_prevalence=0.5, min_slot_sites=2)
    assert np.array_equal(pn0.genera, pn1.genera)
    np.testing.assert_allclose(pn0.clr[:, :4], pn1.clr[:, :4], equal_nan=True)

    series = wwscan_site_series(samples, X, genera, min_dates=10)
    assert len(series) == 3 and all(len(s.dates) == 14 for s in series)


def test_parse_ktaxonomy_synthetic(tmp_path):
    kt = tmp_path / "ktaxonomy.tsv"
    kt.write_text(
        "1\t|\t1\t|\tR\t|\t0\t|\troot\n"
        "10239\t|\t1\t|\tD\t|\t1\t|\tViruses\n"
        "2731619\t|\t10239\t|\tC\t|\t2\t|\tCaudoviricetes\n"
        "99999\t|\t2731619\t|\tG\t|\t3\t|\tFakePhage\n"
    )
    tax = parse_ktaxonomy(["99999"], path=kt)
    assert tax.loc["99999", "domain"] == "Viruses"
    assert tax.loc["99999", "class"] == "Caudoviricetes"
    assert tax.loc["99999", "genus"] == "FakePhage"
