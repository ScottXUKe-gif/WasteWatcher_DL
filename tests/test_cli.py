"""End-to-end tests for the unified wwdl CLI (wwdl qc and wwdl forecast)."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

from wwdl.cli import main as cli_main


def test_cli_qc_flags_injected_sample_anomaly(tmp_path):
    rng = np.random.default_rng(11)
    plants = [f"P{i}" for i in range(6)]
    cities = ["C0", "C0", "C0", "C1", "C1", "C1"]
    dates = pd.date_range("2025-01-06", periods=14, freq="7D")
    G = 40
    meta_rows, count_rows = [], []
    base = np.exp(rng.normal(4.5, 0.6, size=G))
    for pi, (p, c) in enumerate(zip(plants, cities)):
        for wi, d in enumerate(dates):
            sid = f"{p}_{wi:02d}"
            meta_rows.append(dict(sample=sid, plant=p, city=c, date=str(d.date())))
            lam = base * np.exp(rng.normal(0, 0.15, size=G))
            if p == "P0" and wi == 7:  # inject massive compositional anomaly at normal depth
                lam[:10] *= 15.0
                lam[10:20] /= 15.0
            count_rows.append(rng.poisson(lam))

    counts_csv = tmp_path / "counts.csv"
    meta_csv = tmp_path / "meta.csv"
    out_dir = tmp_path / "qc_out"
    pd.DataFrame(count_rows, index=[r["sample"] for r in meta_rows], columns=[f"G{g}" for g in range(G)]).to_csv(counts_csv)
    pd.DataFrame(meta_rows).to_csv(meta_csv, index=False)

    cli_main(["qc", "--counts", str(counts_csv), "--meta", str(meta_csv), "--out", str(out_dir), "--folds", "3"])
    scores = pd.read_csv(out_dir / "qc_scores.csv")
    flags = pd.read_csv(out_dir / "qc_flags.csv")
    assert (out_dir / "qc_summary.png").exists()
    assert len(scores) > 0
    assert "P0_07" in set(flags["samples"])


def test_cli_forecast_pln_and_v1(tmp_path):
    rng = np.random.default_rng(5)
    T, G = 20, 25
    dates = pd.date_range("2025-01-01", periods=T, freq="7D")
    counts = rng.poisson(200.0, size=(T, G))
    counts_csv = tmp_path / "site.csv"
    pd.DataFrame(counts, index=[str(d.date()) for d in dates], columns=[f"T{g}" for g in range(G)]).to_csv(counts_csv)

    for model in ("pln", "v1", "ses"):
        out_dir = tmp_path / f"fc_{model}"
        cli_main(["forecast", "--counts", str(counts_csv), "--out", str(out_dir), "--model", model])
        fc = pd.read_csv(out_dir / "next_step_forecast.csv")
        params = json.loads((out_dir / "fit_params.json").read_text())
        assert len(fc) == G and np.isfinite(fc["clr_forecast"]).all()
        assert abs(fc["clr_forecast"].mean()) < 1e-9
        assert params["model"] == model
