"""End-to-end and leakage tests for the unified wwdl CLI (wwdl qc and wwdl forecast)."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

from wwdl.cli import main as cli_main
from wwdl.qc_tool import run_panel_qc


def _make_qc_data(seed: int = 11):
    rng = np.random.default_rng(seed)
    plants = [f"P{i}" for i in range(6)]
    cities = ["C0", "C0", "C0", "C1", "C1", "C1"]
    dates = pd.date_range("2025-01-06", periods=14, freq="7D")
    G = 40
    meta_rows, count_rows = [], []
    base = np.exp(rng.normal(4.5, 0.6, size=G))
    for p, c in zip(plants, cities):
        for wi, d in enumerate(dates):
            sid = f"{p}_{wi:02d}"
            meta_rows.append(dict(sample=sid, plant=p, city=c, date=str(d.date())))
            lam = base * np.exp(rng.normal(0, 0.15, size=G))
            if p == "P0" and wi == 7:
                lam[:10] *= 15.0
                lam[10:20] /= 15.0
            count_rows.append(rng.poisson(lam))
    counts_df = pd.DataFrame(count_rows, index=[r["sample"] for r in meta_rows], columns=[f"G{g}" for g in range(G)])
    meta_df = pd.DataFrame(meta_rows)
    return counts_df, meta_df


def test_cli_qc_flags_injected_sample_anomaly(tmp_path):
    counts_df, meta_df = _make_qc_data()
    counts_csv, meta_csv, out_dir = tmp_path / "counts.csv", tmp_path / "meta.csv", tmp_path / "qc_out"
    counts_df.to_csv(counts_csv)
    meta_df.to_csv(meta_csv, index=False)

    cli_main(["qc", "--counts", str(counts_csv), "--meta", str(meta_csv), "--out", str(out_dir), "--folds", "3"])
    scores = pd.read_csv(out_dir / "qc_scores.csv")
    flags = pd.read_csv(out_dir / "qc_flags.csv")
    assert (out_dir / "qc_summary.png").exists()
    assert len(scores) > 0
    assert "P0_07" in set(flags["samples"])


def test_qc_tool_fold_prevalence_is_strictly_leak_free():
    counts_df, meta_df = _make_qc_data(seed=19)
    # Add a borderline taxon present in ~50% of cells; flipping held-out fold-0 cells must not alter other test scores in fold 0
    counts_df["borderline"] = 0
    counts_df.iloc[::2, -1] = 50
    s0, _ = run_panel_qc(counts_df, meta_df, folds=3, min_prevalence=0.5, seed=0)
    f0_samples = s0.loc[s0["fold"] == 0, "samples"].tolist()
    corrupt = counts_df.copy()
    # Zero out every taxon in one held-out fold-0 cell and flip borderline in all fold-0 cells
    corrupt.loc[f0_samples, "borderline"] = 999
    corrupt.loc[f0_samples[0], :] = 0
    s1, _ = run_panel_qc(corrupt, meta_df, folds=3, min_prevalence=0.5, seed=0)
    # Fold-0 taxon count and scores for uncorrupted fold-0 samples must be bit-identical
    a = s0[(s0["fold"] == 0) & (s0["samples"] != f0_samples[0])].set_index("samples").sort_index()
    b = s1[(s1["fold"] == 0) & (s1["samples"] != f0_samples[0])].set_index("samples").sort_index()
    assert (a["n_taxa_fold"] == b["n_taxa_fold"]).all()
    np.testing.assert_allclose(a["q_per_genus"], b["q_per_genus"], atol=1e-12)


def test_cli_forecast_pln_v1_ses_and_horizon_validation(tmp_path):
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
        if model == "pln":
            assert params["horizon_days"] == 7.0
        else:
            assert params["horizon_step"] == "next_observation"
            assert "horizon_days" not in params

    # Explicitly setting --horizon-days on v1 or ses must raise ValueError rather than silently ignoring it
    for bad_model in ("v1", "ses"):
        with pytest.raises(ValueError, match="only supported for --model pln"):
            cli_main(["forecast", "--counts", str(counts_csv), "--out", str(tmp_path / "bad"), "--model", bad_model, "--horizon-days", "28"])

    # A zero-depth sample must be rejected explicitly instead of producing NaN CLR values
    zc = counts.copy()
    zc[3] = 0
    zero_csv = tmp_path / "site_zero.csv"
    pd.DataFrame(zc, index=[str(d.date()) for d in dates], columns=[f"T{g}" for g in range(G)]).to_csv(zero_csv)
    with pytest.raises(ValueError, match="zero total counts"):
        cli_main(["forecast", "--counts", str(zero_csv), "--out", str(tmp_path / "zero"), "--model", "pln"])


def test_fold_signs_align_on_shared_genera_when_fold_taxa_differ():
    from wwdl.qc_tool import _fold_signs
    rng = np.random.default_rng(3)
    W0 = rng.normal(size=(30, 3))
    cols0 = np.arange(30)
    cols = np.arange(4, 34)  # fold kept a different but overlapping genus set (26 shared)
    W = np.vstack([W0[4:30], rng.normal(size=(4, 3))]) * np.array([-1.0, 1.0, -1.0])
    sgn = _fold_signs(cols, W[:, :2], cols0, W0)  # this fold also has a smaller K
    np.testing.assert_array_equal(sgn, [-1.0, 1.0])
