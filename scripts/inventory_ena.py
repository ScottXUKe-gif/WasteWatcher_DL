"""ADR-009 probe B: longitudinal wastewater series in ENA run metadata, by protocol class (no reads).

Usage: python scripts/inventory_ena.py experiments/data_inventory_v1/config.yaml
Writes <config dir>/tables/{runs_classified,series,summary,studies}.csv and figures/series_by_protocol.png.
"""

import csv
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
RNA_SOURCES = {"METATRANSCRIPTOMIC", "TRANSCRIPTOMIC", "VIRAL RNA", "TRANSCRIPTOMIC SINGLE CELL"}
COLORS = {"hybrid_capture_dna": "#257de0", "hybrid_capture_rna": "#f2a600", "shotgun_dna": "#f47230", "rna": "#00b894"}


AMPLICON = {"PCR", "RT-PCR"}
MONTHS = r"jan(uary)?|feb(ruary)?|mar(ch)?|apr(il)?|may|june?|july?|aug(ust)?|sept?(ember)?|oct(ober)?|nov(ember)?|dec(ember)?"


def protocol(r):
    """One class per run from library_strategy / selection / source (ADR-009 probe B, step 1). Amplicon first."""
    if r.library_selection in AMPLICON:
        return "other"
    rna = r.library_source in RNA_SOURCES or r.library_selection in ("cDNA", "cDNA_randomPriming")
    if r.library_strategy == "Targeted-Capture" or r.library_selection == "Hybrid Selection":
        return "hybrid_capture_rna" if rna else "hybrid_capture_dna"
    if rna:
        return "rna"
    if r.library_strategy == "WGS" and r.library_selection in ("RANDOM", "RANDOM PCR") and r.library_source in ("METAGENOMIC", "GENOMIC"):
        return "shotgun_dna"
    return "other"


def title_stem(t):
    """Sample title without dates, month names and numbers: what stays constant across a site's samples."""
    t = str(t).lower() if pd.notna(t) else ""
    t = re.sub(r"\d{4}[-_/]?\d{1,2}[-_/]?\d{1,2}", " ", t)
    t = re.sub(rf"(?<![a-z])({MONTHS})(?![a-z])", " ", t)
    t = re.sub(r"\d+", "#", t)
    return re.sub(r"[^a-z#]+", " ", t).strip()


def site_keys(runs):
    """Site = stated coordinates + title stem. Flag the key as inferred when the title stem splits a coordinate."""
    ll = np.where(runs.lat.notna() & runs.lon.notna(),
                  "ll:" + runs.lat.astype(float).round(3).astype(str) + "," + runs.lon.astype(float).round(3).astype(str), "ll:na")
    stem = runs.sample_title.map(title_stem)
    key = pd.Series(ll, index=runs.index) + "|" + stem
    n_stems = pd.Series(stem.values, index=runs.index).groupby([runs.study_accession, ll]).transform("nunique")
    return key, (n_stems > 1) | (ll == "ll:na")


def main(cfg_path):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    out = Path(cfg_path).parent
    (out / "tables").mkdir(parents=True, exist_ok=True); (out / "figures").mkdir(exist_ok=True)
    runs = pd.concat([pd.read_csv(ROOT / f, sep="\t", quoting=csv.QUOTE_NONE, dtype=str) for f in cfg["inputs"]])
    runs = runs.drop_duplicates("run_accession")
    runs["protocol"] = runs.apply(protocol, axis=1)
    runs["site"], runs["site_inferred"] = site_keys(runs)
    runs["date"] = pd.to_datetime(runs.collection_date.str[:10], errors="coerce")
    runs["reads"] = pd.to_numeric(runs.read_count, errors="coerce")
    runs.to_csv(out / "tables/runs_classified.csv", index=False)
    ok = runs[runs.protocol != "other"].dropna(subset=["date"])
    ok = ok[ok.collection_date.str.len() >= 10]  # day-resolved dates only (year or month alone is not a date)
    g = ok.groupby(["study_accession", "protocol", "site"])
    series = g.agg(dates=("date", "nunique"), samples=("sample_accession", "nunique"), runs=("run_accession", "size"),
                   first=("date", "min"), last=("date", "max"), median_reads=("reads", "median"),
                   site_inferred=("site_inferred", "first"), study_title=("study_title", "first")).reset_index()
    series["span_weeks"] = (series["last"] - series["first"]).dt.days / 7
    series["median_gap_days"] = g.date.apply(lambda d: np.median(np.diff(np.sort(d.unique()))).astype("timedelta64[D]").astype(float)
                                             if d.nunique() > 1 else np.nan).to_numpy()
    series["longitudinal"] = series.dates >= cfg["min_dates"]
    lon = series[series.longitudinal]
    st = lon.groupby(["study_accession", "protocol"]).agg(series=("site", "size"), samples=("samples", "sum"),
                                                          median_dates=("dates", "median"), max_dates=("dates", "max"),
                                                          inferred_share=("site_inferred", "mean"), title=("study_title", "first")).reset_index()
    st["multi_site"] = st.series >= cfg["min_sites"]
    st["ours"] = st.study_accession.isin(cfg["our_studies"])
    series.sort_values(["protocol", "dates"], ascending=[True, False]).to_csv(out / "tables/series.csv", index=False)
    st.sort_values(["protocol", "samples"], ascending=[True, False]).to_csv(out / "tables/studies.csv", index=False)
    rows = []
    for p, x in st.groupby("protocol"):
        for scope, y in [("all", x), ("multi_site", x[x.multi_site]), ("multi_site_not_ours", x[x.multi_site & ~x.ours])]:
            rows.append(dict(protocol=p, scope=scope, studies=len(y), series=int(y.series.sum()), samples=int(y.samples.sum()),
                             median_series_dates=float(lon[lon.study_accession.isin(y.study_accession) & (lon.protocol == p)].dates.median()) if len(y) else np.nan,
                             inferred_site_share=float((y.inferred_share * y.series).sum() / max(y.series.sum(), 1))))
    sm = pd.DataFrame(rows)
    sm.to_csv(out / "tables/summary.csv", index=False)
    cap = sm[(sm.protocol == "hybrid_capture_dna") & (sm.scope == "multi_site_not_ours")]
    n_cap, k_cap = (int(cap.samples.iloc[0]), int(cap.studies.iloc[0])) if len(cap) else (0, 0)
    plan = "protocol-matched" if n_cap >= cfg["rule"]["min_samples"] and k_cap >= cfg["rule"]["min_studies"] else "cross-protocol"
    pd.DataFrame([dict(capture_multi_site_samples_not_ours=n_cap, capture_studies=k_cap, plan=plan)]).to_csv(out / "tables/decision.csv", index=False)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for p, c in COLORS.items():
        x = st[st.protocol == p]
        ax.scatter(x.series, x.median_dates, s=np.sqrt(x.samples) * 3, color=c, alpha=.7, edgecolor="k", lw=.3, label=p)
    ax.axvline(cfg["min_sites"] - .5, color="k", ls="--", lw=.7); ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("longitudinal series (sites with ≥ 20 dates) per study"); ax.set_ylabel("median dates per series")
    ax.legend(frameon=False, fontsize=8, title="marker area ∝ samples"); fig.tight_layout()
    fig.savefig(out / "figures/series_by_protocol.png", dpi=150)
    pd.set_option("display.width", 200)
    print(runs.protocol.value_counts().to_string()); print(sm.to_string(index=False)); print("plan:", plan, n_cap, k_cap)


if __name__ == "__main__":
    main(*sys.argv[1:])
