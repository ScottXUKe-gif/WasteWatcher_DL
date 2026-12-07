"""ADR-017 Step 1: evaluate the 10-sample WastewaterSCAN pilot gate."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / "data/external/wastewaterscan/pilot_10.tsv"
PROC = ROOT / "data/processed/wwscan"
OUT = ROOT / "experiments/wwscan_val_v1/pilot"

VIRUS_PANEL = [
    "Mastadenovirus", "Rotavirus", "Enterovirus", "Norovirus", "Bocaparvovirus",
    "Alphapolyomavirus", "Betapolyomavirus", "Mamastrovirus", "Betacoronavirus", "Sapovirus",
]


def _kreport_classified_pct(path: Path) -> tuple[float, int, int]:
    """Return (classified_pct, classified_reads, total_reads) from a Kraken2 report."""
    uncl, cl = 0, 0
    for line in path.read_text().splitlines():
        parts = line.split("\t")
        if len(parts) < 6:
            continue
        rank, reads = parts[3].strip(), int(parts[1])
        if rank == "U":
            uncl = reads
        elif rank == "R":
            cl = reads
    tot = uncl + cl
    return (100.0 * cl / tot if tot else 0.0), cl, tot


def main() -> None:
    (OUT / "tables").mkdir(parents=True, exist_ok=True)
    pilot = pd.read_csv(PILOT, sep="\t", dtype={"run_accession": str})
    timing = pd.read_csv(OUT / "timing.tsv", sep="\t") if (OUT / "timing.tsv").exists() else pd.DataFrame()
    tmap = timing.set_index("run_accession").to_dict("index") if len(timing) else {}

    rows = []
    detected_viruses: set[str] = set()
    for r in pilot.itertuples():
        run = r.run_accession
        krep = PROC / "kreport" / f"{run}.kreport"
        brk = PROC / "bracken" / f"{run}.bracken"
        pct, cl, tot = _kreport_classified_pct(krep)
        bdf = pd.read_csv(brk, sep="\t")
        n_genera = int((bdf["new_est_reads"] >= 10).sum())
        tot_bracken = int(bdf["new_est_reads"].sum())
        v_hits = sorted(set(bdf.loc[bdf["new_est_reads"] >= 10, "name"].astype(str)) & set(VIRUS_PANEL))
        detected_viruses.update(v_hits)
        tm = tmap.get(run, {})
        rows.append(dict(
            run_accession=run, site_id=r.site_id, state=r.state, collection_date=r.collection_date,
            classified_pct=pct, classified_reads=cl, total_reads=tot,
            n_bracken_genera=n_genera, bracken_reads=tot_bracken,
            n_virus_panel_hits=len(v_hits), virus_hits=",".join(v_hits),
            dl_sec=tm.get("dl_sec", np.nan), k2_sec=tm.get("k2_sec", np.nan),
            bracken_sec=tm.get("bracken_sec", np.nan), total_sec=tm.get("total_sec", np.nan),
        ))

    res = pd.DataFrame(rows)
    res.to_csv(OUT / "tables/pilot_metrics.csv", index=False)

    med_pct = float(res["classified_pct"].median())
    med_gen = float(res["n_bracken_genera"].median())
    n_vhits = len(detected_viruses)
    mean_sec = float(res["total_sec"].mean()) if res["total_sec"].notna().any() else np.nan

    gates = pd.DataFrame([
        dict(gate="1_classified_pct_ge_20", value=med_pct, threshold=20.0, passed=bool(med_pct >= 20.0)),
        dict(gate="2a_median_genera_ge_300", value=med_gen, threshold=300.0, passed=bool(med_gen >= 300.0)),
        dict(gate="2b_virus_panel_ge_5", value=float(n_vhits), threshold=5.0, passed=bool(n_vhits >= 5)),
        dict(gate="3_mean_sec_le_180", value=mean_sec, threshold=180.0, passed=bool(np.isfinite(mean_sec) and mean_sec <= 180.0)),
    ])
    gates.to_csv(OUT / "tables/gates.csv", index=False)

    print(res[["run_accession", "site_id", "classified_pct", "n_bracken_genera", "n_virus_panel_hits", "total_sec"]].round(2).to_string(index=False))
    print("\nDetected panel viruses:", sorted(detected_viruses))
    print("\nPilot gates:")
    print(gates.to_string(index=False))
    if not gates["passed"].all():
        raise SystemExit(1)


if __name__ == "__main__":
    main()
