"""ADR-017: freeze the 426-run WastewaterSCAN (PRJNA1438722) run list and 10-run pilot list."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT / "data/external/wastewaterscan"

STATE_ABBR = {
    "Alabama": "AL", "Alaska": "AK", "California": "CA", "Florida": "FL", "Georgia": "GA",
    "Maine": "ME", "Massachusetts": "MA", "Michigan": "MI", "Minnesota": "MN",
    "Nebraska": "NE", "Nevada": "NV", "Texas": "TX",
}
PILOT_STATES = ["Alaska", "California", "Florida", "Georgia", "Massachusetts", "Michigan", "Minnesota", "Nebraska", "Nevada", "Texas"]


def _short_site(country: str) -> tuple[str, str, str]:
    """'USA: California, San Jose, San Jose-Santa Clara...' -> (state, city, site_id)."""
    parts = [p.strip() for p in country.replace("USA:", "").split(",")]
    state, city = parts[0], parts[1]
    abbr = STATE_ABBR[state]
    slug = f"{abbr}_{city.replace(' ', '_').replace('County', '').strip('_')}"
    return state, city, slug


def main() -> None:
    df = pd.read_csv(DIR / "ena_runs.tsv", sep="\t", dtype={"run_accession": str})
    df["date"] = pd.to_datetime(df["collection_date"])
    parsed = df["country"].map(_short_site)
    df["state"] = [p[0] for p in parsed]
    df["city"] = [p[1] for p in parsed]
    df["site_id"] = [p[2] for p in parsed]
    n_dates = df.groupby("site_id")["date"].nunique()
    keep = sorted(n_dates[n_dates >= 20].index)
    sub = df[df["site_id"].isin(keep)].sort_values(["site_id", "date", "run_accession"]).reset_index(drop=True)
    sub.to_csv(DIR / "run_list.tsv", sep="\t", index=False)

    pilot_sites = (
        sub.groupby(["site_id", "state"], as_index=False)["read_count"].median()
        .sort_values(["state", "read_count"], ascending=[True, False])
    )
    chosen, seen = [], set()
    for r in pilot_sites.itertuples():
        if r.state in PILOT_STATES and r.state not in seen:
            seen.add(r.state)
            chosen.append(r.site_id)
    pilot_rows = []
    for sid in chosen[:10]:
        g = sub[sub["site_id"] == sid].sort_values("read_count").reset_index(drop=True)
        pilot_rows.append(g.iloc[len(g) // 2])
    pilot = pd.DataFrame(pilot_rows).reset_index(drop=True)
    pilot.to_csv(DIR / "pilot_10.tsv", sep="\t", index=False)

    print(f"Frozen run_list.tsv: {len(sub)} runs across {len(keep)} sites ({sub['state'].nunique()} states)")
    print(pilot[["run_accession", "site_id", "state", "collection_date", "read_count"]].to_string(index=False))


if __name__ == "__main__":
    main()
