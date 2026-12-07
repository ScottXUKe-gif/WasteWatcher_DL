"""ADR-017a: deterministically freeze 10 TX runs (5 from 2022-23, 5 from 2024) for the pipeline-bridging check."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from wwdl.tx_data import attach_plants, load_tx

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/external/wastewaterscan/tx_bridge_10.tsv"


def main() -> None:
    samples, counts, _ = load_tx(ROOT)
    samples = attach_plants(samples, ROOT)
    samples["total_bracken_reads"] = counts.sum(axis=1)

    rows = []
    used_plants: set[str] = set()
    for camp in ("2022-23", "2024"):
        sub = samples[samples["campaign"] == camp]
        # Pick 5 distinct plants with largest observation count (tie-broken alphabetically)
        cand_plants = (
            sub.groupby("plant")["Sample"].count().reset_index(name="n")
            .sort_values(["n", "plant"], ascending=[False, True])["plant"].tolist()
        )
        picked = [p for p in cand_plants if p not in used_plants][:5]
        used_plants.update(picked)
        for p in picked:
            g = sub[sub["plant"] == p].sort_values("total_bracken_reads").reset_index(drop=True)
            r = g.iloc[len(g) // 2]
            rows.append(dict(
                run_accession=r["Sample"], plant=r["plant"], city=r["city"],
                campaign=r["campaign"], collection_date=str(r["date"].date()),
                orig_bracken_reads=int(r["total_bracken_reads"]),
            ))

    df = pd.DataFrame(rows)
    df.to_csv(OUT, sep="\t", index=False)
    print(f"Frozen tx_bridge_10.tsv ({len(df)} runs across {df['plant'].nunique()} distinct plants):")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
