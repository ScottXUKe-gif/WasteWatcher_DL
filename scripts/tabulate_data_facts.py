"""Paper-1 data facts for the TX panels: panel sizes and the count floor (outline, "Data").

Usage: python scripts/tabulate_data_facts.py
Writes experiments/data_facts_v1/tables/{panels,plants,count_floor,count_floor_genus}.csv and
figures/count_floor.png. Descriptive only: no model, no gate. Panels are built exactly as in impute_v1a
(experiments/impute_v1a/config.yaml) and sentinel_v1 (ADR-007a start week).
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

from wwdl.transform import adaptive_pseudocount
from wwdl.tx_data import attach_plants, load_tx
from wwdl.tx_panel import build_panel

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "experiments/data_facts_v1"


def panel_counts(s, X, genera, camp, cfg):
    """Summed raw counts (observed plant-weeks x panel genera), as build_panel sums them."""
    p = build_panel(s, X, genera, camp, cfg["min_weeks"], cfg["min_train"][camp], cfg["min_prevalence"],
                    cfg["n_fm_genera"])
    sc = s[(s.campaign == camp) & s.plant.isin(p.plants)].copy()
    sc["week"] = sc.date.dt.to_period("W-SUN").dt.start_time
    raw = np.zeros((len(p.plants), len(p.weeks), X.shape[1]))
    np.add.at(raw, (pd.Index(p.plants).get_indexer(sc.plant), p.weeks.get_indexer(sc.week)), X[sc.index.to_numpy()])
    keep = np.isin(genera, p.genera)
    return p, raw[p.obs][:, keep]


def main():
    cfg = yaml.safe_load((ROOT / "experiments/impute_v1a/config.yaml").read_text())["real"]
    scfg = yaml.safe_load((ROOT / "experiments/sentinel_v1/config.yaml").read_text())
    s, X, tax = load_tx(ROOT)
    s = attach_plants(s, ROOT)
    genera = tax.index.to_numpy()
    pos_all = X[X > 0]

    panels, floors, per_genus, plant_sets = [], [], [], {}
    for camp in cfg["campaigns"]:
        p, C = panel_counts(s, X, genera, camp, cfg)
        start = int(np.argmax(p.obs.mean(0) >= scfg["panel_start_min_coverage"]))
        plant_sets[camp] = set(p.plants)
        panels.append(dict(campaign=camp, plants=len(p.plants), cities=len(set(p.cities)), weeks=len(p.weeks),
                           observed_plant_weeks=int(p.obs.sum()), panel_genera=len(p.genera),
                           first_week=p.weeks[0].date(), last_week=p.weeks[-1].date(),
                           sentinel_start_index=start, sentinel_weeks=len(p.weeks) - start,
                           sentinel_observed_plant_weeks=int(p.obs[:, start:].sum()),
                           samples_attached=int((s.campaign == camp).sum()),
                           plants_attached=int(s[s.campaign == camp].plant.nunique())))
        delta = adaptive_pseudocount(C)
        med = np.median(C, axis=0)
        floors.append(dict(campaign=camp, min_positive_count=C[C > 0].min(),
                           pseudocount_min=delta.min(), pseudocount_median=np.median(delta),
                           pseudocount_max=delta.max(), frac_cells_zero=float((C == 0).mean()),
                           genus_median_count_median=float(np.median(med)),
                           frac_genera_median_le5=float((med <= 5).mean()),
                           frac_genera_median_le10=float((med <= 10).mean())))
        per_genus.append(pd.DataFrame(dict(campaign=camp, genus=p.genera, median_count=med,
                                           zero_frac=(C == 0).mean(axis=0))))
    both = plant_sets["2022-23"] & plant_sets["2024"]
    plants = pd.DataFrame([dict(raw_plants_attached=s.plant.nunique(), raw_samples=len(s), raw_genera=X.shape[1],
                                panel_plants_distinct=len(plant_sets["2022-23"] | plant_sets["2024"]),
                                panel_plants_in_both=len(both), raw_min_positive_count=pos_all.min(),
                                raw_frac_positive_below_10=float((pos_all < 10).mean()))])

    (OUT / "tables").mkdir(parents=True, exist_ok=True)
    (OUT / "figures").mkdir(parents=True, exist_ok=True)
    pd.DataFrame(panels).to_csv(OUT / "tables/panels.csv", index=False)
    plants.to_csv(OUT / "tables/plants.csv", index=False)
    pd.DataFrame(floors).to_csv(OUT / "tables/count_floor.csv", index=False)
    g = pd.concat(per_genus)
    g.to_csv(OUT / "tables/count_floor_genus.csv", index=False)
    print(pd.DataFrame(panels).T, plants.T, pd.DataFrame(floors).T, sep="\n\n")

    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
    v = np.log10(pos_all)
    ax[0].hist(v, bins=np.linspace(0, v.max(), 80), color="#3b6ea8")
    ax[0].axvline(1, color="k", ls="--", lw=1, label="10 reads")
    ax[0].set(yscale="log", xlabel="log10 positive raw count (all TX samples × genera)", ylabel="cells")
    ax[0].legend()
    for camp, c in zip(cfg["campaigns"], ["#3b6ea8", "#c77c2e"]):
        m = g[g.campaign == camp].median_count
        ax[1].hist(np.log10(m + 1), bins=50, alpha=0.6, color=c, label=f"{camp} ({len(m)} genera)")
    ax[1].set(xlabel="log10(1 + per-genus median panel count)", ylabel="genera")
    ax[1].legend()
    fig.suptitle("TX count floor: raw counts are 0 or ≥ 10; panel genera are mostly far above it")
    fig.tight_layout()
    fig.savefig(OUT / "figures/count_floor.png", dpi=150)


if __name__ == "__main__":
    main()
