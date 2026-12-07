"""ADR-017a: evaluate the 10-run TX Kraken2/Bracken pipeline-bridging check."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from wwdl.transform import clr_transform
from wwdl.tx_data import attach_plants, load_tx
from wwdl.wwscan_data import parse_ktaxonomy

ROOT = Path(__file__).resolve().parents[1]
BRIDGE_TSV = ROOT / "data/external/wastewaterscan/tx_bridge_10.tsv"
PROC = ROOT / "data/processed/tx_bridge"
OUT = ROOT / "experiments/wwscan_val_v1/tx_bridge/tables"
VIRUS_PANEL = [
    "Mastadenovirus", "Rotavirus", "Enterovirus", "Norovirus", "Bocaparvovirus",
    "Alphapolyomavirus", "Betapolyomavirus", "Mamastrovirus", "Betacoronavirus", "Sapovirus",
]


def _aitchison(x_clr: np.ndarray, y_clr: np.ndarray) -> float:
    return float(np.linalg.norm(x_clr - y_clr))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    bridge = pd.read_csv(BRIDGE_TSV, sep="\t", dtype={"run_accession": str})
    samples, X_orig, tax_orig = load_tx(ROOT)
    samples = attach_plants(samples, ROOT)
    s_idx = {s: i for i, s in enumerate(samples["Sample"].astype(str))}
    orig_genera = tax_orig.index.astype(str).to_numpy()
    orig_gnames = tax_orig["genus"].astype(str).to_numpy()

    rows = []
    for r in bridge.itertuples():
        run = r.run_accession
        bf = PROC / "bracken" / f"{run}.bracken"
        if not (bf.exists() and bf.stat().st_size > 0):
            raise FileNotFoundError(f"Missing reprocessed Bracken file for TX bridge run {run}: {bf}")
        bdf = pd.read_csv(bf, sep="\t", dtype={"taxonomy_id": str})
        re_map = dict(zip(bdf["taxonomy_id"].astype(str), bdf["new_est_reads"].to_numpy(float)))
        re_names = set(bdf.loc[bdf["new_est_reads"] >= 10, "name"].astype(str))

        si = s_idx[run]
        c_orig = X_orig[si]
        c_re = np.array([re_map.get(tid, 0.0) for tid in orig_genera], dtype=float)

        # Shared genera present (>=10 reads) in original TX sample
        orig_pos = c_orig >= 10.0
        shared_pos = orig_pos & (c_re >= 10.0)
        union_mask = orig_pos | (c_re >= 10.0)

        # Compare CLR on original-positive genera (and on union)
        clr_o = clr_transform(c_orig[union_mask][None, :])[0]
        clr_r = clr_transform(c_re[union_mask][None, :])[0]
        rho_union = float(spearmanr(clr_o, clr_r).statistic)
        r_union = float(pearsonr(clr_o, clr_r).statistic)

        clr_os = clr_transform(c_orig[shared_pos][None, :])[0]
        clr_rs = clr_transform(c_re[shared_pos][None, :])[0]
        rho_shared = float(spearmanr(clr_os, clr_rs).statistic)
        r_shared = float(pearsonr(clr_os, clr_rs).statistic)

        # Aitchison shift ratio vs the same plant's median between-week Aitchison distance on shared_pos
        pl_idx = samples.index[(samples["plant"] == r.plant) & (samples["campaign"] == r.campaign)].to_numpy()
        pl_clr = np.stack([clr_transform(X_orig[j, shared_pos][None, :])[0] for j in pl_idx])
        bw_dists = [float(np.linalg.norm(pl_clr[k + 1] - pl_clr[k])) for k in range(len(pl_clr) - 1)]
        med_bw = float(np.median(bw_dists)) if bw_dists else np.nan
        d_bridge = _aitchison(clr_os, clr_rs)

        # Human-virus panel overlap
        v_orig = set(orig_gnames[orig_pos]) & set(VIRUS_PANEL)
        v_re = re_names & set(VIRUS_PANEL)
        v_both = v_orig & v_re

        rows.append(dict(
            run_accession=run, plant=r.plant, campaign=r.campaign,
            orig_reads=float(c_orig.sum()), reproc_reads=float(bdf["new_est_reads"].sum()),
            orig_genera_ge10=int(orig_pos.sum()), reproc_genera_ge10=int((bdf["new_est_reads"] >= 10).sum()),
            shared_genera_ge10=int(shared_pos.sum()), recall_orig_genera=float(shared_pos.sum() / max(orig_pos.sum(), 1)),
            spearman_shared=rho_shared, pearson_shared=r_shared,
            spearman_union=rho_union, pearson_union=r_union,
            aitchison_bridge=d_bridge, plant_median_bw_aitchison=med_bw,
            aitchison_ratio=float(d_bridge / med_bw) if med_bw > 0 else np.nan,
            virus_orig=len(v_orig), virus_reproc=len(v_re), virus_both=len(v_both),
        ))

    res = pd.DataFrame(rows)
    res.to_csv(OUT / "bridge_metrics.csv", index=False)
    summ = pd.DataFrame([dict(
        n_runs=len(res),
        median_recall_orig_genera=float(res["recall_orig_genera"].median()),
        median_spearman_shared=float(res["spearman_shared"].median()),
        median_pearson_shared=float(res["pearson_shared"].median()),
        median_spearman_union=float(res["spearman_union"].median()),
        median_aitchison_ratio=float(res["aitchison_ratio"].median()),
        median_virus_both=float(res["virus_both"].median()),
    )])
    summ.to_csv(OUT / "bridge_summary.csv", index=False)
    print(res[["run_accession", "plant", "campaign", "recall_orig_genera", "spearman_shared", "pearson_shared", "aitchison_ratio", "virus_orig", "virus_reproc", "virus_both"]].round(3).to_string(index=False))
    print("\nSummary:")
    print(summ.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
