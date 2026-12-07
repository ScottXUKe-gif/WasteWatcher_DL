"""ADR-017: WastewaterSCAN (PRJNA1438722) Bracken genus loader, taxonomy mapper, and half-week panel builder."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .single_site.io import PlantSeries
from .transform import clr_transform
from .tx_panel import Panel

RANKS = ["domain", "kingdom", "phylum", "class", "order", "family", "genus"]
RANK_MAP = {"D": 0, "K": 1, "P": 2, "C": 3, "O": 4, "F": 5, "G": 6}
KTAX_PATH = Path("/gpfs/gibbs/data/db/kraken2/k2_standard_20240904/ktaxonomy.tsv")


def parse_ktaxonomy(taxids: list[str], path: Path = KTAX_PATH) -> pd.DataFrame:
    """Resolve each NCBI taxID to [domain, kingdom, phylum, class, order, family, genus] from Kraken2 ktaxonomy.tsv."""
    parent, rank, name = {}, {}, {}
    for line in path.read_text().splitlines():
        parts = [p.strip() for p in line.split("\t|\t")]
        if len(parts) < 5:
            continue
        tid, pid, rk, nm = parts[0], parts[1], parts[2], parts[4]
        parent[tid], rank[tid], name[tid] = pid, rk, nm
    rows = []
    for tid in taxids:
        rec = [""] * len(RANKS)
        cur, seen = str(tid), set()
        while cur and cur not in seen:
            seen.add(cur)
            rk = rank.get(cur, "")
            if rk in RANK_MAP and not rec[RANK_MAP[rk]]:
                rec[RANK_MAP[rk]] = name.get(cur, "")
            nxt = parent.get(cur)
            if nxt == cur:
                break
            cur = nxt
        rows.append(rec)
    return pd.DataFrame(rows, index=pd.Index([str(t) for t in taxids], name="taxon_id"), columns=RANKS)


def _kreport_totals(path: Path) -> tuple[int, int]:
    uncl = cl = 0
    for line in path.read_text().splitlines():
        parts = line.split("\t")
        if len(parts) >= 6:
            if parts[3].strip() == "U":
                uncl = int(parts[1])
            elif parts[3].strip() == "R":
                cl = int(parts[1])
    return cl, uncl + cl


def build_wwscan_cache(root: str | Path, require_complete: bool = True) -> tuple[pd.DataFrame, np.ndarray, pd.DataFrame]:
    """Assemble completed Bracken genus TSVs into data/processed/wwscan_{samples.csv,genus_counts.npz}."""
    root = Path(root)
    runs = pd.read_csv(root / "data/external/wastewaterscan/run_list.tsv", sep="\t", dtype={"run_accession": str})
    runs["date"] = pd.to_datetime(runs["collection_date"])
    brk_dir = root / "data/processed/wwscan/bracken"
    krep_dir = root / "data/processed/wwscan/kreport"

    present, missing, per_run, all_tids = [], [], {}, set()
    for r in runs.itertuples():
        bf = brk_dir / f"{r.run_accession}.bracken"
        kf = krep_dir / f"{r.run_accession}.kreport"
        if not (bf.exists() and bf.stat().st_size > 0 and kf.exists() and kf.stat().st_size > 0):
            missing.append(r.run_accession)
            continue
        bdf = pd.read_csv(bf, sep="\t", dtype={"taxonomy_id": str})
        cl, tot = _kreport_totals(kf)
        present.append(dict(
            Sample=r.run_accession, date=r.date, plant=r.site_id, state=r.state, city=r.city,
            lat=r.lat, lon=r.lon, read_count=int(r.read_count), classified_reads=cl, total_reads=tot,
        ))
        counts_map = dict(zip(bdf["taxonomy_id"].astype(str), bdf["new_est_reads"].to_numpy(float)))
        per_run[r.run_accession] = counts_map
        all_tids.update(counts_map.keys())
    if require_complete and missing:
        raise FileNotFoundError(f"Missing {len(missing)}/{len(runs)} WastewaterSCAN runs (first 10: {missing[:10]})")

    samples = pd.DataFrame(present).sort_values(["state", "plant", "date", "Sample"]).reset_index(drop=True)
    genera = sorted(all_tids, key=lambda x: int(x) if x.isdigit() else 10**12)
    g_idx = {g: i for i, g in enumerate(genera)}
    X = np.zeros((len(samples), len(genera)), dtype=np.float64)
    for si, run in enumerate(samples["Sample"]):
        for tid, val in per_run[run].items():
            X[si, g_idx[tid]] = val

    taxonomy = parse_ktaxonomy(genera)
    out = root / "data/processed"
    out.mkdir(parents=True, exist_ok=True)
    samples.to_csv(out / "wwscan_samples.csv", index=False)
    np.savez_compressed(
        out / "wwscan_genus_counts.npz",
        counts=X,
        samples=samples["Sample"].to_numpy().astype("U16"),
        genera=np.array(genera, dtype="U16"),
        taxonomy=taxonomy.to_numpy().astype("U64"),
        ranks=np.array(RANKS),
    )
    return samples, X, taxonomy


def load_wwscan(root: str | Path, rebuild: bool = False):
    """Return (samples DataFrame, counts (S, G), taxonomy DataFrame) for WastewaterSCAN."""
    root = Path(root)
    cache = root / "data/processed/wwscan_genus_counts.npz"
    if rebuild or not cache.exists():
        return build_wwscan_cache(root)
    samples = pd.read_csv(root / "data/processed/wwscan_samples.csv", parse_dates=["date"])
    z = np.load(cache)
    taxonomy = pd.DataFrame(z["taxonomy"], index=pd.Index(z["genera"], name="taxon_id"), columns=z["ranks"])
    return samples, z["counts"], taxonomy


def half_week_slots(dates: pd.Series) -> pd.Series:
    """Map dates to half-week start timestamps: Mon-Wed -> Monday, Thu-Sun -> Thursday."""
    wk = dates.dt.to_period("W-SUN").dt.start_time
    return wk + pd.to_timedelta(np.where(dates.dt.dayofweek >= 3, 3, 0), unit="D")


def build_wwscan_panel(
    samples: pd.DataFrame,
    counts: np.ndarray,
    genera: np.ndarray,
    *,
    min_train: int = 10,
    min_prevalence: float = 0.5,
    min_slot_sites: int = 9,
):
    """Build the 14 x 22 half-week WastewaterSCAN Panel plus raw slot counts and sample-ID map for QC."""
    df = samples.copy()
    df["slot"] = half_week_slots(df["date"])
    plants = np.array(sorted(df["plant"].unique()))
    states = np.array([df.loc[df["plant"] == p, "state"].iloc[0] for p in plants])

    slot_counts = df.groupby("slot")["plant"].nunique().sort_index()
    keep_slots = slot_counts[slot_counts >= min_slot_sites].index
    slots = pd.DatetimeIndex(keep_slots)
    P, W, Gall = len(plants), len(slots), counts.shape[1]

    raw = np.zeros((P, W, Gall), dtype=np.float64)
    obs = np.zeros((P, W), dtype=bool)
    ids: dict[tuple[int, int], list[str]] = {}
    p_map = {p: i for i, p in enumerate(plants)}
    s_map = {s: j for j, s in enumerate(slots)}
    for i, r in enumerate(df.itertuples()):
        j = s_map.get(r.slot)
        if j is None:
            continue
        p = p_map[r.plant]
        raw[p, j] += counts[i]
        obs[p, j] = True
        ids.setdefault((p, j), []).append(str(r.Sample))

    # Leak-free prevalence filter on first min_train slots only
    tr_obs = obs[:, :min_train]
    prev = (raw[:, :min_train] > 0)[tr_obs].mean(axis=0)
    keep_g = prev >= min_prevalence
    sub = raw[:, :, keep_g]
    clr = np.full(sub.shape, np.nan, dtype=np.float64)
    for p in range(P):
        for t in range(W):
            if obs[p, t]:
                clr[p, t] = clr_transform(sub[p, t : t + 1])[0]

    panel = Panel(plants=plants, cities=states, weeks=slots, clr=clr, obs=obs,
                  genera=genera[keep_g], fm_genera=np.zeros(int(keep_g.sum()), dtype=bool))
    return panel, raw, ids, np.flatnonzero(keep_g)


def wwscan_site_series(samples: pd.DataFrame, counts: np.ndarray, genera: np.ndarray, min_dates: int = 18) -> list[PlantSeries]:
    """Build per-site raw-date PlantSeries for single-site rolling-origin forecasting (Benchmark 1)."""
    samples = samples.reset_index(drop=True)
    out = []
    for plant, g in samples.groupby("plant", sort=True):
        days = pd.DatetimeIndex(sorted(g["date"].unique()))
        if len(days) < min_dates:
            continue
        rows = np.stack([counts[g.index[g["date"] == d]].sum(axis=0) for d in days])
        out.append(PlantSeries(str(plant), "wwscan_2026", str(g["state"].iloc[0]), days, rows, genera))
    return out
