"""Outcome-blind unit subsets: initial-abundance tiers and non-overlapping species."""

from __future__ import annotations

import numpy as np
import pandas as pd


def abundance_tiers(initial_rel_abundance: pd.Series, edges: tuple[float, ...],
                    labels: tuple[str, ...]) -> pd.Series:
    """Quantile tiers of calibration-window mean relative abundance."""
    return pd.qcut(initial_rel_abundance, list(edges), labels=list(labels))


def nonoverlapping_species(taxa: pd.DataFrame) -> pd.Series:
    """Species-level units whose species name occurs exactly once in the reference.

    Drops genus-and-higher rows and species names split across several strain taxIDs, so
    no retained unit is an ancestor or sibling strain of another (by name, not by tree).
    """
    is_species = taxa["deepest_rank"].eq("Species")
    dup = taxa.loc[is_species, "Species"].duplicated(keep=False)
    return is_species & ~dup.reindex(taxa.index, fill_value=True)


def standard_subsets(taxa: pd.DataFrame, tiers: pd.Series) -> dict[str, np.ndarray]:
    """Named boolean masks used throughout the evaluation notebooks."""
    top10 = tiers.isin(["90-95%", "95-99%", "top 1%"])
    nonover = nonoverlapping_species(taxa)
    out = {"All units": np.ones(len(taxa), bool),
           "Non-overlapping species": nonover.to_numpy(),
           "Non-overlapping species, top 10%": (nonover & top10).to_numpy(),
           "Genus and higher ranks": taxa["deepest_rank"].ne("Species").to_numpy()}
    for label in tiers.cat.categories:
        out[f"Tier {label}"] = tiers.eq(label).to_numpy()
    return out


def median_units(taxa: pd.DataFrame, tiers: pd.Series, labels: list[str],
                 eligible: pd.Series | None = None) -> dict[str, int]:
    """Outcome-blind example units: the unit at the median initial abundance within each tier.

    Returns {tier label: column index}. Uses only calibration-window abundance.
    """
    eligible = pd.Series(True, index=taxa.index) if eligible is None else eligible
    out = {}
    for label in labels:
        members = taxa.index[(tiers == label).to_numpy() & eligible.to_numpy()]
        ranked = taxa.loc[members, "initial_rel_abundance"].sort_values(kind="stable")
        out[label] = int(taxa.index.get_loc(ranked.index[len(ranked) // 2]))
    return out


def frozen_panels(taxa: pd.DataFrame, representatives: pd.Index, focal: pd.Index, *, primary_name: str,
                  high_prevalence: float) -> dict[str, np.ndarray]:
    """Column indices of the four evaluation panels used since old notebook 20.

    Full reference, representative species, focal oxygen species and high calibration-window prevalence;
    memberships were fixed before any forecast outcome was seen.
    """
    ids = taxa.index
    return {primary_name: np.arange(len(ids)),
            "Representative species": np.flatnonzero(ids.isin(representatives)),
            "Focal oxygen species": np.flatnonzero(ids.isin(focal)),
            f"Initial prevalence >={high_prevalence:.0%}":
                np.flatnonzero(taxa["initial_prevalence"].to_numpy() >= high_prevalence)}
