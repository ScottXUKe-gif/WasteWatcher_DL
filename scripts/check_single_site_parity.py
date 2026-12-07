"""Compare native wwdl.single_site tables against archived experiments/mq_reference/tables/.

Usage:
    python scripts/check_single_site_parity.py [--new experiments/single_site_v1/tables]

Class 1: deterministic point estimates (non-PLN) -> max |diff| < 1e-10
Class 2: LocalLevelPLN (Nelder-Mead)             -> reported (no hard gate, check rounding parity)
Class 3: bootstrap CIs & p-values (non-PLN)      -> max |diff| < 1e-10
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "experiments/mq_reference/tables"
TOL = 1e-10
FROZEN = {"AutoARIMA", "TimesFM 3.0"}
PLN = "PLN local level"
INTERVAL = ("ci_low", "ci_high", "p_one_sided", "p_holm")

FILES = [
    ("NH paired_vs_v1", "new_haven/paired_vs_v1.csv", ["comparator", "subset", "centering"], "comparator"),
    ("NH scores", "new_haven/scores.csv", ["model", "subset", "centering"], "model"),
    ("NH unit_tiers", "new_haven/unit_tiers.csv", ["taxon_id"], None),
    ("TX v1_vs_comparators", "texas/v1_vs_comparators.csv", ["comparator", "scope"], "comparator"),
    ("TX per_series_errors", "texas/per_series_errors.csv", ["series", "campaign", "model"], "model"),
    ("TX tier_reduction", "texas/tier_reduction.csv", ["tier"], None),
    ("TX series", "texas/series.csv", ["series"], None),
]


def _col_class(col: str, rows_pln: bool) -> int:
    if rows_pln or col == PLN:
        return 2
    return 3 if col.lower().endswith(INTERVAL) else 1


def compare_file(ref_root: Path, new_root: Path, label: str, rel: str, keys: list[str], model_col: str | None):
    ref, new = pd.read_csv(ref_root / rel), pd.read_csv(new_root / rel)
    frozen = ref[model_col].isin(FROZEN) if model_col else pd.Series(False, index=ref.index)
    ref = ref[~frozen]
    m = ref.merge(new, on=keys, how="outer", suffixes=("_ref", "_new"), indicator=True)
    counts = m["_merge"].value_counts().to_dict()
    m = m[m["_merge"] == "both"]
    is_pln = m[model_col].eq(PLN) if model_col else pd.Series(False, index=m.index)
    rows = []
    for col in [c for c in ref.columns if c not in keys]:
        a, b = m[f"{col}_ref"], m[f"{col}_new"]
        for pln in (False, True):
            sel = is_pln == pln
            if not sel.any():
                continue
            if pd.api.types.is_numeric_dtype(a) and pd.api.types.is_numeric_dtype(b):
                x, y = a[sel].to_numpy(float), b[sel].to_numpy(float)
                nan_mismatch = int((np.isnan(x) != np.isnan(y)).sum())
                diff = np.abs(x - y)
                ok = ~np.isnan(diff)
                max_abs = float(diff[ok].max()) if ok.any() else 0.0
                max_rel = float((diff[ok] / np.maximum(np.abs(x[ok]), 1e-300)).max()) if ok.any() else 0.0
            else:
                nan_mismatch = 0
                max_abs = float((a[sel].astype(str) != b[sel].astype(str)).sum())
                max_rel = np.nan
            rows.append(dict(
                file=label, column=col, pln_rows=pln, cls=_col_class(col, pln),
                n=int(sel.sum()), max_abs=max_abs, max_rel=max_rel, nan_mismatch=nan_mismatch,
            ))
    meta = dict(
        file=label, matched=int(counts.get("both", 0)),
        ref_only=int(counts.get("left_only", 0)), new_only=int(counts.get("right_only", 0)),
        frozen_not_rerun=int(frozen.sum()),
    )
    return rows, meta


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--new", default="experiments/single_site_v1/tables")
    ap.add_argument("--out", default="experiments/single_site_v1/tables")
    args = ap.parse_args()
    new_root = ROOT / args.new
    out_root = ROOT / args.out
    out_root.mkdir(parents=True, exist_ok=True)

    diffs, metas = [], []
    for label, rel, keys, mcol in FILES:
        if not (new_root / rel).exists():
            continue
        r, m = compare_file(REF, new_root, label, rel, keys, mcol)
        diffs.extend(r)
        metas.append(m)

    d = pd.DataFrame(diffs)
    d["passes"] = np.where(d.cls == 2, np.nan, ((d.max_abs < TOL) & (d.nan_mismatch == 0)).astype(float))
    if (new_root / "texas/decision.json").exists():
        ref_dec = json.loads((REF / "texas/decision.json").read_text())
        new_dec = json.loads((new_root / "texas/decision.json").read_text())
        metas.append(dict(file="TX decision.json", matched=int(ref_dec == new_dec), ref_only=0, new_only=0, frozen_not_rerun=0))

    cov = pd.DataFrame(metas)
    summ = d.groupby("cls").agg(columns=("column", "size"), max_abs=("max_abs", "max"), fails=("passes", lambda s: int((s == 0).sum()))).reset_index()
    d.to_csv(out_root / "parity_diff.csv", index=False)
    cov.to_csv(out_root / "parity_coverage.csv", index=False)
    summ.to_csv(out_root / "parity_class.csv", index=False)
    print(cov.to_string(index=False))
    print()
    print(summ.to_string(index=False))
    if (summ["fails"] > 0).any() or (cov["ref_only"] > 0).any() or (cov["new_only"] > 0).any():
        raise SystemExit(1)


if __name__ == "__main__":
    main()
