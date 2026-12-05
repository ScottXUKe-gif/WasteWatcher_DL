"""ADR-013 Decision 5: compare the vendored microbe-quant outputs with experiments/mq_reference/tables/.

Usage: python scripts/check_mq_repro.py
Reads  third_party/microbe_quant/outputs/{evaluation,external_validation_tx}/ and experiments/mq_reference/tables/.
Writes experiments/mq_repro_v1/tables/{repro_diff,repro_class}.csv and figures/repro_diff.png.

Rows are matched on keys. Every numeric column of every file gets one class (ADR-013):
  1 deterministic point estimates, non-PLN rows  -> max |diff| < 1e-10
  2 anything involving LocalLevelPLN             -> reported, no gate
  3 bootstrap CIs and p values, non-PLN rows     -> max |diff| < 1e-10
Rows present only in the reference (AutoARIMA, TimesFM 3.0: frozen, not rerun) are counted, not compared.
"""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "experiments/mq_reference/tables"
NEW = ROOT / "third_party/microbe_quant/outputs"
OUT = ROOT / "experiments/mq_repro_v1"
TOL = 1e-10
FROZEN = {"AutoARIMA", "TimesFM 3.0"}
PLN = "PLN local level"
INTERVAL = ("ci_low", "ci_high", "p_one_sided", "p_holm")

# (label, reference path, new path, key columns, column holding the model name or None)
FILES = [
    ("NH paired_vs_v1", "new_haven/paired_vs_v1.csv", "evaluation/paired_vs_v1.csv",
     ["comparator", "subset", "centering"], "comparator"),
    ("NH scores", "new_haven/scores.csv", "evaluation/scores.csv", ["model", "subset", "centering"], "model"),
    ("NH unit_tiers", "new_haven/unit_tiers.csv", "evaluation/unit_tiers.csv", ["taxon_id"], None),
    ("TX v1_vs_comparators", "texas/v1_vs_comparators.csv", "external_validation_tx/v1_vs_comparators.csv",
     ["comparator", "scope"], "comparator"),
    ("TX per_series_errors", "texas/per_series_errors.csv", "external_validation_tx/per_series_errors.csv",
     ["series", "campaign", "model"], "model"),
    ("TX tier_reduction", "texas/tier_reduction.csv", "external_validation_tx/tier_reduction.csv", ["tier"], None),
    ("TX series", "texas/series.csv", "external_validation_tx/series.csv", ["series"], None),
]


def col_class(col, rows_pln):
    if rows_pln or col == PLN:
        return 2
    return 3 if col.lower().endswith(INTERVAL) else 1


def compare(label, ref_rel, new_rel, keys, model_col):
    ref, new = pd.read_csv(REF / ref_rel), pd.read_csv(NEW / new_rel)
    frozen = ref[model_col].isin(FROZEN) if model_col else pd.Series(False, index=ref.index)
    n_frozen = int(frozen.sum())
    ref = ref[~frozen]
    m = ref.merge(new, on=keys, how="outer", suffixes=("_ref", "_new"), indicator=True)
    only = m["_merge"].value_counts().to_dict()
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
                d = np.abs(x - y)
                d = d[~np.isnan(d)]
                max_abs = float(d.max()) if d.size else 0.0
                rel = d / np.maximum(np.abs(x[~np.isnan(x - y)]), 1e-300)
                max_rel = float(rel.max()) if rel.size else 0.0
            else:
                nan_mismatch = 0
                max_abs = float((a[sel].astype(str) != b[sel].astype(str)).sum())
                max_rel = np.nan
            rows.append(dict(file=label, column=col, pln_rows=pln, cls=col_class(col, pln), n=int(sel.sum()),
                             max_abs=max_abs, max_rel=max_rel, nan_mismatch=nan_mismatch))
    meta = dict(file=label, matched=int(only.get("both", 0)), ref_only=int(only.get("left_only", 0)),
                new_only=int(only.get("right_only", 0)), frozen_not_rerun=n_frozen)
    return rows, meta


def main():
    diffs, metas = [], []
    for spec in FILES:
        r, m = compare(*spec)
        diffs += r
        metas.append(m)
    d = pd.DataFrame(diffs)
    d["passes"] = np.where(d.cls == 2, np.nan, ((d.max_abs < TOL) & (d.nan_mismatch == 0)).astype(float))
    ref_dec = json.loads((REF / "texas/decision.json").read_text())
    new_dec = json.loads((NEW / "external_validation_tx/decision.json").read_text())
    metas.append(dict(file="TX decision.json", matched=int(ref_dec == new_dec), ref_only=0, new_only=0,
                      frozen_not_rerun=0))
    cov = pd.DataFrame(metas)
    summ = d.groupby("cls").agg(columns=("column", "size"), max_abs=("max_abs", "max"),
                                fails=("passes", lambda s: int((s == 0).sum()))).reset_index()
    (OUT / "tables").mkdir(parents=True, exist_ok=True)
    (OUT / "figures").mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT / "tables/repro_diff.csv", index=False)
    cov.to_csv(OUT / "tables/repro_coverage.csv", index=False)
    summ.to_csv(OUT / "tables/repro_class.csv", index=False)
    print(cov.to_string(index=False), "\n", summ.to_string(index=False))
    print("decision.json identical:", ref_dec == new_dec)

    fig, ax = plt.subplots(figsize=(8, 0.28 * len(d) + 1))
    lab = d.file + " · " + d.column + np.where(d.pln_rows, " (PLN rows)", "")
    colors = {1: "#3b6ea8", 2: "#c77c2e", 3: "#5a9e5a"}
    ax.barh(lab, np.maximum(d.max_abs, 1e-18), color=[colors[c] for c in d.cls])
    ax.axvline(TOL, color="k", ls="--", lw=1, label="tolerance 1e-10 (classes 1, 3)")
    ax.set_xscale("log")
    ax.set_xlabel("max |vendored − reference| (zero drawn at 1e-18)")
    ax.invert_yaxis()
    for c, name in [(1, "class 1 point"), (2, "class 2 PLN"), (3, "class 3 interval")]:
        ax.barh([], [], color=colors[c], label=name)
    ax.legend(loc="lower right", fontsize=8)
    ax.set_title("ADR-013 reproduction: vendored microbe-quant @ 23bdd4b vs archived outputs")
    fig.tight_layout()
    fig.savefig(OUT / "figures/repro_diff.png", dpi=150)


if __name__ == "__main__":
    main()
