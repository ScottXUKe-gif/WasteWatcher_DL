"""Stage 5: score every backtest overall and by outcome-blind subset (outputs/evaluation/).

Merges outputs/backtest/*.npz (classical, count model, external) on common targets, then writes
scores.csv (model x subset) and paired_vs_v1.csv (v1 against each comparator, block-bootstrap CIs).
"""

import logging

import pandas as pd

from microbe_quant.cli import parse
from microbe_quant.data.dataset import SiteSeries
from microbe_quant.evaluation.metrics import paired_comparison, score_table
from microbe_quant.evaluation.rolling import Backtest
from microbe_quant.evaluation.strata import abundance_tiers, standard_subsets

log = logging.getLogger("evaluate")
FOCAL = "v1 (4-way)"


def main() -> None:
    _, cfg = parse(__doc__)
    ev = cfg.evaluation
    series = SiteSeries.load(cfg.paths.outputs / "dataset")
    files = sorted((cfg.paths.outputs / "backtest").glob("*.npz"))
    bt = Backtest.load(files[0])
    for f in files[1:]:
        bt = bt.merge(Backtest.load(f))
    log.info("models: %s", bt.models)

    tiers = abundance_tiers(series.taxa["initial_rel_abundance"], ev.abundance_tiers, ev.abundance_tier_labels)
    subsets = standard_subsets(series.taxa, tiers)
    comparators = [m for m in bt.models if m != FOCAL]
    scores, pairs = [], []
    for name, mask in subsets.items():
        modes = (False,) if name.startswith("Tier") or name == "All units" else (False, True)
        for recenter in modes:
            tag = {"subset": name, "centering": "subset CLR" if recenter else "full reference",
                   "n_units": int(mask.sum())}
            scores.append(score_table(bt, mask, recenter).reset_index().assign(**tag))
            pairs.append(paired_comparison(bt, FOCAL, comparators, mask=mask, recenter=recenter,
                                           block=ev.bootstrap_block, draws=ev.bootstrap_draws,
                                           seed=ev.seed).reset_index().assign(**tag))
    out = cfg.paths.outputs / "evaluation"
    out.mkdir(parents=True, exist_ok=True)
    pd.concat(scores).to_csv(out / "scores.csv", index=False)
    pd.concat(pairs).to_csv(out / "paired_vs_v1.csv", index=False)
    tiers.rename("tier").to_frame().to_csv(out / "unit_tiers.csv")
    log.info("wrote %s", out)


if __name__ == "__main__":
    main()
