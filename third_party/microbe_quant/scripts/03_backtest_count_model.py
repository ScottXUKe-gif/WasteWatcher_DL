"""Stage 3: rolling backtest of the 2-parameter Poisson-lognormal local-level model (~4 min)."""

import json
import logging

import numpy as np

from microbe_quant.cli import parse
from microbe_quant.data.dataset import SiteSeries
from microbe_quant.evaluation.rolling import Backtest
from microbe_quant.models.count_state_space import LocalLevelPLN

log = logging.getLogger("backtest_count_model")
MODEL = "PLN local level"


def main() -> None:
    _, cfg = parse(__doc__)
    s = SiteSeries.load(cfg.paths.outputs / "dataset")
    gaps_weeks = s.gap_days / 7.0
    model = LocalLevelPLN(eps=s.pseudocount)
    origins = np.arange(cfg.forecast.first_outer_origin, len(s.z) - 1)
    preds, params = [], []
    for t in origins:
        pred, fitted = model.forecast(s.counts[:t + 1], s.depth[:t + 1], gaps_weeks[:t], gaps_weeks[t])
        preds.append(pred)
        params.append({"origin": int(t), **fitted})
        log.info("origin %d: q=%.4f tau2=%.4f", t, fitted["q"], fitted["tau2"])
    bt = Backtest(origins, s.dates[origins + 1], s.z[origins + 1], {MODEL: np.stack(preds)})
    out = cfg.paths.outputs / "backtest"
    bt.save(out / "count_model.npz")
    (out / "count_model_params.json").write_text(json.dumps(params, indent=1))


if __name__ == "__main__":
    main()
