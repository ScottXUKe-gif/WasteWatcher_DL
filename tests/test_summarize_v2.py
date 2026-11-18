"""End-to-end check of scripts/summarize_v2.py on toy predictions (no foundation models)."""
import importlib.util
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]


def _mod(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def test_summarize_runs_on_toy_predictions(tmp_path):
    rb2, sv2 = _mod("rb2", "scripts/run_baseline_v2.py"), _mod("sv2", "scripts/summarize_v2.py")
    from test_panel import toy_panel

    cfg = yaml.safe_load((ROOT / "experiments/baseline_v2/config.yaml").read_text())
    cfg["fm_models"] = []
    cfg["shuffle_models"] = [m for m in cfg["shuffle_models"] if not m.startswith("chronos")]
    cfg["campaigns"] = {"toy": {"min_train": 12}}
    cfg["decision"]["bootstrap"] = 50
    panel = toy_panel(W=20)
    res, names = rb2.run_campaign(panel, cfg, 12, False, np.random.default_rng(0))
    (tmp_path / "predictions").mkdir()
    for h, r in res.items():
        np.savez_compressed(tmp_path / "predictions" / f"toy_h{h}.npz", pred=np.stack(r["pred"], axis=1),
                            truth=np.stack(r["truth"]), last=np.stack(r["last"]), mask=np.stack(r["mask"]),
                            origins=np.array(r["origins"]), models=np.array(names), plants=panel.plants,
                            cities=panel.cities, genera=panel.genera, fm_genera=panel.fm_genera,
                            weeks=panel.weeks.strftime("%Y-%m-%d").to_numpy().astype("U10"))
    (tmp_path / "config.yaml").write_text(yaml.safe_dump(cfg))
    sv2.main(str(tmp_path / "config.yaml"))
    import pandas as pd
    s = pd.read_csv(tmp_path / "tables/summary.csv")
    assert np.isclose(s[(s.model == "ewma")].skill_vs_ewma, 0).all()
    assert (s.ci_lo <= s.ci_hi + 1e-12).all()
    dec = pd.read_csv(tmp_path / "tables/decision.csv")
    assert set(dec.group) >= {"P", "X", "X-gain"}
