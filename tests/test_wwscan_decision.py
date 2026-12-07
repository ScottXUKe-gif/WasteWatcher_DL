"""Unit tests for ADR-018 WastewaterSCAN operational decision-metric gates and insufficient-event guards."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from run_wwscan_decision import choose_warm_end, count_positive_sites, evaluate_adr018_gates  # noqa: E402

GCFG = {"d1_min_eval": 100, "d2_min_pos": 30, "d2_min_neg": 30, "d2_min_pos_sites": 5}


def test_choose_warm_end_fallback():
    obs = np.ones((4, 10), dtype=bool)
    assert choose_warm_end(obs, 5, 10, min_weeks=3) == 5
    obs[0, :3] = False  # site 0 only has slots 3,4 in [:5] -> 2 obs; needs w=6
    assert choose_warm_end(obs, 5, 10, min_weeks=3) == 6


def test_d2_underpowered_guard_triggers():
    met_r = dict(n_trend=400, trend_acc=0.65, n_surge_eval=400, n_surge_pos=25, surge_auroc=0.80)
    met_l = dict(n_trend=400, trend_acc=0.55, n_surge_eval=400, n_surge_pos=25, surge_auroc=0.65)
    ci = dict(d_trend_lo=0.04, d_trend_hi=0.16, d_auroc_lo=0.05, d_auroc_hi=0.25)
    g = evaluate_adr018_gates(met_r, met_l, ci, n_pos_sites=8, gcfg=GCFG).set_index("gate")
    assert g.loc["D1", "status"] == "pass"
    assert g.loc["D2", "status"] == "underpowered_descriptive_only"
    assert not bool(g.loc["D2", "passed"])

    # Also triggers if positive events are concentrated in < 5 sites
    met_r2 = dict(met_r, n_surge_pos=40)
    met_l2 = dict(met_l, n_surge_pos=40)
    g2 = evaluate_adr018_gates(met_r2, met_l2, ci, n_pos_sites=4, gcfg=GCFG).set_index("gate")
    assert g2.loc["D2", "status"] == "underpowered_descriptive_only"


def test_d1_d2_pass_and_fail_logic():
    met_r = dict(n_trend=400, trend_acc=0.64, n_surge_eval=400, n_surge_pos=45, surge_auroc=0.78)
    met_l = dict(n_trend=400, trend_acc=0.58, n_surge_eval=400, n_surge_pos=45, surge_auroc=0.70)
    ci_pass = dict(d_trend_lo=0.01, d_trend_hi=0.11, d_auroc_lo=0.02, d_auroc_hi=0.14)
    g = evaluate_adr018_gates(met_r, met_l, ci_pass, n_pos_sites=9, gcfg=GCFG).set_index("gate")
    assert g.loc["D1", "status"] == "pass" and bool(g.loc["D1", "passed"])
    assert g.loc["D2", "status"] == "pass" and bool(g.loc["D2", "passed"])

    ci_fail = dict(d_trend_lo=-0.01, d_trend_hi=0.11, d_auroc_lo=-0.02, d_auroc_hi=0.14)
    gf = evaluate_adr018_gates(met_r, met_l, ci_fail, n_pos_sites=9, gcfg=GCFG).set_index("gate")
    assert gf.loc["D1", "status"] == "fail" and not bool(gf.loc["D1", "passed"])
    assert gf.loc["D2", "status"] == "fail" and not bool(gf.loc["D2", "passed"])


def test_count_positive_sites():
    truth_z = np.zeros((6, 10, 2))
    is_tgt = np.zeros((6, 10), dtype=bool)
    is_tgt[:, 5:] = True
    truth_z[0, 6, 0] = 1.5
    truth_z[2, 7, 1] = 2.0
    truth_z[4, 2, 0] = 3.0  # in calibration window -> ignored
    assert count_positive_sites(truth_z, is_tgt, cal_end=5, threshold=1.0) == 2
