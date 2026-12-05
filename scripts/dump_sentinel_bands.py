"""ADR-014 dump 1: per-cell S+D interval bands and local_level for the panel viruses (2024, C50 and P-sentinel).

Usage: python scripts/dump_sentinel_bands.py
Re-executes scripts/run_sentinel_calib.py's pipeline with experiments/sentinel_calib_v1/config.yaml unchanged.
Writes experiments/sentinel_bands_v1/tables/{bands_2024,checks}.csv. Exits non-zero if a consistency check fails.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_sentinel as RS  # noqa: E402
from wwdl import sentinel_calib as C  # noqa: E402
from wwdl import sentinel_run as R  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CFG = ROOT / "experiments/sentinel_calib_v1/config.yaml"
REF = ROOT / "experiments/sentinel_calib_v1/real/tables"
OUT = ROOT / "experiments/sentinel_bands_v1/tables"
SCENARIOS = ["C50", "P-sentinel"]


def run(cfg, panel, cal_end, sc, masks, draw=0):
    clr, obs, cities, n0, warm_end = panel.clr, panel.obs, panel.cities, cfg["sd_shrink_n0"], cal_end // 2
    model = R.fit(clr, obs, cities, sc, "B", warm_end, cal_end, masks, cfg["joint"], cfg["seed"] + draw, n0)
    out = R.deploy(clr, obs, cities, sc, "B", cal_end, masks, model, n0)
    Er, DTr = C.replay_residuals(clr, obs, cities, sc, warm_end, cal_end, masks, model, n0)
    gamma, s0 = C.fit_gamma(Er, DTr, model, cfg["gamma_guard"])
    pseudo = C.pseudo_targets(clr, obs, cities, cal_end, out["visible"], model, n0)
    cells, ok = out["cells"], out["ok"]
    e = np.where(ok, out["y"] - out["pred"]["ridge_combo"], 0.0)
    dt = C.staleness(out["visible"], cells)
    res = C.intervals(e, ok, cells, dt, pseudo, model, gamma, use_s=True, s0=s0)  # variant S+D
    # Half-width exactly as intervals() compares |e| with: k_t * sd_g * sqrt(s0 (1 + gamma (dt - 1)))
    sd = np.sqrt((model["W"] ** 2).sum(1) + model["d"])
    k = {r["week"]: r for r in res["path"]}
    f = s0 * (1 + gamma * (dt - 1))
    hw = {lv: np.stack([k[t][f"k{int(100 * lv)}"] for t in cells[:, 1]])[:, None] * sd * np.sqrt(f)[:, None]
          for lv in C.LEVELS}
    for lv in C.LEVELS:  # the bands must give back the committed coverage
        assert np.array_equal((np.abs(e) <= hw[lv]) & ok, res["cov"][lv]), f"band/coverage mismatch {sc} {lv}"
    return out, res, hw, dt


def main():
    cfg = yaml.safe_load(CFG.read_text())
    panel, cal_end, _, _, _, (virus, names) = RS.load(cfg, "real", ["2024"])
    rows, checks = [], []
    ref_g = pd.read_csv(REF / "genus_2024.csv")
    traj = pd.read_csv(ROOT / "experiments/sentinel_v1/real/tables/trajectories_2024.csv")
    for sc in SCENARIOS:
        (draw, masks), = RS.mask_sets(sc, panel, cal_end, cfg)
        out, res, hw, dt = run(cfg, panel, cal_end, sc, masks, draw)
        cells, ok, mean, std = out["cells"], out["ok"], out["mean"], out["std"]
        # check 1: per-genus coverage counts equal genus_2024.csv (S+D)
        g = ref_g[(ref_g.scenario == sc) & (ref_g.variant == "S+D")].reset_index(drop=True)
        got = np.stack([ok.sum(0), res["cov"][0.8].sum(0), res["cov"][0.95].sum(0)], 1)
        c1 = bool(np.array_equal(got, g[["n_target", "cov80", "cov95"]].to_numpy()) and np.array_equal(g.genus, names))
        to_clr = lambda zz: zz * std[cells[:, 0]] + mean[cells[:, 0]]
        rc, ll = to_clr(out["pred"]["ridge_combo"]), to_clr(out["pred"]["local_level"])
        for i, (p, t) in enumerate(cells):
            for j in virus:
                s = std[p, j]
                rows.append(dict(scenario=sc, plant=panel.plants[p], week=int(t), genus=names[j], dt=int(dt[i]),
                                 ok=bool(ok[i, j]), truth=panel.clr[p, t, j], ridge_combo=rc[i, j], local_level=ll[i, j],
                                 lo80=rc[i, j] - hw[0.8][i, j] * s, hi80=rc[i, j] + hw[0.8][i, j] * s,
                                 lo95=rc[i, j] - hw[0.95][i, j] * s, hi95=rc[i, j] + hw[0.95][i, j] * s))
        # check 2: ridge_combo on target cells equals sentinel_v1 recon
        b = pd.DataFrame([r for r in rows if r["scenario"] == sc])
        t = traj[(traj.scenario == sc) & (traj.draw == 0) & ~traj.visited]
        m = b.merge(t, on=["plant", "week", "genus"], how="inner")
        d2 = float(np.abs(m.ridge_combo - m.recon).max())
        checks.append(dict(scenario=sc, coverage_equal=c1, target_rows=len(b), matched_traj=len(m), traj_rows=len(t),
                           max_abs_diff_recon=d2, pooled_cov80=got[:, 1].sum() / got[:, 0].sum(),
                           pooled_cov95=got[:, 2].sum() / got[:, 0].sum()))
        print(checks[-1], flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT / "bands_2024.csv", index=False)
    ck = pd.DataFrame(checks)
    ck.to_csv(OUT / "checks.csv", index=False)
    ok_all = ck.coverage_equal.all() and (ck.max_abs_diff_recon < 1e-10).all() and (ck.matched_traj == ck.traj_rows).all()
    print("ALL CHECKS PASS" if ok_all else "CHECK FAILED", flush=True)
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
