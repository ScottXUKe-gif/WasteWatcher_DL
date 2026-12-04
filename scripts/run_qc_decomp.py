"""ADR-012 A: shared-factor vs genus-specific deviation of out-of-fold residuals, with technical covariates.

Usage:
  python scripts/run_qc_decomp.py experiments/qc_decomp_v1/config.yaml toy
  python scripts/run_qc_decomp.py experiments/qc_decomp_v1/config.yaml real <campaign>
Writes toy/tables/{toy_cells,gates}.csv, or real/tables/{cells,fits}_<campaign>.csv.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_headroom_v3 import ROOT, fold_task  # noqa: E402
from wwdl import cond_joint as CJ  # noqa: E402
from wwdl import headroom as H  # noqa: E402
from wwdl import qc_decomp as Q  # noqa: E402

COV = ["log10_depth", "zero_frac", "virus_share", "euk_share"]


def toy(cfg, out):
    t = cfg["toy"]
    rng = np.random.default_rng(t["seed"])
    Wt, dt = rng.normal(0, t["w_sd"], (t["G"], t["K"])), rng.uniform(t["d_lo"], t["d_hi"], t["G"])

    def draw(n):
        x = rng.normal(size=n)
        f = rng.normal(size=(n, t["K"]))
        f[:, 0] += t["x_coef"] * x
        return x, f @ Wt.T + rng.normal(size=(n, t["G"])) * np.sqrt(dt)
    _, e_tr = draw(t["n_train"])
    x, e = draw(t["n_test"])
    W, d = H.fit_lowrank(e_tr, t["K"], 1.0)
    f, par, perp, ep, eq = Q.decompose(e, W, d)
    s, _ = Q.align_signs(W, Wt)
    j = int(np.argmax(np.abs((W * Wt[:, [0]]).sum(0))))  # fitted factor closest to the driven one
    err = float(np.abs(par + perp - H.quad_logdet(e, W, d)[0]).max() / np.abs(par + perp).max())
    r_par, r_perp = spearmanr(par / ep, np.abs(x))[0], spearmanr(perp / eq, np.abs(x))[0]
    r_f = spearmanr(f[:, j] * s[j], x)[0]
    q = t["req"]
    gates = pd.DataFrame([
        dict(requirement="identity rel. error <= 1e-8", value=err, passed=err <= q["identity_tol"]),
        dict(requirement="rho(d_par, |x|) >= 0.3", value=r_par, passed=r_par >= q["min_rho_par"]),
        dict(requirement="|rho(d_perp, |x|)| <= 0.1", value=r_perp, passed=abs(r_perp) <= q["max_abs_rho_perp"]),
        dict(requirement=f"|rho(f_hat (factor {j}), x)| >= 0.6", value=r_f, passed=abs(r_f) >= q["min_abs_rho_f1"])])
    pd.DataFrame(dict(x=x, d_par=par / ep, d_perp=perp / eq, f_driven=f[:, j] * s[j])).to_csv(out / "toy_cells.csv", index=False)
    gates.to_csv(out / "gates.csv", index=False)
    print(gates.round(4).to_string(index=False))


def real(cfg, out, camp):
    from wwdl.impute_data import assign_folds, holdout_cells, make_fold
    from wwdl.tx_data import attach_plants, load_tx
    from wwdl.tx_panel import build_panel
    hcfg = yaml.safe_load((ROOT / cfg["headroom_config"]).read_text())
    icfg = yaml.safe_load((ROOT / hcfg["impute_config"]).read_text())
    s, X, tax = load_tx(ROOT)
    s = attach_plants(s, ROOT)
    R = icfg["real"]
    pn = build_panel(s, X, tax.index.to_numpy(), camp, R["min_weeks"], R["min_train"][camp], R["min_prevalence"],
                     R["n_fm_genera"])
    raw, ids = Q.cell_counts(s, X, pn.plants, pn.weeks)
    panel_cols = np.flatnonzero(np.isin(tax.index.to_numpy(), pn.genera))
    cells = holdout_cells(pn.obs)
    fid = assign_folds(cells, icfg["folds"], icfg["fold_seed"])
    rows, fits, W0 = [], [], None
    nf = cfg["n_factors_reported"]
    for k in range(icfg["folds"]):
        fold = make_fold(pn.clr, pn.obs, cells, fid, k)
        D = fold_task(fold, pn.cities, cfg["task"])
        M = CJ.fit_models(D["r_tr"], D["F_tr"], hcfg, hcfg["seed"] + k)  # same fits as headroom_v3
        W, d, nu = M["W"], M["d"], M["nu"]
        e = np.nan_to_num(D["r_te"])
        f, par, perp, ep, eq = Q.decompose(e, W, d)
        W0 = W if W0 is None else W0
        sgn, cos = Q.align_signs(W, W0)
        thr = Q.flag_threshold(e.shape[1], nu, cfg["flag_quantile"])
        fits.append(dict(dataset=camp, fold=k, K=M["K"], alpha=M["alpha"], nu=nu, e_par=ep, e_perp=eq, flag_thr=thr,
                         **{f"cos_f{j + 1}": cos[j] for j in range(nf)}))
        q = par + perp
        for c, (p, t) in enumerate(D["test"]):
            rows.append(dict(dataset=camp, fold=k, plant=pn.plants[p], week=str(pn.weeks[t].date()), p=int(p), t=int(t),
                             samples=";".join(ids.get((p, t), [])), q_per_genus=q[c] / e.shape[1],
                             d_par=par[c] / ep, d_perp=perp[c] / eq, flag=bool(q[c] / e.shape[1] > thr),
                             **{f"f{j + 1}": f[c, j] * sgn[j] for j in range(nf)}))
        print(f"[{camp} fold {k}] K={M['K']} alpha={M['alpha']} nu={nu} cos={np.round(cos[:nf], 2)}", flush=True)
    df = pd.DataFrame(rows)
    cv = Q.covariates(raw[df.p, df.t], panel_cols, tax.domain.to_numpy())
    df = pd.concat([df, cv, Q.centre_within(pd.concat([df[["plant"]], cv], axis=1), COV, "plant").add_prefix("c_")], axis=1)
    df["n_cells_panel_obs"] = int(pn.obs.sum())
    df.to_csv(out / f"cells_{camp}.csv", index=False)
    pd.DataFrame(fits).to_csv(out / f"fits_{camp}.csv", index=False)
    print("saved", camp, len(df), "cells of", int(pn.obs.sum()), "observed", flush=True)


def main(cfg_path, mode, *args):
    cfg = yaml.safe_load(Path(cfg_path).read_text())
    out = Path(cfg_path).parent / mode / "tables"
    out.mkdir(parents=True, exist_ok=True)
    toy(cfg, out) if mode == "toy" else real(cfg, out, args[0])


if __name__ == "__main__":
    main(*sys.argv[1:])
