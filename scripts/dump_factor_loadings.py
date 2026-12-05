"""ADR-014 dump 2: genus loadings of shared factors 1-3, refitted exactly as scripts/run_qc_decomp.py (real).

Usage: python scripts/dump_factor_loadings.py <campaign>
Writes experiments/factor_loadings_v1/tables/{loadings,top20,checks}_<campaign>.csv and
figures/loadings_<campaign>.png. Exits non-zero if a consistency check fails. Descriptive: no test is run.
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_headroom_v3 import ROOT, fold_task  # noqa: E402
from wwdl import cond_joint as CJ  # noqa: E402
from wwdl import qc_decomp as Q  # noqa: E402

CFG = ROOT / "experiments/qc_decomp_v1/config.yaml"
REF = ROOT / "experiments/qc_decomp_v1/real/tables"
OUT = ROOT / "experiments/factor_loadings_v1"


def main(camp):
    from wwdl.impute_data import assign_folds, holdout_cells, make_fold
    from wwdl.tx_data import attach_plants, load_tx
    from wwdl.tx_panel import build_panel
    cfg = yaml.safe_load(CFG.read_text())
    hcfg = yaml.safe_load((ROOT / cfg["headroom_config"]).read_text())
    icfg = yaml.safe_load((ROOT / hcfg["impute_config"]).read_text())
    s, X, tax = load_tx(ROOT)
    s = attach_plants(s, ROOT)
    Rr = icfg["real"]
    pn = build_panel(s, X, tax.index.to_numpy(), camp, Rr["min_weeks"], Rr["min_train"][camp], Rr["min_prevalence"],
                     Rr["n_fm_genera"])
    cells = holdout_cells(pn.obs)
    fid = assign_folds(cells, icfg["folds"], icfg["fold_seed"])
    nf, W0, L, checks = cfg["n_factors_reported"], None, [], []
    ref_fit = pd.read_csv(REF / f"fits_{camp}.csv").set_index("fold")
    ref_cells = pd.read_csv(REF / f"cells_{camp}.csv")
    for k in range(icfg["folds"]):
        fold = make_fold(pn.clr, pn.obs, cells, fid, k)
        D = fold_task(fold, pn.cities, cfg["task"])
        M = CJ.fit_models(D["r_tr"], D["F_tr"], hcfg, hcfg["seed"] + k)  # same fits as headroom_v3 / qc_decomp
        W, d, nu = M["W"], M["d"], M["nu"]
        f = Q.decompose(np.nan_to_num(D["r_te"]), W, d)[0]
        W0 = W if W0 is None else W0
        sgn, cos = Q.align_signs(W, W0)
        L.append(W[:, :nf] * sgn[:nf])
        rf = ref_fit.loc[k]
        same_fit = bool(M["K"] == rf.K and M["alpha"] == rf.alpha and (nu == rf.nu or (np.isinf(nu) and np.isinf(rf.nu))))
        rc = ref_cells[ref_cells.fold == k]
        d1 = float(np.abs(f[:, 0] * sgn[0] - rc.f1.to_numpy()).max())
        checks.append(dict(dataset=camp, fold=k, same_K_alpha_nu=same_fit, max_abs_diff_f1=d1, cos_f1=cos[0]))
        print(checks[-1], flush=True)
    A = np.stack(L)  # (folds, G, nf)
    U = A / np.linalg.norm(A, axis=1, keepdims=True)  # unit norm per fold and factor
    t = tax.loc[pn.genera]
    obs_clr = np.where(pn.obs[:, :, None], pn.clr, np.nan).reshape(-1, len(pn.genera))
    df = pd.DataFrame(dict(dataset=camp, taxid=pn.genera, genus=t.genus.astype(str).values, domain=t.domain.astype(str).values,
                           cls=t["class"].astype(str).values,
                           quintile=pd.qcut(np.nanmean(obs_clr, 0), 5, labels=False) + 1))
    for j in range(nf):
        for k in range(A.shape[0]):
            df[f"f{j + 1}_fold{k}"] = A[k, :, j]
        df[f"f{j + 1}_mean"], df[f"f{j + 1}_sd"] = A[:, :, j].mean(0), A[:, :, j].std(0)
        df[f"f{j + 1}_unit_mean"] = U[:, :, j].mean(0)
    (OUT / "tables").mkdir(parents=True, exist_ok=True)
    (OUT / "figures").mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / f"tables/loadings_{camp}.csv", index=False)
    top = df.reindex(df.f1_mean.abs().sort_values(ascending=False).index).head(20)
    top[["genus", "domain", "cls", "quintile", "f1_mean", "f1_sd", "f1_unit_mean"]].to_csv(OUT / f"tables/top20_{camp}.csv", index=False)
    ck = pd.DataFrame(checks)
    ck.to_csv(OUT / f"tables/checks_{camp}.csv", index=False)

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw=dict(width_ratios=[1, 1.3]))
    doms = df.groupby("domain").size().sort_values(ascending=False).index
    ax[0].boxplot([df.f1_unit_mean[df.domain == dm] for dm in doms], showfliers=True, flierprops=dict(ms=2))
    ax[0].set_xticks(range(1, len(doms) + 1), [f"{dm}\n(n={int((df.domain == dm).sum())})" for dm in doms], fontsize=8)
    ax[0].axhline(0, color="#888888", lw=0.8)
    ax[0].set(ylabel="factor-1 loading (unit norm, mean over folds)", title=f"{camp}: loadings by domain")
    y = np.arange(len(top))[::-1]
    ax[1].barh(y, top.f1_unit_mean, xerr=top.f1_sd / np.linalg.norm(A[:, :, 0], axis=1).mean(), color="#8c8c8c")
    ax[1].set_yticks(y, [f"{g} ({dm[:4]})" for g, dm in zip(top.genus, top.domain)], fontsize=7)
    ax[1].axvline(0, color="#888888", lw=0.8)
    ax[1].set(xlabel="factor-1 loading (unit norm); bar = fold SD", title="top 20 by |mean loading|")
    fig.tight_layout()
    fig.savefig(OUT / f"figures/loadings_{camp}.png", dpi=150)
    ok = ck.same_K_alpha_nu.all() and (ck.max_abs_diff_f1 < 1e-10).all()
    print("ALL CHECKS PASS" if ok else "CHECK FAILED", flush=True)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(sys.argv[1])
