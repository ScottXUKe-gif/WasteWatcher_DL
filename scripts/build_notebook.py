"""Generate notebooks/01_baseline_v1.ipynb (code cells only read saved results)."""

from pathlib import Path

import nbformat as nbf

ROOT = Path(__file__).resolve().parents[1]
md, code = nbf.v4.new_markdown_cell, nbf.v4.new_code_cell

cells = [
    md("# baseline_v1 — is there signal beyond mean reversion?\n\n"
       "Preregistration: `docs/decisions/001-baseline-preregistration.md`. "
       "This notebook only reads `experiments/baseline_v1/{predictions,tables}`; it never refits a model.\n\n"
       "All values are CLR abundances on the primary taxon set (prevalence ≥ 50% in weeks 0–19)."),
    code("""import numpy as np, pandas as pd, matplotlib.pyplot as plt
from pathlib import Path
from wwdl import plots
from wwdl.data import load_nhv, primary_taxon_mask
from wwdl.transform import clr_transform
from wwdl.metrics import per_taxon_mse
ROOT = Path.cwd().parent if Path.cwd().name == 'notebooks' else Path.cwd()
EXP = ROOT / 'experiments/baseline_v1'; FIG = EXP / 'figures'; FIG.mkdir(exist_ok=True)
H = [1, 2, 4, 6]
D = {h: dict(np.load(EXP / f'predictions/primary_h{h}.npz')) for h in H}
summary = pd.read_csv(EXP / 'tables/primary_summary.csv')
folds = pd.read_csv(EXP / 'tables/primary_fold_metrics.csv')
decision = pd.read_csv(EXP / 'tables/primary_decision.csv')
cov = pd.read_csv(EXP / 'tables/primary_coverage.csv')
ds = load_nhv(ROOT / 'data/raw/nhv_filtered.h5ad')
keep = primary_taxon_mask(ds.counts)
CLR = clr_transform(ds.counts[:, keep])
print('taxa:', keep.sum(), ' folds per h:', {h: len(D[h]['origins']) for h in H})
def save(fig, name): fig.savefig(FIG / f'{name}.png', dpi=150, bbox_inches='tight'); plt.show()"""),
    md("## 1. Decision table (ADR-001 rule, h=1, all taxa, ref = rolling_mean_4)\n"
       "Signal requires skill > 0.05, win rate ≥ 70%, and shuffle-control skill within ±0.05."),
    code("decision.style.format(precision=3)"),
    md("## 2. Headline table — RMSE and skill for every model, h=1, subset `all`"),
    code("""cols = ['model','rmse','skill_vs_persistence','win_vs_persistence','skill_vs_rolling_mean_4','win_vs_rolling_mean_4','energy_ratio','aitchison']
summary.query('h==1 and subset==\"all\"')[cols].sort_values('rmse').style.format(precision=3)"""),
    md("## 3. Predicted trajectories\n"
       "### 3a. One-step rolling forecasts (h=1) for a fixed panel of 20 taxa\n"
       "Black = observed CLR. Colored lines = each model's forecast for that week made the week before. "
       "Shaded band = 90% historical-innovation interval of `ridge_ar1`. "
       "Panel: top-10 train-variance taxa + 10 random active taxa (seed 0)."),
    code("""d1 = D[1]
var_rank = np.argsort(CLR[:20].var(0))[::-1]
active = np.flatnonzero((ds.counts[:20, keep] > 0).mean(0) >= 0.8)
rng = np.random.default_rng(0)
panel = list(var_rank[:10]) + list(rng.choice(np.setdiff1d(active, var_rank[:10]), 10, replace=False))
show = ['persistence', 'rolling_mean_4', 'mean_revert_taxon', 'ridge_ar1', 'pca_var4', 'pls_var']
save(plots.rolling_trajectories(d1, panel, show), 'traj_rolling_h1')"""),
    md("### 3b. Multi-horizon forecast paths from three origins (weeks 20, 28, 35)\n"
       "Each colored path starts at the last observed week and connects the h=1,2,4,6 forecasts made at that origin."),
    code("""save(plots.horizon_fans(D, CLR, panel[:8] + panel[10:14], [20, 28, 35], show[:4], d1['taxon_ids']), 'traj_fans')"""),
    md("## 4. Error distributions\n### 4a. Per-taxon MSE across folds (h=1 and h=4)"),
    code("""for h in (1, 4):
    d = D[h]
    pt = pd.DataFrame({m: per_taxon_mse(d['truth'], d['pred'][i]) for i, m in enumerate(d['models'])})
    save(plots.mse_distribution(pt, f'Per-taxon MSE, h={h}, all primary taxa'), f'mse_dist_h{h}')
    print(f'h={h} median per-taxon MSE:'); print(pt.median().sort_values().round(3).to_string())"""),
    md("### 4b. Per-taxon R² relative to rolling_mean_4\nPositive = the model beats the 4-week rolling mean on that taxon across folds."),
    code("""for h in (1, 4):
    r2 = pd.read_csv(EXP / f'tables/primary_per_taxon_r2_h{h}.csv', index_col=0)
    save(plots.per_taxon_distribution(r2, f'Per-taxon R² vs rolling_mean_4, h={h}', 'R²'), f'r2_dist_h{h}')"""),
    md("### 4c. Paired fold-wise MSE difference vs rolling_mean_4\nOne dot per rolling origin. Right-hand labels give the fold win rate."),
    code("""for h in (1, 4):
    save(plots.paired_fold_diff(folds, h, 'all'), f'paired_h{h}')"""),
    md("## 5. Skill vs horizon, by taxon subset"),
    code("""main = summary[~summary.model.str.startswith('shuffle__')]
save(plots.skill_vs_horizon(main, 'rolling_mean_4'), 'skill_vs_h_rm4')
save(plots.skill_vs_horizon(main, 'persistence'), 'skill_vs_h_pers')"""),
    md("## 6. Covariates: AR(1) vs AR(1)+lagged env vs AR(1)+oracle future env"),
    code("""env = summary[summary.model.isin(['ridge_ar1','ridge_ar1_env_lag','ridge_ar1_env_oracle']) & (summary.subset=='all')]
env.pivot(index='h', columns='model', values='skill_vs_rolling_mean_4').style.format(precision=3)"""),
    md("## 7. Shuffle control — what 'no temporal signal' looks like"),
    code("""sh = summary[(summary.subset=='all')]
sh = sh[sh.model.isin(decision.model) | sh.model.str.startswith('shuffle__')]
sh.pivot(index='model', columns='h', values='skill_vs_rolling_mean_4').style.format(precision=3)"""),
    md("## 8. Interval calibration (historical-innovation resampling)"),
    code("cov.pivot_table(index=['model','level'], columns='h', values='coverage').style.format(precision=3)"),
]

nb = nbf.v4.new_notebook(cells=cells, metadata={"kernelspec": {"name": "python3", "display_name": "Python 3", "language": "python"}})
out = ROOT / "notebooks/01_baseline_v1.ipynb"
nbf.write(nb, out)
print("wrote", out)
