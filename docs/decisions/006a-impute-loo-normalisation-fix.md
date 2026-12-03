# ADR-006a: Fix the training-target normalisation in `impute_v1`; rerun as `impute_v1a`

Status: **accepted** 2026-12-03 by the project lead. Amends ADR-006; tasks, folds, methods, metrics and gates
are unchanged.

## The bug

ADR-006 normalises each (plant, genus) with the mean and SD of the cells visible in the fold. Test cells are
hidden, so a test cell's own value is never part of its plant's mean. `ridge_combo` and `gt_impute` are trained
on *visible* cells hidden one at a time (pseudo targets), but those cells were left in the mean and SD. After
hiding pseudo target (p, t), the mean of p's remaining weeks is exactly −z[p, t] / (m − 1) (m = visible weeks of
p), so every temporal feature of p (EWMA, interpolation, local level) is anti-correlated with the target in
training but not at test time. On iid noise with 12 weeks the local-level estimate correlates −0.9 with the
pseudo target (`tests/test_impute.py::test_pseudo_target_not_anticorrelated_with_own_level`).

The effect grows as m shrinks (2024: about 16 weeks per plant), and it shows in the `impute_v1` ridge weights:
the local-level weight was negative in 2024. The test evaluation itself was unbiased, so the bug could only make
`ridge_combo` and `gt_impute` worse than they are; it confounds every `impute_v1` gate, including the toy gate.

## The fix

A pseudo target (p, t) now sees plant p's row normalised with the mean and SD of p's visible weeks **excluding
t**, and its target is expressed on that same scale (`wwdl.impute_data.loo_row` / `loo_view`), exactly as a
test cell is. Other plants' rows are unchanged (as at test time). This is applied wherever pseudo targets are
built: the ridge design matrix and targets, the `gt_impute` training and validation windows, and the anchors
`gt_impute` is trained on. It uses no test-cell value. Test-time code is unchanged.

Tests added: a pseudo cell's own-plant mean is exactly 0 as for a test cell, the fold is restored after the
view, and on iid noise the pseudo target is uncorrelated with the plant's own local level.

## Rerun

`experiments/impute_v1a/` with a config identical to `impute_v1` (same folds, seeds, toy settings, gates):
toy step first, real step only if the ADR-006 toy gate passes. Decision rules are those of ADR-006 Step 1 and
Step 2, verbatim.

The `impute_v1` outputs (toy and real predictions, tables, figures, readouts, notebook 06) were produced with
the bug and are deleted; no number from them is cited. Notebook 06 is rebuilt on `impute_v1a`.
