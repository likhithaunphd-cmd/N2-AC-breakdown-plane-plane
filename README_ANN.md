# LM-ANN code (MATLAB; also runs in GNU Octave)

Files (in this folder, `ann/`):

- `ann_settings.m` settings: weight decay 1e-3, mu = 2, H in {2,...,5}, H = 4 for the penalized network, 5 inner folds, 300 LM iterations.
- `ann_inputs.m`, `ann_grid.m` scaling and penalty grid (29 x 21 over d = 1-15 mm, pabs = 0.2-0.4 MPa).
- `ann_forward.m`, `ann_residual.m`, `lm_minimize.m`, `ann_fit.m`, `ann_predict.m`, `ann_audit.m` network, loss, Levenberg-Marquardt fit, prediction and monotonicity audit (141 x 101 grid). No toolbox.
- `ann_folds.m`, `ann_inner_folds.m`, `ann_cv_select.m` outer folds (LOCO, LOGO, LOPO), random condition-level inner folds, inner cross-validation over H.
- `N2_ann_inner_loss.m` **Reviewer 1, comment 6**: inner validation MSE for every outer fold, selected H, training cost, test APE, and the inner fold assignment of every condition. Output: `inner_loss_by_fold.csv`, `inner_fold_assignments.csv`.
- `N2_ann_budget_match.m` **Reviewer 1, comment 6**: budget-matched re-run of Table 6 in this code, for seeds 1-5 and the four configurations A-D, with LOCO/LOGO/LOPO MAPE and the audit. Output: `budget_match_results.csv`.
- `N2_ann_export_weights.m` **Editor E5 / Reviewer 1, comment 7**: full-precision weights (17 significant digits) for the penalized (H = 4) and plain networks, with a check that the CSV reproduces the fitted predictions. Output: `ann_pen_H4_weights.csv`, `ann_plain_H<H>_weights.csv`, `ann_export_metadata.txt`.
- `ann_eval_from_csv.m` predicts from an exported weights file, independently of the training code.
- `export/` the exported files from seed 1 (as produced by `N2_ann_export_weights(1)`).
- `DATASET_PREPARATION.md` how the analysis file is produced from the raw records.

Run (from MATLAB or Octave, in any folder; the scripts find `data/` in the parent folder):

    N2_ann_export_weights(1)            % weights and check, about 10 s
    N2_ann_inner_loss(1)                % 61 outer folds, about 15 min in Octave, faster in MATLAB
    N2_ann_budget_match(1:5)            % full Table 6 re-run, long (see note)
    N2_ann_budget_match(1, true)        % quick check only: LOCO, first 3 folds

Quick checks run in this package: `N2_ann_export_weights` reproduces its own predictions from the CSV (difference 0).
`N2_ann_inner_loss(1, true)` and `N2_ann_budget_match(1, true)` run to completion.

Important: these scripts are a re-implementation of the training procedure described in the manuscript.
They are not the original training code, and their weights are not the weights of the original run.
The penalized network from this code gives a monotonicity-violation share of 0.17% (seed 1) against 0.02% in the paper,
and its LOCO MAPE falls within the seed range of Table 6 (see the budget-match output).
The paper's Appendix B weights must be replaced by these exported weights, or the original weights must be confirmed,
before the Appendix B table is published.
