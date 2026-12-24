function N2_run_everything()
% N2_run_everything
%   Runs every MATLAB step behind the paper's tables and figures, in dependency order,
%   and then lists any expected output that is still missing.
%
%   Requirements: MATLAB R2019a or later with the Statistics and Machine Learning Toolbox
%   (fitrgp, fitrsvm, cvpartition, lillietest). No Python is used anywhere.
%
%   Usage:  open MATLAB, cd to the folder that contains this file, then type
%               N2_run_everything
%
%   A step that fails is logged to outputs/run_log.txt and the run continues.
%   Run time is several hours: the ANN budget match (5 seeds x 4 configurations x
%   3 protocols) and the electrode solver are the longest steps.

here = fileparts(mfilename('fullpath'));
outd = fullfile(here, 'outputs');
if ~exist(outd, 'dir'), mkdir(outd); end
addpath(here);
addpath(fullfile(here, 'ann'));
logid = fopen(fullfile(outd, 'run_log.txt'), 'w');

% Each step: a title and the MATLAB statement(s) to run. Scripts that write relative
% file names run with the working folder set to outputs/; N2_E5_check_weights reads
% relative paths and runs from the repository root.
steps = {
  'Table 5 classical models and drift test',         'cd(outd); N2_run_all;';
  'Reviewer 2 analyses (corners, endpoints, audit)', 'cd(outd); N2_reviewer2_analyses;';
  'SVR repeat-fit determinism check',                'cd(outd); N2_svr_determinism_check;';
  'GPR and SVR: LOCO, LOGO, LOPO, grid and audit',   'cd(outd); N2_gpr_svr_matlab;';
  'Table 8: LOPO by held-out pressure (GPR, SVR)',   'cd(outd); N2_lopo_by_pressure_matlab;';
  'ANN budget match (Table 6), seeds 1-5',           'cd(outd); N2_ann_budget_match(1:5, false);';
  'ANN inner validation losses and fold files',      'cd(outd); N2_ann_inner_loss(1, false);';
  'ANN full-precision weight export (seed 1)',       'cd(outd); N2_ann_export_weights(1);';
  'Table 5 ANN rows and paired gap-block bootstrap', 'cd(outd); N2_bootstrap_table5;';
  'Monotone-network penalty sweep',                  'cd(outd); N2_monotone_sweep_matlab;';
  'Electrode boundary sensitivity (Section 4.8)',    'cd(outd); N2_electrode_sensitivity(0.125, false);';
  'Figure 8 (five panels) and audit shares',         'cd(outd); N2_fig8_all_matlab;';
  'Weight check, Table B1 (E5)',                     'cd(here); N2_E5_check_weights;';
  'Normality (Lilliefors) and Paschen pair test',    'cd(outd); N2_extra_checks;';
  'Figure 7 (LOCO, LOGO, LOPO bars)',                'cd(outd); N2_fig7_matlab;';
  'Offset, atmosphere, per-gap error, GPR kernel',   'cd(outd); N2_missing_numbers;';
};

prev = pwd;
nsteps = size(steps, 1);
for k = 1:nsteps
    msg = sprintf('[%d/%d] %s', k, nsteps, steps{k, 1});
    fprintf('%s\n', msg); fprintf(logid, '%s\n', msg);
    try
        eval(steps{k, 2});
        fprintf(logid, '      done\n');
    catch ME
        fprintf('      FAILED: %s\n', ME.message);
        fprintf(logid, '      FAILED: %s\n', ME.message);
    end
    cd(prev);
end

% ---- completeness check: every file that the manuscript cites
expected = {
  'outputs/results_table5.csv', 'outputs/results_drift.csv', ...
  'outputs/r2_loco_predictions.csv', 'outputs/r2D_audit_all_models.csv', ...
  'outputs/ml_loco_predictions_matlab.csv', 'outputs/gpr_svr_audit_matlab.csv', ...
  'outputs/ml_logo_lopo_matlab.csv', 'outputs/gpr_svr_grid_matlab.csv', ...
  'outputs/lopo_by_pressure_matlab.csv', ...
  'outputs/budget_loco_per_condition.csv', 'outputs/budget_match_results.csv', ...
  'outputs/inner_loss_by_fold.csv', 'outputs/inner_fold_assignments.csv', ...
  'outputs/table5_ann_rows.csv', 'outputs/r2_bootstrap_top5_matlab.csv', ...
  'outputs/monotone_sweep_matlab.csv', 'outputs/electrode_sensitivity.csv', ...
  'outputs/fig8_all_shares.csv', 'outputs/normality_and_pairs.csv', ...
  'outputs/Figure7_loco_logo_lopo.png', ...
  'ann/ann_pen_H4_weights.csv', 'ann/ann_plain_H4_weights.csv'};
missing = {};
for k = 1:numel(expected)
    if exist(fullfile(here, expected{k}), 'file') ~= 2, missing{end+1} = expected{k}; end %#ok<AGROW>
end
if isempty(missing)
    msg = 'All expected output files are present.';
else
    msg = ['Missing outputs: ' strjoin(missing, ', ')];
end
fprintf('\n%s\n', msg); fprintf(logid, '\n%s\n', msg);
fclose(logid);
end
