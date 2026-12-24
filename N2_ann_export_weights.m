function N2_ann_export_weights(seed)
% N2_ann_export_weights  Reviewer 1, comment 7 and editor item E5: export full-precision weights.
%   Fits, on all 43 conditions and with the given seed:
%     - the penalized network (H = 4, 3 restarts), and
%     - the plain network (H chosen by 5-fold inner CV in {2,3,4,5}, 6 final restarts).
%   Writes the weights with 17 significant digits, and checks that the CSV reproduces the
%   fitted predictions exactly.
%
%   Usage:  N2_ann_export_weights            % seed 1
%   Outputs (current folder):
%     ann_pen_H4_weights.csv, ann_plain_H<H>_weights.csv, ann_export_metadata.txt
if nargin < 1 || isempty(seed), seed = 1; end
here = fileparts(mfilename('fullpath'));
addpath(here);
[D, Pg, Pa, V, S] = load_condition_data(fileparts(here)); %#ok<ASGLU>
s = ann_settings();
[gd, gp] = ann_grid(s);
[x1, x2, t] = ann_inputs(D, Pa, V);
n = numel(V);
rng(seed);
all_idx = (1:n).';

% penalized network
[thP, ~, costP] = ann_fit(x1, x2, t, s.H_PEN, true, 3, s, gd, gp, []);
writeW('ann_pen_H4_weights.csv', thP, s.H_PEN);
[shareP, minP] = ann_audit(thP, s.H_PEN);
predP = ann_predict(thP, s.H_PEN, D, Pa);
mapeP = 100*mean(abs(predP - V)./V);

% plain network, H by inner CV on all 43 conditions
[Hb, innerMSE] = ann_cv_select(x1, x2, t, V, all_idx, s.HLIST, false, 3, s, gd, gp);
[thL, ~, costL] = ann_fit(x1, x2, t, Hb, false, 6, s, gd, gp, []);
fname = sprintf('ann_plain_H%d_weights.csv', Hb);
writeW(fname, thL, Hb);
[shareL, minL] = ann_audit(thL, Hb);
predL = ann_predict(thL, Hb, D, Pa);
mapeL = 100*mean(abs(predL - V)./V);

% check: the CSV must reproduce the fitted predictions
chkP = max(abs(ann_eval_from_csv('ann_pen_H4_weights.csv', D, Pa) - predP));
chkL = max(abs(ann_eval_from_csv(fname, D, Pa) - predL));
fprintf('CSV check (max |difference|, kV): penalized %.3e, plain %.3e\n', chkP, chkL);

fid = fopen('ann_export_metadata.txt', 'w');
fprintf(fid, 'Full-precision LM-ANN weights, exported by N2_ann_export_weights.m\n');
fprintf(fid, 'Seed: %d (base MATLAB or GNU Octave random stream; see note below)\n', seed);
fprintf(fid, 'Network: tanh hidden layer, H hidden units, linear output; 4H+1 parameters.\n');
fprintf(fid, 'Input scaling (fixed physical bounds, not estimated from data):\n');
fprintf(fid, '  d_hat    = 2*(d - 1)/14 - 1           (d in mm, 1-15)\n');
fprintf(fid, '  p_hat    = 2*(pabs - 0.2)/0.2 - 1     (pabs in MPa, absolute = gauge + 0.1; 0.2-0.4)\n');
fprintf(fid, 'Output: Vpk_kV = 100*( sum_j w_out_j * tanh(w_d_j*d_hat + w_p_j*p_hat + b_j) + b_out )\n');
fprintf(fid, 'Training: least squares with weight decay lambda = %g; penalized network adds\n', s.LAM);
fprintf(fid, '  sqrt(mu)*0.1*hinge on a 29 x 21 grid, mu = %g. LM with finite-difference Jacobian.\n', s.MU);
fprintf(fid, 'Initial weights N(0, %g^2); best of the restarts by training cost.\n', s.INIT_SD);
fprintf(fid, '\nPenalized network: H = %d, 3 restarts\n', s.H_PEN);
fprintf(fid, '  training cost %.6g; in-sample MAPE %.3f %%; audit: %.3f %% of grid dV/dp<0, min %.3f kV/MPa\n', costP, mapeP, shareP, minP);
fprintf(fid, 'Plain network: H = %d chosen by 5-fold inner CV (inner MSE kV^2: %s), 6 restarts\n', Hb, mat2str(innerMSE, 4));
fprintf(fid, '  training cost %.6g; in-sample MAPE %.3f %%; audit: %.3f %% of grid dV/dp<0, min %.3f kV/MPa\n', costL, mapeL, shareL, minL);
fprintf(fid, '\nNote: these weights come from this MATLAB re-implementation of the training procedure.\n');
fprintf(fid, 'They are not the weights of the original training run; the LOCO results of the\n');
fprintf(fid, 're-implementation are reported in the manuscript and differ from Table 5 within the\n');
fprintf(fid, 'seed range of Table 6.\n');
fclose(fid);
fprintf('Written ann_pen_H4_weights.csv, %s, ann_export_metadata.txt\n', fname);
end

function writeW(fname, th, H)
fid = fopen(fname, 'w');
fprintf(fid, 'neuron,w_d_hat,w_p_hat,b_hidden,w_out\n');
for j = 1:H
    fprintf(fid, '%d,%.17g,%.17g,%.17g,%.17g\n', j, th(j), th(H+j), th(2*H+j), th(3*H+j));
end
fprintf(fid, 'bias_out,,,,%.17g\n', th(4*H+1));
fclose(fid);
end

function [D, Pg, Pa, V, S] = load_condition_data(root)
% load_condition_data  Read the 43 condition means and their ten shots (local copy).
%   root : folder that contains data/N2_43condition_readings.csv
CSV = 'N2_43condition_readings.csv';
cands = {fullfile(root, 'data', CSV), fullfile(pwd, 'data', CSV), fullfile(root, CSV)};
f = '';
for c = 1:numel(cands)
    if exist(cands{c}, 'file') == 2, f = cands{c}; break; end
end
if isempty(f)
    error('Data file %s not found. Looked in: %s ; %s ; %s. Keep the data/ folder beside ann/.', CSV, cands{:});
end
fid = fopen(f, 'r');
rows = {};
while true
    L = fgetl(fid);
    if ~ischar(L), break; end
    v = str2double(strsplit(strtrim(L), ','));
    if numel(v) >= 12 && all(~isnan(v(1:12)))
        rows{end+1} = v; %#ok<AGROW>
    end
end
fclose(fid);
M  = vertcat(rows{:});
Pg = round(M(:,1)*100)/100;
keep = ismember(Pg, [0.10 0.20 0.30]);
M  = M(keep,:);  Pg = Pg(keep);
D  = M(:,2);  S = M(:,3:12);  V = M(:,16);
Pa = Pg + 0.1;
assert(numel(V) == 43, 'Expected 43 conditions, found %d', numel(V));
end
