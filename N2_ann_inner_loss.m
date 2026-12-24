function N2_ann_inner_loss(seed, quick)
% N2_ann_inner_loss  Reviewer 1, comment 6: inner validation loss for every outer fold.
%   For each outer protocol (LOCO, LOGO, LOPO) and each outer fold, this reports:
%     - the inner 5-fold validation MSE (kV^2) for every hidden size H in {2,3,4,5}
%       for the plain network, and for H = 4 for the penalized network;
%     - the hidden size selected, the training cost of the final fit, and the test APE;
%     - the inner fold assignment of every training condition (for reproducibility).
%   Inner folds are random splits of the TRAINING conditions (condition-level units).
%
%   Usage:  N2_ann_inner_loss                 % full run, seed 1
%           N2_ann_inner_loss(2)              % another seed
%           N2_ann_inner_loss(1, true)        % quick check: LOCO, first 3 folds only
%   Outputs (current folder): inner_loss_by_fold.csv, inner_fold_assignments.csv
if nargin < 1 || isempty(seed), seed = 1; end
if nargin < 2, quick = false; end
here = fileparts(mfilename('fullpath'));
addpath(here);
[D, Pg, Pa, V, S] = load_condition_data(fileparts(here)); %#ok<ASGLU>
s = ann_settings();
[gd, gp] = ann_grid(s);
[x1, x2, t] = ann_inputs(D, Pa, V);
n = numel(V);

fidL = fopen('inner_loss_by_fold.csv', 'w');
fprintf(fidL, 'seed,protocol,fold,n_test,model,H_selected,inner_MSE_H2,inner_MSE_H3,inner_MSE_H4,inner_MSE_H5,final_train_cost,test_APE_mean\n');
fidA = fopen('inner_fold_assignments.csv', 'w');
fprintf(fidA, 'seed,protocol,fold,model,condition,gap_mm,gauge_MPa,role\n');

protocols = {'LOCO', 'LOGO', 'LOPO'};
rng(seed);
for pr = 1:numel(protocols)
    proto = protocols{pr};
    [folds, labels] = ann_folds(proto, D, Pg);
    nf = numel(folds);
    if quick && strcmp(proto, 'LOCO'), nf = min(3, nf); end
    if quick && ~strcmp(proto, 'LOCO'), break; end
    for f = 1:nf
        te = folds{f};
        trn = setdiff((1:n).', te);
        % ---- plain network: H chosen by inner CV, 3 inner restarts, 6 final restarts
        rng(100000*seed + 1000*(pr-1) + 10*f + 1);     % fixed seed per fit: results do not depend on fit order
        [Hb, imse, assign] = ann_cv_select(x1, x2, t, V, trn, s.HLIST, false, 3, s, gd, gp);
        [th, ~, cost] = ann_fit(x1(trn), x2(trn), t(trn), Hb, false, 6, s, gd, gp, []);
        ape = 100*abs(ann_predict(th, Hb, D(te), Pa(te)) - V(te))./V(te);
        fprintf(fidL, '%d,%s,%s,%d,plain,%d,%s,%s,%s,%s,%.10g,%.6f\n', seed, proto, labels{f}, numel(te), Hb, ...
            fmtv(imse,1), fmtv(imse,2), fmtv(imse,3), fmtv(imse,4), cost, mean(ape));
        write_assign(fidA, seed, proto, labels{f}, 'plain', assign, trn, te, D, Pg);
        % ---- penalized network: H = 4 fixed, 3 restarts; inner CV reports the H = 4 inner MSE
        rng(100000*seed + 1000*(pr-1) + 10*f + 2);
        [~, imseP, assignP] = ann_cv_select(x1, x2, t, V, trn, s.H_PEN, true, 3, s, gd, gp);
        rng(100000*seed + 1000*(pr-1) + 10*f + 2);      % reseed: same final fit as the budget run (config C)
        [thP, ~, costP] = ann_fit(x1(trn), x2(trn), t(trn), s.H_PEN, true, 3, s, gd, gp, []);
        apeP = 100*abs(ann_predict(thP, s.H_PEN, D(te), Pa(te)) - V(te))./V(te);
        fprintf(fidL, '%d,%s,%s,%d,penalized,%d,NA,NA,%.4f,NA,%.10g,%.6f\n', seed, proto, labels{f}, numel(te), ...
            s.H_PEN, imseP, costP, mean(apeP));
        write_assign(fidA, seed, proto, labels{f}, 'penalized', assignP, trn, te, D, Pg);
        fprintf('%s fold %d/%d (%s) done\n', proto, f, nf, labels{f});
    end
end
fclose(fidL); fclose(fidA);
fprintf('Written inner_loss_by_fold.csv and inner_fold_assignments.csv\n');
end

function s = fmtv(v, i)
if i <= numel(v), s = sprintf('%.4f', v(i)); else, s = 'NA'; end
end

function write_assign(fid, seed, proto, lab, model, assign, trn, te, D, Pg)
for k = 1:numel(trn)
    j = trn(k);
    fprintf(fid, '%d,%s,%s,%s,%d,%g,%.2f,%d\n', seed, proto, lab, model, j, D(j), Pg(j), assign(j));
end
for k = 1:numel(te)
    j = te(k);
    fprintf(fid, '%d,%s,%s,%s,%d,%g,%.2f,test\n', seed, proto, lab, model, j, D(j), Pg(j));
end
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
