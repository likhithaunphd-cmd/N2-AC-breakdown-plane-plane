function N2_ann_budget_match(seeds, quick)
% N2_ann_budget_match  Reviewer 1, comment 6: budget match re-run in the main code (Table 6).
%   Four training configurations, each run for every seed with the same outer protocols:
%     A  plain network, H by inner CV in {2,3,4,5}, 3 inner / 6 final restarts
%     B  plain network, H = 4 fixed, 3 restarts
%     C  penalized network, H = 4 fixed, 3 restarts (main benchmark)
%     D  penalized network, H by inner CV in {2,3,4,5}, 3 inner / 6 final restarts
%   For each: LOCO, LOGO and LOPO MAPE (pooled over the 43 conditions), and the monotonicity
%   audit (share of the 141 x 101 grid with dV/dpabs < 0, and the minimum slope), with the
%   model fitted on all 43 conditions.
%
%   Usage:  N2_ann_budget_match                 % seeds 1:5 (full run; long)
%           N2_ann_budget_match(1, true)        % quick check: seed 1, LOCO first 3 folds
%   Output: budget_match_results.csv (one row per config, seed, protocol) and a summary.
if nargin < 1 || isempty(seeds), seeds = 1:5; end
if nargin < 2, quick = false; end
here = fileparts(mfilename('fullpath'));
addpath(here);
[D, Pg, Pa, V, S] = load_condition_data(fileparts(here)); %#ok<ASGLU>
s = ann_settings();
[gd, gp] = ann_grid(s);
[x1, x2, t] = ann_inputs(D, Pa, V);
n = numel(V);

cfg = struct('name', {'A plain cvH 3/6', 'B plain H4 3/3', 'C pen H4 3', 'D pen cvH 3/6'}, ...
             'penalty', {false, false, true, true}, ...
             'cv', {true, false, false, true}, ...
             'Hfix', {NaN, s.H_PEN, s.H_PEN, NaN}, ...
             'restartsInner', {3, 3, 3, 3}, ...
             'restartsFinal', {6, 3, 3, 6});
kk = [1 4 2 5];   % seed index per configuration: A = 1 and C = 2 match the inner-loss run

fidc0 = fopen('budget_loco_per_condition.csv', 'w'); fprintf(fidc0, 'seed,config,protocol,gap_mm,gauge_MPa,APE_pct\n'); fclose(fidc0);
fid = fopen('budget_match_results.csv', 'w');
fprintf(fid, 'config,seed,protocol,MAPE_pct,audit_share_dVdp_negative_pct,audit_min_dVdp_kV_per_MPa,H_mode\n');
for sd = seeds
    rng(sd);
    for c = 1:numel(cfg)
        % ---- outer protocols
        protos = {'LOCO', 'LOGO', 'LOPO'};
        for pr = 1:numel(protos)
            [folds, ~] = ann_folds(protos{pr}, D, Pg);
            nf = numel(folds);
            if quick, nf = min(3, nf); if ~strcmp(protos{pr}, 'LOCO'), continue; end, end
            pooledPred = []; pooledObs = []; Hs = [];
            for f = 1:nf
                te = folds{f};
                trn = setdiff((1:n).', te);
                rng(100000*sd + 1000*(pr-1) + 10*f + kk(c));   % fixed seed per fit
                [H, ~] = choose_H(cfg(c), x1, x2, t, V, trn, s, gd, gp);
                [th, ~, ~] = ann_fit(x1(trn), x2(trn), t(trn), H, cfg(c).penalty, cfg(c).restartsFinal, s, gd, gp, []);
                pooledPred = [pooledPred; ann_predict(th, H, D(te), Pa(te))]; %#ok<AGROW>
                if strcmp(protos{pr}, 'LOCO')
                    fidc = fopen('budget_loco_per_condition.csv', 'a');
                    fprintf(fidc, '%d,%s,%s,%g,%.2f,%.6f\n', sd, cfg(c).name, protos{pr}, D(te), Pg(te), 100*abs(ann_predict(th, H, D(te), Pa(te)) - V(te))/V(te));
                    fclose(fidc);
                end
                pooledObs  = [pooledObs; V(te)]; %#ok<AGROW>
                Hs = [Hs H]; %#ok<AGROW>
            end
            mape = 100*mean(abs(pooledPred - pooledObs)./pooledObs);
            fprintf(fid, '%s,%d,%s,%.4f,NA,NA,%s\n', cfg(c).name, sd, protos{pr}, mape, mat2str(unique(Hs)));
            fprintf('seed %d  %-16s %-5s MAPE %.2f%%\n', sd, cfg(c).name, protos{pr}, mape);
        end
        % ---- monotonicity audit on the full data set
        rng(100000*sd + 3000 + kk(c));                      % fixed seed for the audit fit
        [H, ~] = choose_H(cfg(c), x1, x2, t, V, (1:n).', s, gd, gp);
        [th, ~, ~] = ann_fit(x1, x2, t, H, cfg(c).penalty, cfg(c).restartsFinal, s, gd, gp, []);
        [share, mn] = ann_audit(th, H);
        fprintf(fid, '%s,%d,audit,NA,%.4f,%.4f,%d\n', cfg(c).name, sd, share, mn, H);
        fprintf('seed %d  %-16s audit: %.2f%% of grid dV/dp<0, min %.2f kV/MPa (H=%d)\n', sd, cfg(c).name, share, mn, H);
    end
end
fclose(fid);
fprintf('Written budget_match_results.csv\n');
end

function [H, innerMSE] = choose_H(c, x1, x2, t, V, trn, s, gd, gp)
% choose_H  Hidden size for one training set: inner CV when c.cv is true, otherwise the fixed value.
if c.cv
    [H, innerMSE] = ann_cv_select(x1, x2, t, V, trn, s.HLIST, c.penalty, c.restartsInner, s, gd, gp);
else
    H = c.Hfix; innerMSE = NaN;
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
