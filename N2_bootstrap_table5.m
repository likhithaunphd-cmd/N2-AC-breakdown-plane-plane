function N2_bootstrap_table5()
% N2_bootstrap_table5  Table 5 ANN rows and paired gap-block bootstrap intervals (MATLAB version).
%   Run from MATLAB after N2_ann_budget_match, with the package folder structure unchanged:
%     data/N2_43condition_readings.csv
%     outputs/budget_loco_per_condition.csv   (written by N2_ann_budget_match)
%     outputs/ml_loco_predictions_matlab.csv  (GPR and SVR, written by N2_gpr_svr_matlab)
%     outputs/r2_loco_predictions.csv         (thin-plate spline, supplied)
%   Table 5 ANN rows use seed 1 of configuration A (plain) and C (penalized).
%   Writes outputs/table5_ann_rows.csv and outputs/r2_bootstrap_top5_matlab.csv.
here = fileparts(mfilename('fullpath'));
OUT = fullfile(here, 'outputs');
SEED = 1; PLAIN = 'A plain cvH 3/6'; PEN = 'C pen H4 3';

% ---- measured voltages (reported average, column 16)
[G, P, V] = read_data(fullfile(here, 'data', 'N2_43condition_readings.csv'));
keys = arrayfun(@(g,p) sprintf('%d_%d', round(g), round(p*100)), G, P, 'UniformOutput', false);
n = numel(V);
assert(n == 43, 'expected 43 conditions');

% ---- ANN per-condition APE, seed 1
[ann.plain, ok1] = read_ape(fullfile(OUT,'budget_loco_per_condition.csv'), SEED, PLAIN, keys);
[ann.pen,   ok2] = read_ape(fullfile(OUT,'budget_loco_per_condition.csv'), SEED, PEN, keys);
assert(ok1 && ok2, 'seed-1 per-condition APE missing for one of the ANN configurations');

% ---- GPR, SVR and thin-plate spline
mlfile = fullfile(OUT,'ml_loco_predictions_matlab.csv');        % GPR and SVR from N2_gpr_svr_matlab
assert(exist(mlfile,'file') == 2, 'run N2_gpr_svr_matlab first');
M = read_pred(mlfile, keys, V, {'GPR','SVR'});
S = read_pred(fullfile(OUT,'r2_loco_predictions.csv'), keys, V, {'thin-plate spline'});
A.GPR = M.GPR; A.SVR = M.SVR; A.spline = S.thin_plate_spline;
A.plain = ann.plain; A.pen = ann.pen;
names = {'GPR','spline','SVR','LM-ANN plain','LM-ANN penalized'};
ape = {A.GPR, A.spline, A.SVR, A.plain, A.pen};

% ---- Table 5 ANN rows
fid = fopen(fullfile(OUT,'table5_ann_rows.csv'),'w');
fprintf(fid,'model,LOCO_MAPE,LOCO_RMSE_kV,LOCO_R2,within_5pct,max_abs_error_pct\n');
for k = 4:5
    a = ape{k}; err = a/100 .* V;
    rmse = sqrt(mean(err.^2));
    r2 = 1 - sum(err.^2)/sum((V - mean(V)).^2);
    fprintf(fid,'%s,%.2f,%.2f,%.3f,%.1f,%.2f\n', names{k}, mean(a), rmse, r2, 100*mean(a<=5), max(a));
    fprintf('%-18s MAPE %.2f  RMSE %.2f  R2 %.3f  within5 %.1f%%  max %.2f\n', names{k}, mean(a), rmse, r2, 100*mean(a<=5), max(a));
end
fclose(fid);

% ---- paired gap-block bootstrap, five strongest models by LOCO MAPE
mape = cellfun(@mean, ape);
[~, ord] = sort(mape);
top = ord(1:5);
gaps = unique(G);
rowsG = cell(numel(gaps),1);
for g = 1:numel(gaps), rowsG{g} = find(G == gaps(g)); end
B = 5000;
rng(1);
picks = randi(numel(gaps), B, numel(gaps));
fid = fopen(fullfile(OUT,'r2_bootstrap_top5_matlab.csv'),'w');
fprintf(fid,'model_A,model_B,mape_difference_A_minus_B,ci_low_2.5,ci_high_97.5\n');
fprintf('\nLOCO MAPE (top five): ');
for k = top(:)', fprintf('%s %.2f; ', names{k}, mape(k)); end
fprintf('\n');
for i = 1:5
    for j = i+1:5
        a = top(i); b = top(j);
        d0 = mape(a) - mape(b);
        bs = zeros(B,1);
        for s = 1:B
            r = vertcat(rowsG{picks(s,:)});
            bs(s) = mean(ape{a}(r)) - mean(ape{b}(r));
        end
        bs = sort(bs);
        lo = bs(floor(0.025*B)+1); hi = bs(ceil(0.975*B));
        fprintf(fid,'%s,%s,%.2f,%.2f,%.2f\n', names{a}, names{b}, d0, lo, hi);
        fprintf('  %-18s - %-18s %6.2f  [%6.2f, %6.2f]\n', names{a}, names{b}, d0, lo, hi);
    end
end
fclose(fid);
fprintf('Written outputs/table5_ann_rows.csv and outputs/r2_bootstrap_top5_matlab.csv\n');
end

function [G, P, V] = read_data(f)
fid = fopen(f,'r'); rows = {};
while true
    L = fgetl(fid); if ~ischar(L), break; end
    v = str2double(strsplit(strtrim(L), ',', 'CollapseDelimiters', false));
    if numel(v) >= 16 && all(~isnan(v(1:2))) && any(abs(v(1)-[0.10 0.20 0.30]) < 1e-9)
        rows{end+1} = v; %#ok<AGROW>
    end
end
fclose(fid);
M = vertcat(rows{:});
G = M(:,2); P = round(M(:,1)*100)/100; V = M(:,16);
end

function [a, ok] = read_ape(f, seed, cfg, keys)
a = nan(numel(keys),1); ok = false;
fid = fopen(f,'r'); fgetl(fid);
while true
    L = fgetl(fid); if ~ischar(L), break; end
    t = strsplit(strtrim(L), ',', 'CollapseDelimiters', false);
    if str2double(t{1}) ~= seed || ~strcmp(t{2}, cfg) || ~strcmp(t{3}, 'LOCO'), continue; end
    idx = find_key(keys, str2double(t{4}), str2double(t{5}));
    a(idx) = str2double(t{6});
end
fclose(fid);
ok = ~any(isnan(a));
end

function idx = find_key(keys, g, p)
idx = find(strcmp(keys, sprintf('%d_%d', round(g), round(p*100))), 1);
end

function out = read_pred(f, keys, V, names)
% returns APE (%) for the requested prediction columns, keyed like keys
fid = fopen(f,'r'); hdr = strsplit(strtrim(fgetl(fid)), ',');
cols = zeros(1,numel(names));
for c = 1:numel(names), cols(c) = find(strcmp(hdr, names{c}), 1); end
gcol = find(strcmp(hdr,'gap_mm'),1); pcol = find(strcmp(hdr,'gauge_MPa'),1); vcol = find(strcmp(hdr,'measured_kV'),1);
for c = 1:numel(names), out.(fname(names{c})) = nan(numel(keys),1); end
while true
    L = fgetl(fid); if ~ischar(L), break; end
    t = str2double(strsplit(strtrim(L), ',', 'CollapseDelimiters', false));
    idx = find_key(keys, t(gcol), t(pcol));
    if isempty(idx), continue; end
    for c = 1:numel(names)
        out.(fname(names{c}))(idx) = 100*abs(t(cols(c)) - t(vcol))/t(vcol);
    end
end
fclose(fid);
end

function f = fname(s)
f = regexprep(s, '[^A-Za-z0-9]', '_');
end
