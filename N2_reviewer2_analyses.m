function N2_reviewer2_analyses()
% N2_reviewer2_analyses
% Analyses requested in Reviewer 2 (comments 2, 4 and 5), run on the 43 condition means.
%   A. Corner holdouts: LOCO error of the four corner conditions, and simultaneous
%      removal of all four corners (fit on the other 39, predict the four).
%   B. Endpoint LOGO: error of the 1 mm and 15 mm gap folds, interior gaps, and overall LOGO.
%   C. Signed overprediction (LOCO): largest overprediction, its location, share of positive errors.
%   D. Physical-admissibility audit on the 141 x 101 grid for every model, including the
%      four models missing from the paper's audit (linear, power law, ideal Paschen,
%      three-parameter Paschen). Derivatives are central differences of the fitted model.
%   E. Paired gap-block bootstrap (5000 resamples, gaps resampled as units) for
%      differences in per-condition absolute percentage error (APE).
%
% Usage: keep this file with N2_load_data.m, N2_fit.m, N2_eval.m, paschenV.m, rbfK.m
%        and the data/ folder, then run N2_reviewer2_analyses from MATLAB or Octave.
% Output: r2A_corners.csv, r2B_endpoint_logo.csv, r2C_signed_overprediction.csv,
%         r2D_audit_all_models.csv, r2E_bootstrap.csv   (written to the current folder)

here = fileparts(mfilename('fullpath'));
[D, Pg, Pa, V, S] = N2_load_data(here); %#ok<ASGLU>
n = numel(V);
names = {'Linear (d, p)', 'Full quadratic (d, p)', 'Power law', 'log-quadratic', ...
         'log-quad + interaction', 'thin-plate spline', 'Paschen + gap correction', ...
         'Paschen, 3 parameters', 'Ideal Paschen (peak)'};
nm = numel(names);

% paper values (Table 7 and Table 9/12) for side-by-side checks
paper_loco = [13.32 3.03 5.63 5.58 4.31 1.34 6.08 16.76 32.52];
paper_logo = [13.29 3.03 5.82 5.52 4.17 NaN NaN 17.24 32.52];

%% ---------- LOCO predictions (used by A, C, E) ----------
predL = zeros(n, nm);
for k = 1:nm
    for i = 1:n
        tr = true(n,1); tr(i) = false;
        m = N2_fit(names{k}, D, Pa, V, tr);
        predL(i,k) = N2_eval(m, D(i), Pa(i));
    end
end
apeL = 100*abs(predL - V) ./ V;
fprintf('\nLOCO MAPE check (paper Table 7 in brackets)\n');
for k = 1:nm
    fprintf('  %-26s %7.2f  [%6.2f]\n', names{k}, mean(apeL(:,k)), paper_loco(k));
end

% save LOCO predictions for every classical model (used by the paired bootstrap script)
fid = fopen('r2_loco_predictions.csv', 'w');
fprintf(fid, 'gap_mm,gauge_MPa,measured_kV');
for k = 1:nm, fprintf(fid, ',%s', strrep(names{k}, ',', ';')); end
fprintf(fid, '\n');
for i = 1:n
    fprintf(fid, '%g,%g,%.4f', D(i), Pg(i), V(i));
    for k = 1:nm, fprintf(fid, ',%.6f', predL(i,k)); end
    fprintf(fid, '\n');
end
fclose(fid);

%% ---------- A. Corner holdouts ----------
corners = [1 0.10; 15 0.10; 1 0.30; 13 0.30];
ci = zeros(4,1);
for c = 1:4
    ci(c) = find(D == corners(c,1) & abs(Pg - corners(c,2)) < 1e-9);
end
fprintf('\nA. Corner holdouts (single-condition LOCO APE, %%)\n');
fprintf('%-26s', 'model');
for c = 1:4, fprintf('  %4dmm/%.2f', corners(c,1), corners(c,2)); end
fprintf('\n');
resA = zeros(nm, 4);
for k = 1:nm
    resA(k,:) = apeL(ci, k)';
    fprintf('%-26s', names{k});
    fprintf('  %9.2f', resA(k,:));
    fprintf('\n');
end
% simultaneous removal of all four corners
trC = true(n,1); trC(ci) = false;
simul = zeros(nm, 1);
fprintf('\nA2. All four corners removed together: MAPE on the four corners\n');
for k = 1:nm
    m = N2_fit(names{k}, D, Pa, V, trC);
    p = N2_eval(m, D(ci), Pa(ci));
    simul(k) = mean(100*abs(p - V(ci))./V(ci));
    fprintf('  %-26s %8.2f\n', names{k}, simul(k));
end
write_table('r2A_corners.csv', [names', num2cell([resA, simul])], ...
    {'model', '1mm_0.10', '15mm_0.10', '1mm_0.30', '13mm_0.30', 'all_four_removed_MAPE'});

%% ---------- B. Endpoint LOGO ----------
gaps = unique(D)';
logoPred = zeros(n, nm);
for k = 1:nm
    for g = gaps
        tr = (D ~= g);
        m = N2_fit(names{k}, D, Pa, V, tr);
        te = (D == g);
        logoPred(te,k) = N2_eval(m, D(te), Pa(te));
    end
end
apeG = 100*abs(logoPred - V) ./ V;
fprintf('\nB. Endpoint LOGO (APE, %%)\n');
fprintf('%-26s %9s %9s %11s %9s   [paper LOGO]\n', 'model', 'gap 1mm', 'gap 15mm', 'interior', 'overall');
resB = zeros(nm, 4);
for k = 1:nm
    e1  = mean(apeG(D == 1, k));
    e15 = mean(apeG(D == 15, k));
    inr = mean(apeG(D > 1 & D < 15, k));
    all43 = mean(apeG(:,k));
    resB(k,:) = [e1, e15, inr, all43];
    fprintf('%-26s %9.2f %9.2f %11.2f %9.2f   [%s]\n', names{k}, e1, e15, inr, all43, ...
        iff(isnan(paper_logo(k)), '  -  ', sprintf('%.2f', paper_logo(k))));
end
write_table('r2B_endpoint_logo.csv', [names', num2cell(resB)], ...
    {'model', 'gap_1mm_MAPE', 'gap_15mm_MAPE', 'interior_gaps_MAPE', 'overall_LOGO_MAPE'});

%% ---------- C. Signed overprediction (LOCO) ----------
signed = 100*(predL - V) ./ V;      % positive = overprediction
fprintf('\nC. Signed LOCO error (%%; positive = overprediction)\n');
fprintf('%-26s %10s %8s %10s %12s\n', 'model', 'max over', 'at d,p', 'share over', 'max under');
rowsC = {};
for k = 1:nm
    [mx, ix] = max(signed(:,k));
    [mn, ~]  = min(signed(:,k));
    share = 100*mean(signed(:,k) > 0);
    fprintf('%-26s %10.2f %4.0fmm/%.2f %9.0f%% %12.2f\n', names{k}, mx, D(ix), Pg(ix), share, mn);
    rowsC(end+1,:) = {names{k}, mx, D(ix), Pg(ix), share, mn}; %#ok<AGROW>
end
write_table('r2C_signed_overprediction.csv', rowsC, ...
    {'model','max_overprediction_pct','gap_mm','gauge_MPa','share_overpredicted_pct','max_underprediction_pct'});

%% ---------- D. Physical-admissibility audit (141 x 101 grid) ----------
gd = linspace(1, 15, 141);             % gap, mm
gp = linspace(0.10, 0.30, 101);        % gauge pressure, MPa
[GD, GP] = meshgrid(gd, gp);
d = GD(:); pg = GP(:); pabs = pg + 0.1;
hd = 1e-5; hp = 1e-6;
fprintf('\nD. Audit on 141 x 101 grid (models fitted on all 43 conditions)\n');
fprintf('%-26s %12s %12s %12s %12s\n', 'model', '%dV/dp<0', 'min dV/dp', '%dV/dd<0', 'min dV/dd');
rowsD = {};
audit_all = zeros(nm, 4);
for k = 1:nm
    m = N2_fit(names{k}, D, Pa, V, true(n,1));
    dVdd = (N2_eval(m, d+hd, pabs) - N2_eval(m, d-hd, pabs)) / (2*hd);
    dVdp = (N2_eval(m, d, pabs+hp) - N2_eval(m, d, pabs-hp)) / (2*hp);
    r = [100*mean(dVdp < 0), min(dVdp), 100*mean(dVdd < 0), min(dVdd)];
    audit_all(k,:) = r;
    fprintf('%-26s %11.2f%% %12.2f %11.2f%% %12.2f\n', names{k}, r(1), r(2), r(3), r(4));
    rowsD(end+1,:) = [names(k), num2cell(r)]; %#ok<AGROW>
end
write_table('r2D_audit_all_models.csv', rowsD, ...
    {'model', 'grid_pct_dVdp_negative', 'min_dVdp_kV_per_MPa', 'grid_pct_dVdd_negative', 'min_dVdd_kV_per_mm'});

%% ---------- E. Paired gap-block bootstrap ----------
rng(1);
B = 5000;
pairs = {'log-quadratic', 'log-quad + interaction'; ...
         'log-quad + interaction', 'thin-plate spline'; ...
         'Paschen + gap correction', 'thin-plate spline'; ...
         'Full quadratic (d, p)', 'thin-plate spline'};
rowsG = cell(numel(gaps), 1);
for g = 1:numel(gaps), rowsG{g} = find(D == gaps(g)); end
fprintf('\nE. Paired gap-block bootstrap of MAPE differences (A minus B), %d resamples\n', B);
fprintf('%-52s %9s %9s %9s\n', 'pair (A - B)', 'diff', 'lo 2.5%', 'hi 97.5%');
rowsE = {};
for pr = 1:size(pairs,1)
    ka = find(strcmp(names, pairs{pr,1}));
    kb = find(strcmp(names, pairs{pr,2}));
    point = mean(apeL(:,ka)) - mean(apeL(:,kb));
    bs = zeros(B,1);
    for b = 1:B
        pick = randi(numel(gaps), numel(gaps), 1);
        rows = vertcat(rowsG{pick});
        bs(b) = mean(apeL(rows,ka)) - mean(apeL(rows,kb));
    end
    bs = sort(bs);
    lo = bs(floor(0.025*B) + 1);
    hi = bs(ceil(0.975*B));
    fprintf('%-52s %9.2f %9.2f %9.2f\n', [pairs{pr,1} ' - ' pairs{pr,2}], point, lo, hi);
    rowsE(end+1,:) = {[pairs{pr,1} ' - ' pairs{pr,2}], point, lo, hi}; %#ok<AGROW>
end
write_table('r2E_bootstrap.csv', rowsE, {'pair', 'mape_difference', 'ci_low_2.5', 'ci_high_97.5'});
fprintf('\nDone. CSV files written to: %s\n', pwd);
end

%% ---------- helpers ----------
function write_table(fname, rows, header)
fid = fopen(fname, 'w');
fprintf(fid, '%s', strjoin_local(header, ','));
fprintf(fid, '\n');
for r = 1:size(rows,1)
    cells = cell(1, size(rows,2));
    for c = 1:size(rows,2)
        v = rows{r,c};
        if ischar(v), cells{c} = v;
        else, cells{c} = sprintf('%.4f', v); end
    end
    fprintf(fid, '%s\n', strjoin_local(cells, ','));
end
fclose(fid);
end

function s = strjoin_local(c, sep)
s = c{1};
for i = 2:numel(c), s = [s sep c{i}]; end %#ok<AGROW>
end

function out = iff(cond, a, b)
if cond, out = a; else, out = b; end
end
