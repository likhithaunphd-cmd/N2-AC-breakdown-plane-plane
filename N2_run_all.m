%% N2_run_all.m
% Reproduces the analysis of:
%   "AC Breakdown of Compressed Nitrogen in Plane-Plane Gaps" (IJIES)
%
%   (1) data checks on the 43 condition means (10 shots each),
%   (2) Table 5: LOCO and LOPO-3 MAPE for the Paschen forms, the
%       log-quadratic, interaction, full quadratic and power-law models,
%       and the thin-plate spline,
%   (3) shot-order drift test (Section 4.2).
%
% Usage : unzip N2_supplementary.zip, then run N2_run_all from any MATLAB folder
%         (the script finds the data/ folder beside itself).
% Needs : base MATLAB (any recent release) or GNU Octave 8+. No toolboxes.
% Output: console report, plus results_table5.csv and results_drift.csv.
%
% Conventions (see paper, Sections 2.1, 2.3, 3.3):
%   - Breakdown voltage is the peak value shown on the panel's AC PEAK voltmeter, kV.
%   - Pressures are gauge pressures; absolute pressure = gauge + 0.1 MPa.
%   - Gap d is in mm; Paschen uses d in cm.

function N2_run_all()
clc;
% Locate the data file: first in a data/ folder beside this script, then beside it,
% then in the current folder. This works wherever MATLAB's current folder is.
CSV_NAME  = 'N2_43condition_readings.csv';
here      = fileparts(mfilename('fullpath'));
candidates = {fullfile(here, 'data', CSV_NAME), fullfile(here, CSV_NAME), ...
              fullfile(pwd, 'data', CSV_NAME), fullfile(pwd, CSV_NAME)};
DATA_FILE = '';
for c = 1:numel(candidates)
    if exist(candidates{c}, 'file') == 2
        DATA_FILE = candidates{c};
        break;
    end
end
assert(~isempty(DATA_FILE), ['Cannot find %s. Keep N2_run_all.m next to the data folder ' ...
    '(data\%s), or unzip the whole N2_supplementary package and run from there.'], CSV_NAME, CSV_NAME);
fprintf('Reading data from: %s\n', DATA_FILE);
THREE     = [0.10 0.20 0.30];       % analysed gauge pressures, MPa
N_EXPECT  = 43;

%% ---------- read data by column position ----------
% plain-text reader (works in MATLAB and GNU Octave); rows whose first
% twelve fields are not numbers (title, header, blank lines) are skipped
fid = fopen(DATA_FILE, 'r');
assert(fid > 0, 'Cannot open %s.', DATA_FILE);
rowsList = {};
while true
    L = fgetl(fid);
    if ~ischar(L), break; end
    vals = str2double(strsplit(strtrim(L), ','));
    if numel(vals) >= 12 && all(~isnan(vals(1:12)))
        rowsList{end+1} = vals; %#ok<SAGROW>
    end
end
fclose(fid);
assert(~isempty(rowsList), 'No numeric data rows found in %s.', DATA_FILE);
nc = numel(rowsList{1});
M  = vertcat(rowsList{:});
assert(ismember(nc, [13 17]), ...
    'File has %d columns; expected 13 (condition means only) or 17 (full CSV layout).', nc);

Pg = round(M(:,1)*100)/100;                   % gauge pressure, MPa
D  = M(:,2);                             % gap, mm
S  = M(:,3:12);                          % ten shots, kV (peak)
if nc == 13
    V = M(:,13);                         % reported average, kV
else
    V = M(:,16);                         % reported average (CSV column 16)
end

keep = ismember(Pg, THREE);              % removes 0.15 and 0.25 MPa if present
Pg = Pg(keep);  D = D(keep);  S = S(keep,:);  V = V(keep);
Pa = Pg + 0.1;                           % absolute pressure, MPa
n  = numel(V);
assert(n == N_EXPECT, 'Expected %d conditions after filtering, found %d.', N_EXPECT, n);

%% ---------- (1) data checks ----------
fprintf('=== Data checks ===\n');
fprintf('Conditions: %d, shots: %d\n', n, numel(S));
fprintf('Max |mean(shots) - reported average| = %.4f kV\n', max(abs(mean(S,2) - V)));
cv = 100*std(S, 0, 2) ./ mean(S, 2);
fprintf('Shot CV range: %.2f%% to %.2f%%, median %.2f%%\n', min(cv), max(cv), median(cv));
fprintf('Highest single shot: %.2f kV\n\n', max(S(:)));

%% ---------- (2) Table 5: LOCO and LOPO-3 ----------
models = {'Ideal Paschen (peak)', 'log-quadratic', 'log-quad + interaction', ...
          'full quadratic', 'power law', 'thin-plate spline', 'Paschen + gap correction'};
expected_loco = [32.52  5.58  4.31  3.03  5.63  1.34  6.08];
expected_lopo = [32.52 11.20 10.23 12.25 11.71 10.80 8.54];

fprintf('=== Table 5 (MAPE, %%) ===\n');
fprintf('%-26s %9s %9s   %s\n', 'model', 'LOCO', 'LOPO-3', 'vs paper');
res = zeros(numel(models), 2);
for k = 1:numel(models)
    name = models{k};

    % LOCO: hold out one condition at a time
    yhat = zeros(n, 1);
    for i = 1:n
        tr = true(n, 1);  tr(i) = false;
        yhat(i) = predictModel(name, D, Pa, V, tr, ~tr);
    end
    mLOCO = mape(V, yhat);

    % LOPO-3: hold out each pressure; train on the other two
    yp = [];  yt = [];
    for P = THREE
        te = (Pg == P);
        tr = ismember(Pg, THREE) & ~te;
        yp = [yp; predictModel(name, D, Pa, V, tr, te)];   %#ok<AGROW>
        yt = [yt; V(te)];                                   %#ok<AGROW>
    end
    mLOPO = mape(yt, yp);
    res(k,:) = [mLOCO mLOPO];

    ok = abs(mLOCO - expected_loco(k)) < 0.01 && abs(mLOPO - expected_lopo(k)) < 0.01;
    status = 'match';
    if ~ok, status = 'CHECK'; end
    fprintf('%-26s %9.2f %9.2f   %s\n', name, mLOCO, mLOPO, status);
end

fid = fopen('results_table5.csv', 'w');
fprintf(fid, 'model,LOCO_MAPE_pct,LOPO3_MAPE_pct\n');
for k = 1:numel(models)
    fprintf(fid, '%s,%.2f,%.2f\n', models{k}, res(k,1), res(k,2));
end
fclose(fid);

%% ---------- (3) shot-order drift test (Section 4.2) ----------
shots  = (1:10)';
slopes = zeros(n, 1);  tvals = zeros(n, 1);
resid  = [];  sidx = [];
for i = 1:n
    y = S(i,:)';
    [b, t] = slopeT(shots, y);           % per-condition slope, df = 8
    slopes(i) = b;  tvals(i) = t;
    resid = [resid; y - mean(y)];        %#ok<AGROW>
    sidx  = [sidx;  shots - mean(shots)];%#ok<AGROW>
end
% pooled within-condition slope: residual df = N - n_conditions - 1
bp  = sum(sidx .* resid) / sum(sidx.^2);
rp  = resid - bp*sidx;
df  = numel(sidx) - n - 1;
se  = sqrt(sum(rp.^2)/df / sum(sidx.^2));
tp  = bp / se;
pp  = 2*tcdf_upper(abs(tp), df);

fprintf('\n=== Drift test (Section 4.2) ===\n');
fprintf('Mean per-condition slope: %.4f kV/shot\n', mean(slopes));
fprintf('Conditions with |t| > 2.306 (p < 0.05, df = 8): %d of %d (about 2 expected)\n', ...
        sum(abs(tvals) > 2.306), n);
fprintf('Pooled within-condition slope: %.5f kV/shot, t = %.3f, df = %d, p = %.2f\n', ...
        bp, tp, df, pp);

fid = fopen('results_drift.csv', 'w');
fprintf(fid, 'quantity,value\n');
fprintf(fid, 'mean_slope_kV_per_shot,%.5f\n', mean(slopes));
fprintf(fid, 'conditions_p_below_0.05,%d\n', sum(abs(tvals) > 2.306));
fprintf(fid, 'pooled_slope_kV_per_shot,%.5f\n', bp);
fprintf(fid, 'pooled_t,%.4f\n', tp);
fprintf(fid, 'pooled_df,%d\n', df);
fprintf(fid, 'pooled_p_two_sided,%.4f\n', pp);
fclose(fid);

fprintf('\nDone. Results written to results_table5.csv and results_drift.csv\n');

end  % main function

%% ======================= local functions =======================

function e = mape(y, yhat)
    e = 100*mean(abs((y - yhat)./y));
end

function [b, t] = slopeT(x, y)
    % least-squares slope and t-statistic (df = numel(x) - 2)
    m   = numel(x);
    xm  = mean(x);  ym = mean(y);
    Sxx = sum((x - xm).^2);
    b   = sum((x - xm).*(y - ym)) / Sxx;
    a   = ym - b*xm;
    r   = y - (a + b*x);
    se  = sqrt(sum(r.^2)/(m - 2) / Sxx);
    t   = b / se;
end

function p = tcdf_upper(t, df)
    % upper-tail probability of Student's t, via the regularized incomplete beta
    x = df/(df + t^2);
    p = 0.5 * betainc(x, df/2, 0.5);
end

function kv = paschenKV(dcm, p)
    % ideal Paschen law, Eq. (1): A = 12, B = 342 V/(cm Torr), gamma = 0.01
    % dcm: gap in cm; p: absolute pressure in MPa; result in kV
    pd = (p*7500.6) .* dcm;               % Torr*cm
    kv = 342*pd ./ (log(12*pd) - log(log(1 + 1/0.01))) / 1000;
end

function yhat = tpsPredict(Xtr, ytr, Xte)
    % thin-plate spline, phi(r) = r^2 log r, linear polynomial tail, no smoothing
    ntr = size(Xtr, 1);
    K   = rbfKernel(Xtr, Xtr);
    P   = [ones(ntr,1), Xtr];
    A   = [K, P; P', zeros(3)];
    sol = A \ [ytr; zeros(3,1)];
    w = sol(1:ntr);
    c = sol(ntr+1:end);
    yhat = rbfKernel(Xte, Xtr)*w + [ones(size(Xte,1),1), Xte]*c;
end

function K = rbfKernel(A, B)
    dx = A(:,1) - B(:,1)';
    dy = A(:,2) - B(:,2)';
    R  = sqrt(dx.^2 + dy.^2);
    K  = zeros(size(R));
    m  = R > 0;
    K(m) = R(m).^2 .* log(R(m));
end

function yhat = predictModel(name, D, Pa, V, tr, te)
    dcm = D/10;                           % gap in cm for Paschen
    switch name
        case 'Ideal Paschen (peak)'
            yhat = paschenKV(dcm(te), Pa(te));
        case 'log-quadratic'
            X = [ones(size(D)), log(Pa), log(D), log(D).^2];
            c = pinv(X(tr,:)) * log(V(tr));
            yhat = exp(X(te,:)*c);
        case 'log-quad + interaction'
            X = [ones(size(D)), log(Pa), log(D), log(D).^2, log(Pa).*log(D)];
            c = pinv(X(tr,:)) * log(V(tr));
            yhat = exp(X(te,:)*c);
        case 'full quadratic'
            X = [ones(size(D)), D, Pa, D.^2, Pa.^2, D.*Pa];
            c = pinv(X(tr,:)) * V(tr);
            yhat = X(te,:)*c;
        case 'power law'
            X = [ones(size(D)), log(D), log(Pa)];
            c = pinv(X(tr,:)) * log(V(tr));
            yhat = exp(X(te,:)*c);
        case 'thin-plate spline'
            Xs = [log(D), log(Pa)];
            yhat = exp(tpsPredict(Xs(tr,:), log(V(tr)), Xs(te,:)));
        case 'Paschen + gap correction'
            % ln V = ln VP + c0 + c1 ln d + c2 (ln d)^2 : linear in (c0, c1, c2)
            % pinv gives the minimum-norm least-squares solution (Section 4.6), which matters
            % for the full quadratic under LOPO, where two pressures make the design rank-deficient
            lp = log(paschenKV(dcm, Pa));
            Z  = [ones(size(D)), log(D), log(D).^2];
            c  = pinv(Z(tr,:)) * (log(V(tr)) - lp(tr));
            yhat = exp(lp(te) + Z(te,:)*c);
        otherwise
            error('Unknown model: %s', name);
    end
end
