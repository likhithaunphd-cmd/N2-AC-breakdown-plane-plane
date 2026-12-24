function N2_missing_numbers()
% N2_missing_numbers
%   Computes the manuscript numbers that have no other MATLAB source:
%     (1) gap-offset fit to the ideal Paschen law (Table 4, Section 5.2): gamma = 0.01 and free gamma
%     (2) atmosphere sensitivity, 0.092 MPa against 0.10 MPa (Section 2.3)
%     (3) per-gap mean LOCO error of the interaction model (Section 4.5, Figure 6b)
%     (4) GPR kernel parameters on all 43 conditions (Appendix B)
%   Prints the values and writes outputs/missing_numbers.txt.
%   Run after N2_run_everything (item 3 reads outputs/r2_loco_predictions.csv).

here = fileparts(mfilename('fullpath'));
outd = fullfile(here, 'outputs'); if ~exist(outd, 'dir'), mkdir(outd); end
M = readmatrix(fullfile(here, 'data', 'N2_43condition_readings.csv'), 'NumHeaderLines', 1);
pg = M(:,1); d = M(:,2); V = M(:,13);          % gauge MPa, gap mm, mean kV
lines = {};

vp = @(pa, dcm, g) 342 * (pa*7500.6.*dcm) ./ (log(12*pa*7500.6.*dcm) - log(log(1 + 1/g))) / 1000;
mape = @(v) mean(abs(V - v) ./ V) * 100;

% (1) gap offset: effective gap = d + delta
dl = -1:0.001:3;
m01 = arrayfun(@(x) mape(vp(pg + 0.1, (d + x)/10, 0.01)), dl);
[b1, i1] = min(m01);
out = sprintf('(1) gap offset, gamma = 0.01: delta = %.3f mm, MAPE = %.2f %%', dl(i1), b1);
disp(out); lines{end+1} = out;
f = @(x) fitfun(x, pg, d, V);
x = fminsearch(f, [dl(i1), -2], optimset('TolX', 1e-6, 'TolFun', 1e-6));
out = sprintf('(1) gap offset, gamma free: delta = %.3f mm, gamma = %.2e, MAPE = %.2f %%', x(1), 10^x(2), f(x));
disp(out); lines{end+1} = out;

% (2) atmosphere: 0.092 MPa against 0.10 MPa
for p = [0.1 0.2 0.3]
    k = abs(pg - p) < 1e-9;
    ch = (vp(p + 0.092, d(k)/10, 0.01) ./ vp(p + 0.1, d(k)/10, 0.01) - 1) * 100;
    out = sprintf('(2) Paschen change at %.2f MPa gauge (0.092 vs 0.10 abs): mean %.2f %%', p, mean(ch));
    disp(out); lines{end+1} = out;
end
out = sprintf('(2) ideal Paschen MAPE with 0.092 MPa abs = %.2f %% (0.10: %.2f %%)', ...
    mean(abs(V - vp(pg + 0.092, d/10, 0.01)) ./ V)*100, mape(vp(pg + 0.1, d/10, 0.01)));
disp(out); lines{end+1} = out;
for inter = [false true]
    e1 = lqfit(pg + 0.1, d, V, inter); e2 = lqfit(pg + 0.092, d, V, inter);
    out = sprintf('(2) log-quadratic (interaction %d) in-sample MAPE: 0.10 abs %.2f, 0.092 abs %.2f, change %.3f points', ...
        inter, e1, e2, e2 - e1);
    disp(out); lines{end+1} = out;
end

% (3) per-gap mean LOCO error, interaction model
R = readmatrix(fullfile(outd, 'r2_loco_predictions.csv'), 'NumHeaderLines', 1);
gaps = unique(R(:,1)); mg = zeros(size(gaps));
for g = 1:numel(gaps)
    k = R(:,1) == gaps(g);
    mg(g) = mean((R(k,3) - R(k,8)) ./ R(k,3)) * 100;   % column 8 = log-quad + interaction
end
out = sprintf('(3) interaction model, mean LOCO error per gap: max |.| = %.2f %% at %g mm', max(abs(mg)), gaps(abs(mg) == max(abs(mg))));
disp(out); lines{end+1} = out;

% (4) GPR on all 43 conditions, same inputs and target as N2_gpr_svr_matlab
X = [log(d) log(pg + 0.1)];
y = log(V);
mu = mean(X); sd = std(X); Z = (X - mu) ./ sd;
ym = mean(y); ys = std(y);
gm = fitrgp(Z, (y - ym)/ys, 'KernelFunction', 'ardsquaredexponential', ...
            'FitMethod', 'exact', 'PredictMethod', 'exact', 'Sigma', sqrt(1e-3));
kp = gm.KernelInformation.KernelParameters;
out = sprintf('(4) GPR kernel parameters [len ln d, len ln pabs, signal sd] = [%.3f %.3f %.3f]; noise variance = %.5f', ...
    kp(1), kp(2), kp(3), gm.Sigma^2);
disp(out); lines{end+1} = out;
out = 'Compare with Appendix B: 1.51^2 x RBF (length scales 1.45 and 3.25), noise variance 0.00099.';
disp(out); lines{end+1} = out;

fid = fopen(fullfile(outd, 'missing_numbers.txt'), 'w');
for k = 1:numel(lines), fprintf(fid, '%s\n', lines{k}); end
fclose(fid);
end

function v = fitfun(x, pg, d, V)
% sum of MAPE for gap offset x(1) (mm) and log10 gamma x(2); bounds: gamma in [1e-5, 1e-1]
if x(2) < -5 || x(2) > -1, v = 1e6; return; end
g = 10^x(2);
pd = (pg + 0.1) * 7500.6 .* ((d + x(1)) / 10);
vpv = 342 * pd ./ (log(12*pd) - log(log(1 + 1/g))) / 1000;
v = mean(abs(V - vpv) ./ V) * 100;
end

function e = lqfit(pa, d, V, inter)
% in-sample MAPE of the log-quadratic model (Section 4.5) by ordinary least squares
X = [ones(size(pa)) log(pa) log(d) log(d).^2];
if inter, X = [X log(pa).*log(d)]; end
b = X \ log(V);
e = mean(abs(V - exp(X*b)) ./ V) * 100;
end
