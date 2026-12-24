function N2_gpr_svr_matlab()
% N2_gpr_svr_matlab  GPR and SVR in MATLAB (Statistics and Machine Learning Toolbox).
%   1. Leave-one-condition-out (LOCO) predictions for GPR and SVR.
%   2. Monotonicity audit of both models, fitted on all 43 conditions (141 x 101 grid).
%   Settings follow Section 3.4: inputs ln d and ln pabs, standardized on the training set.
%     GPR : anisotropic squared-exponential kernel + noise (fitrgp), target standardized.
%     SVR : RBF kernel (fitrsvm); C, gamma, epsilon chosen by 5-fold inner CV on the
%           training set (MSE in log space); gamma -> KernelScale = sqrt(1/(2*gamma)).
%   Outputs (in outputs/):
%     ml_loco_predictions_matlab.csv  gap_mm,gauge_MPa,measured_kV,GPR,SVR  (kV)
%     gpr_svr_audit_matlab.csv        model,share_dVdp_negative_pct,min_dVdp_kV_per_MPa
%   NOTE: not yet run in MATLAB by the authors; see the README for the checks to make.
here = fileparts(mfilename('fullpath'));
OUT = fullfile(here,'outputs'); if ~exist(OUT,'dir'), mkdir(OUT); end
[D, Pg, V] = read_data(fullfile(here,'data','N2_43condition_readings.csv'));
Pa = Pg + 0.1;
X = [log(D), log(Pa)];
y = log(V);
n = numel(V);
pg = zeros(n,1); ps = zeros(n,1);
for i = 1:n
    tr = true(n,1); tr(i) = false;
    fh = fit_models(X(tr,:), y(tr));
    pg(i) = fh.gpr(X(i,:));
    ps(i) = fh.svr(X(i,:));
    fprintf('LOCO %d/%d\n', i, n);
end
fprintf('LOCO MAPE: GPR %.3f%%  SVR %.3f%%\n', mean(100*abs(pg-V)./V), mean(100*abs(ps-V)./V));
fid = fopen(fullfile(OUT,'ml_loco_predictions_matlab.csv'),'w');
fprintf(fid,'gap_mm,gauge_MPa,measured_kV,GPR,SVR\n');
for i = 1:n, fprintf(fid,'%g,%.2f,%.4f,%.6f,%.6f\n', D(i), Pg(i), V(i), pg(i), ps(i)); end
fclose(fid);
% ---- LOGO and LOPO predictions (for the Table 5 columns)
pgg = zeros(n,1); psg = zeros(n,1);
for gv = unique(D)'
    te = (D == gv); tr = ~te;
    fh = fit_models(X(tr,:), y(tr));
    pgg(te) = fh.gpr(X(te,:)); psg(te) = fh.svr(X(te,:));
end
pgp = zeros(n,1); psp = zeros(n,1);
for pv = [0.10 0.20 0.30]
    te = abs(Pg - pv) < 1e-9; tr = ~te;
    fh = fit_models(X(tr,:), y(tr));
    pgp(te) = fh.gpr(X(te,:)); psp(te) = fh.svr(X(te,:));
end
fid = fopen(fullfile(OUT,'ml_logo_lopo_matlab.csv'),'w');
fprintf(fid,'protocol,model,MAPE_pct\n');
fprintf(fid,'LOGO,GPR,%.4f\nLOGO,SVR,%.4f\nLOPO,GPR,%.4f\nLOPO,SVR,%.4f\n', ...
        mean(100*abs(pgg-V)./V), mean(100*abs(psg-V)./V), mean(100*abs(pgp-V)./V), mean(100*abs(psp-V)./V));
fclose(fid);
fprintf('LOGO MAPE: GPR %.3f%%  SVR %.3f%%;  LOPO MAPE: GPR %.3f%%  SVR %.3f%%\n', ...
        mean(100*abs(pgg-V)./V), mean(100*abs(psg-V)./V), mean(100*abs(pgp-V)./V), mean(100*abs(psp-V)./V));

% ---- monotonicity audit, fitted on all 43 conditions
fh = fit_models(X, y);
gd = linspace(1,15,141); gp = linspace(0.10,0.30,101);
[GD, GP] = meshgrid(gd, gp);
d = GD(:); pa = GP(:) + 0.1; h = 1e-6;
Xp = [log(d), log(pa+h)]; Xm = [log(d), log(pa-h)];
gridG = fh.gpr([log(GD(:)), log(GP(:)+0.1)]);
gridS = fh.svr([log(GD(:)), log(GP(:)+0.1)]);
fg = fopen(fullfile(OUT,'gpr_svr_grid_matlab.csv'),'w');
fprintf(fg,'gap_mm,gauge_MPa,GPR_kV,SVR_kV\n');
for q = 1:numel(gridG), fprintf(fg,'%.4f,%.4f,%.6f,%.6f\n', GD(q), GP(q), gridG(q), gridS(q)); end
fclose(fg);
fid = fopen(fullfile(OUT,'gpr_svr_audit_matlab.csv'),'w');
fprintf(fid,'model,share_dVdp_negative_pct,min_dVdp_kV_per_MPa\n');
for name = {'gpr','svr'}
    f = fh.(name{1});
    dv = (f_grid(f,Xp) - f_grid(f,Xm)) / (2*h);
    fprintf('%s audit: %.2f%% of grid dV/dp<0, min %.2f kV/MPa\n', upper(name{1}), 100*mean(dv<0), min(dv));
    fprintf(fid,'%s,%.2f,%.2f\n', upper(name{1}), 100*mean(dv<0), min(dv));
end
fclose(fid);
fprintf('Written outputs/ml_loco_predictions_matlab.csv, ml_logo_lopo_matlab.csv, gpr_svr_grid_matlab.csv, gpr_svr_audit_matlab.csv\n');
end

function fh = fit_models(Xtr, ytr)
% Fit GPR and SVR on one training set; return handles that predict in kV.
mu = mean(Xtr); sd = std(Xtr);
Z = (Xtr - mu)./sd;
% GPR: target standardized
ym = mean(ytr); ys = std(ytr);
gm = fitrgp(Z, (ytr-ym)/ys, 'KernelFunction','ardsquaredexponential', ...
            'FitMethod','exact', 'PredictMethod','exact', 'Sigma', sqrt(1e-3));
fh.gpr = @(Xte) exp(predict(gm, (Xte-mu)./sd)*ys + ym);
% SVR: grid over C, gamma, epsilon by 5-fold inner CV (MSE in log space)
Cs = [10 100 1000]; gams = [0.05 0.2 0.8]; epss = [0.005 0.02];
rs = rng; rng(1,'twister'); cv = cvpartition(numel(ytr), 'KFold', 5); rng(rs);
best = inf; bp = [NaN NaN NaN];
for C = Cs
    for g = gams
        for e = epss
            err = 0;
            for k = 1:cv.NumTestSets
                tr = training(cv,k); te = test(cv,k);
                m = fitrsvm(Z(tr,:), ytr(tr), 'KernelFunction','rbf', 'KernelScale', sqrt(1/(2*g)), ...
                            'BoxConstraint', C, 'Epsilon', e, 'Standardize', false);
                err = err + sum((predict(m, Z(te,:)) - ytr(te)).^2);
            end
            if err < best, best = err; bp = [C g e]; end
        end
    end
end
ms = fitrsvm(Z, ytr, 'KernelFunction','rbf', 'KernelScale', sqrt(1/(2*bp(2))), ...
             'BoxConstraint', bp(1), 'Epsilon', bp(3), 'Standardize', false);
fh.svr = @(Xte) exp(predict(ms, (Xte-mu)./sd));
fh.svr_params = bp;
end

function f = f_grid(fun, Xg)
% evaluate a prediction handle on a matrix of log-inputs (one row per point)
f = fun(Xg);
f = f(:);
end

function [D, Pg, V] = read_data(fname)
fid = fopen(fname,'r'); rows = {};
while true
    L = fgetl(fid); if ~ischar(L), break; end
    v = str2double(strsplit(strtrim(L), ',', 'CollapseDelimiters', false));
    if numel(v) >= 16 && ~isnan(v(1)) && any(abs(v(1)-[0.10 0.20 0.30]) < 1e-9)
        rows{end+1} = v; %#ok<AGROW>
    end
end
fclose(fid);
M = vertcat(rows{:});
Pg = round(M(:,1)*100)/100; D = M(:,2); V = M(:,16);
end
