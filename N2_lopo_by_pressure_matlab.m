function N2_lopo_by_pressure_matlab()
% N2_lopo_by_pressure_matlab  Table 8 rows for GPR and SVR: leave-one-pressure-out MAPE by held-out pressure.
%   For each gauge pressure (0.10, 0.20, 0.30 MPa) the model is trained on the other two pressures
%   (all their gaps) and tested on the held-out pressure. Settings are identical to N2_gpr_svr_matlab.m
%   (Section 3.4): inputs ln d and ln pabs, standardized on the training set; GPR with fitrgp;
%   SVR with fitrsvm and inner 5-fold CV over C, gamma, epsilon.
%   Needs: Statistics and Machine Learning Toolbox.
%   Folder layout: data/N2_43condition_readings.csv beside this file; output goes to outputs/.
%   Output: outputs/lopo_by_pressure_matlab.csv  (model, held_out_gauge_MPa, MAPE_pct, n_test)
here = fileparts(mfilename('fullpath'));
OUT = fullfile(here,'outputs'); if ~exist(OUT,'dir'), mkdir(OUT); end
[D, Pg, V] = read_data(fullfile(here,'data','N2_43condition_readings.csv'));
Pa = Pg + 0.1;
X = [log(D), log(Pa)];
y = log(V);
pressures = [0.10 0.20 0.30];
fid = fopen(fullfile(OUT,'lopo_by_pressure_matlab.csv'),'w');
fprintf(fid,'model,held_out_gauge_MPa,MAPE_pct,n_test\n');
allg = nan(numel(V),1); alls = nan(numel(V),1);
for pv = pressures
    te = abs(Pg - pv) < 1e-9; tr = ~te;
    fh = fit_models(X(tr,:), y(tr));
    pg = fh.gpr(X(te,:)); ps = fh.svr(X(te,:));
    allg(te) = pg; alls(te) = ps;
    mg = mean(100*abs(pg - V(te))./V(te)); msv = mean(100*abs(ps - V(te))./V(te));
    fprintf('held out %.2f MPa (n = %d):  GPR %.2f%%   SVR %.2f%%\n', pv, sum(te), mg, msv);
    fprintf(fid,'GPR,%.2f,%.4f,%d\n', pv, mg, sum(te));
    fprintf(fid,'SVR,%.2f,%.4f,%d\n', pv, msv, sum(te));
end
fprintf(fid,'GPR,pooled,%.4f,%d\nSVR,pooled,%.4f,%d\n', ...
        mean(100*abs(allg-V)./V), numel(V), mean(100*abs(alls-V)./V), numel(V));
fclose(fid);
fprintf('Pooled LOPO: GPR %.2f%%  SVR %.2f%%  (should match 10.52 and 13.40 in Table 5)\n', ...
        mean(100*abs(allg-V)./V), mean(100*abs(alls-V)./V));
fprintf('Written outputs/lopo_by_pressure_matlab.csv\n');
end

function fh = fit_models(Xtr, ytr)
mu = mean(Xtr); sd = std(Xtr);
Z = (Xtr - mu)./sd;
ym = mean(ytr); ys = std(ytr);
gm = fitrgp(Z, (ytr-ym)/ys, 'KernelFunction','ardsquaredexponential', ...
            'FitMethod','exact', 'PredictMethod','exact', 'Sigma', sqrt(1e-3));
fh.gpr = @(Xte) exp(predict(gm, (Xte-mu)./sd)*ys + ym);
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
