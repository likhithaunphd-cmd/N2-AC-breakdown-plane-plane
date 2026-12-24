function N2_svr_determinism_check()
% N2_svr_determinism_check  Diagnostic: is the SVR fit reproducible?
%   Refits the SVR on the same LOCO training sets twice and prints the selected (C, gamma, epsilon)
%   and the held-out prediction for each. If the two lines for a fold differ, the SVR fit depends on
%   something other than the data and the seed. Also prints the first fold assignments of the inner CV.
here = fileparts(mfilename('fullpath'));
[D, Pg, V] = read_data(fullfile(here,'data','N2_43condition_readings.csv'));
Pa = Pg + 0.1; X = [log(D), log(Pa)]; y = log(V); n = numel(V);
for fold = [1 2 3 43]
  for rep = 1:2
    tr = true(n,1); tr(fold) = false;
    [svr_pred, bp, cvsig] = svr_once(X(tr,:), y(tr), X(fold,:));
    fprintf('LOCO fold %2d rep %d: C=%g gamma=%g eps=%g  predicted %.4f kV (measured %.4f)  cv-partition signature %d\n', ...
            fold, rep, bp(1), bp(2), bp(3), exp(svr_pred), V(fold), cvsig);
  end
end
end

function [yhat, bp, sig] = svr_once(Xtr, ytr, Xte)
mu = mean(Xtr); sd = std(Xtr); Z = (Xtr - mu)./sd; Zte = (Xte - mu)./sd;
s0 = rng; rng(1,'twister');
cv = cvpartition(numel(ytr), 'KFold', 5);
sig = sum((1:numel(ytr))' .* double(test(cv,1)));   % signature of the inner fold assignment
rng(s0);
Cs = [10 100 1000]; gams = [0.05 0.2 0.8]; epss = [0.005 0.02];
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
yhat = predict(ms, Zte);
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
