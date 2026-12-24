function x = N2_bfit_paschen(d, p, v)
% N2_bfit_paschen  Three-parameter Paschen fit (A, B, gamma) with physical bounds
%   A in [4, 25] (cm Torr)^-1, B in [150, 600] V/(cm Torr), gamma in [1e-5, 0.1].
%   Objective: sum of squared relative errors (matches the paper: in-sample MAPE 16.4%,
%   constants at the bounds A = 4, B = 203, gamma = 1e-5; LOCO MAPE 16.76%).
lo = [4 150 1e-5];
hi = [25 600 0.1];
obj = @(z) relobj(z, d, p, v, lo, hi);
opts = optimset('TolX', 1e-10, 'TolFun', 1e-12, 'MaxIter', 40000, 'MaxFunEvals', 40000);
starts = [4 203 1e-5; 6 250 1e-3; 10 400 0.05; 12 342 0.01];
best = inf; x = starts(1,:);
for s = 1:size(starts,1)
    z = fminsearch(obj, log(starts(s,:)), opts);
    f = obj(z);
    if f < best
        best = f;
        x = min(max(exp(z), lo), hi);
    end
end
end

function f = relobj(z, d, p, v, lo, hi)
x = min(max(exp(z), lo), hi);
y = paschenV(d/10, p, x(1), x(2), x(3));
f = sum(((v - y)./v).^2);
if ~isfinite(f), f = 1e12; end
end
