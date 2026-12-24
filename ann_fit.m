function [th, H, cost] = ann_fit(x1, x2, t, H, penalty, restarts, s, gd, gp, rngSeed)
% ann_fit  Fit one network with H hidden units; best of 'restarts' random starts by training cost.
%   Initial weights ~ N(0, INIT_SD^2). Restart draws come from the current RNG state.
fun  = @(p) ann_residual(p, H, x1, x2, t, penalty, s, gd, gp);
best = inf; th = [];
for k = 1:restarts
    th0 = s.INIT_SD*randn(4*H+1, 1);
    thk = lm_minimize(fun, th0, s.MAXIT);
    rk  = fun(thk);
    ck  = rk.'*rk;
    if ck < best
        best = ck; th = thk;
    end
end
cost = best;
end
