function th = lm_minimize(fun, th, maxit)
% lm_minimize  Levenberg-Marquardt least squares with a finite-difference Jacobian.
%   Base MATLAB and GNU Octave only (no toolbox). fun(th) returns the residual vector.
lambda = 1e-3;
r = fun(th);
cost = r.'*r;
for it = 1:maxit
    J = zeros(numel(r), numel(th));
    h = 1e-6;
    for k = 1:numel(th)
        tp = th; tp(k) = tp(k) + h;
        J(:,k) = (fun(tp) - r)/h;
    end
    A = J.'*J;
    g = J.'*r;
    improved = false;
    for tries = 1:12
        Ad = A + lambda*diag(diag(A) + 1e-9);
        delta = -(Ad \ g);
        thn = th + delta;
        rn = fun(thn);
        cn = rn.'*rn;
        if cn < cost
            rel = (cost - cn)/max(cost, eps);
            th = thn; r = rn; cost = cn;
            lambda = max(lambda/3, 1e-12);
            improved = true;
            break;
        end
        lambda = lambda*4;
    end
    if ~improved || rel < 1e-12
        break;
    end
end
end
