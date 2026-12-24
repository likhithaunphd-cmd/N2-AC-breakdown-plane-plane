function m = N2_fit(name, D, Pa, V, tr)
% N2_fit  Fit one model on the rows where tr is true.
%   name : model name (see N2_model_names)
%   Returns a struct m that N2_eval can evaluate at any (d, pabs).
m.name = name;
dtr = D(tr); ptr = Pa(tr); vtr = V(tr);
switch name
    case 'Linear (d, p)'
        m.type = 'poly'; m.form = 'lin';
        X = [ones(size(dtr)), dtr, ptr];
        m.c = pinv(X) * vtr;
    case 'Full quadratic (d, p)'
        m.type = 'poly'; m.form = 'quad';
        X = [ones(size(dtr)), dtr, ptr, dtr.^2, ptr.^2, dtr.*ptr];
        m.c = pinv(X) * vtr;     % minimum-norm: rank-deficient with two pressures
    case 'Power law'
        m.type = 'poly'; m.form = 'power';
        X = [ones(size(dtr)), log(dtr), log(ptr)];
        m.c = pinv(X) * log(vtr);
    case 'log-quadratic'
        m.type = 'logpoly'; m.form = 'lq';
        X = [ones(size(dtr)), log(ptr), log(dtr), log(dtr).^2];
        m.c = pinv(X) * log(vtr);
    case 'log-quad + interaction'
        m.type = 'logpoly'; m.form = 'lqi';
        X = [ones(size(dtr)), log(ptr), log(dtr), log(dtr).^2, log(ptr).*log(dtr)];
        m.c = pinv(X) * log(vtr);
    case 'thin-plate spline'
        m.type = 'tps';
        m.Xtr = [log(dtr), log(ptr)];
        ntr = size(m.Xtr, 1);
        K = rbfK(m.Xtr, m.Xtr);
        P = [ones(ntr,1), m.Xtr];
        A = [K, P; P', zeros(3)];
        sol = A \ [log(vtr); zeros(3,1)];
        m.w = sol(1:ntr);
        m.cp = sol(ntr+1:end);
    case 'Paschen + gap correction'
        m.type = 'paschen_gap';
        lp = log(paschenV(dtr/10, ptr, 12, 342, 0.01));
        Z = [ones(size(dtr)), log(dtr), log(dtr).^2];
        m.c = pinv(Z) * (log(vtr) - lp);
    case 'Ideal Paschen (peak)'
        m.type = 'paschen'; m.A = 12; m.B = 342; m.g = 0.01;
    case 'Paschen, 3 parameters'
        m.type = 'paschen';
        xb = N2_bfit_paschen(dtr, ptr, vtr);
        m.A = xb(1); m.B = xb(2); m.g = xb(3);
    otherwise
        error('Unknown model: %s', name);
end
end
