function V = N2_eval(m, d, p)
% N2_eval  Evaluate a fitted model at gap d (mm) and absolute pressure p (MPa).
d = d(:); p = p(:);
switch m.type
    case 'poly'
        switch m.form
            case 'lin',   X = [ones(size(d)), d, p];
            case 'quad',  X = [ones(size(d)), d, p, d.^2, p.^2, d.*p];
            case 'power', X = [ones(size(d)), log(d), log(p)];
        end
        if strcmp(m.form, 'power'), V = exp(X*m.c); else, V = X*m.c; end
    case 'logpoly'
        if strcmp(m.form, 'lq')
            X = [ones(size(d)), log(p), log(d), log(d).^2];
        else
            X = [ones(size(d)), log(p), log(d), log(d).^2, log(p).*log(d)];
        end
        V = exp(X*m.c);
    case 'tps'
        Xt = [log(d), log(p)];
        V = exp(rbfK(Xt, m.Xtr)*m.w + [ones(size(Xt,1),1), Xt]*m.cp);
    case 'paschen_gap'
        lp = log(paschenV(d/10, p, 12, 342, 0.01));
        Z = [ones(size(d)), log(d), log(d).^2];
        V = exp(lp + Z*m.c);
    case 'paschen'
        if isfield(m, 'A')
            V = paschenV(d/10, p, m.A, m.B, m.g);
        end
end
end
