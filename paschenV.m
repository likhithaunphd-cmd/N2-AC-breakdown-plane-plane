function kv = paschenV(dcm, pabs, A, B, g)
% Paschen law (Eq. 1): V = B*pd / (ln(A*pd) - ln(ln(1 + 1/g))), result in kV
pd = (pabs*7500.6) .* dcm;
kv = B*pd ./ (log(A*pd) - log(log(1 + 1/g))) / 1000;
end
