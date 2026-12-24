function r = ann_residual(th, H, x1, x2, t, penalty, s, gd, gp)
% ann_residual  Least-squares residual: fit + weight decay (+ monotonicity hinge penalty).
%   The hinge terms are evaluated on the fixed penalty grid (gd, gp), not on the training points.
y = ann_forward(th, H, x1, x2);
r = [y - t(:); sqrt(s.LAM)*th(:)];
if penalty
    W1 = [th(1:H), th(H+1:2*H)];
    b1 = th(2*H+1:3*H);
    w2 = th(3*H+1:4*H);
    zg = gd(:)*W1(:,1).' + gp(:)*W1(:,2).' + b1.';
    sg = 1 - tanh(zg).^2;
    sw = sg .* w2.';                   % derivative of tanh times output weight, per node and unit
    dyd = (sw*W1(:,1)) * (2/14);       % d(yhat)/d(d) on the grid, in scaled units of 100 kV/mm
    dyp = (sw*W1(:,2)) * 10;           % d(yhat)/d(pabs) on the grid
    hinge = [max(0, -dyd); max(0, -dyp)];
    r = [r; sqrt(s.MU)*0.1*hinge];
end
end
