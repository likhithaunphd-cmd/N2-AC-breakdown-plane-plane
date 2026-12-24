function [sharePos, minSlope] = ann_audit(th, H)
% ann_audit  Monotonicity audit on the 141 x 101 grid (gap 1-15 mm, gauge 0.10-0.30 MPa).
%   sharePos : percent of grid nodes with dV/dpabs < 0 (kV/MPa)
%   minSlope : smallest dV/dpabs over the grid (kV/MPa)
gd = linspace(1, 15, 141);
gp = linspace(0.10, 0.30, 101);
[GD, GP] = meshgrid(gd, gp);
d  = GD(:);
pa = GP(:) + 0.1;
hd = 1e-5; hp = 1e-6;
Vdp = (ann_predict(th,H,d,pa+hp) - ann_predict(th,H,d,pa-hp))/(2*hp);
sharePos = 100*mean(Vdp < 0);
minSlope = min(Vdp);
end
