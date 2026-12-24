function N2_electrode_sensitivity(h_mm, quick)
% N2_electrode_sensitivity  Boundary sensitivity of the electrode-field calculation (Section 4.8, item 1.8).
%   Axisymmetric Laplace problem, finite differences, cylindrical coordinates (r, z).
%   Geometry (Section 4.8): two 50 mm plane electrodes (radius 25 mm), upper electrode at V = 1,
%   lower electrode and bottom plate at V = 0, a top plate 40 mm above the upper electrode at V = 0,
%   and a chamber wall at r = Rw. Sharp electrode edges (no rounding).
%   Compared cases:
%     wall 'grounded' : chamber wall at V = 0 (as in the paper)
%     wall 'open'     : chamber wall with zero normal field (Neumann); approximates a dielectric wall
%                       that carries no fixed potential
%   For each case the enhancement factor F = E*d/V is reported on the HV electrode surface: at the axis
%   (r = 0), at r = 10, 15, 20 mm, and the maximum over r <= 25 mm (the rim).
%
%   IMPORTANT: the r = 0..20 mm values converge with mesh refinement. The rim maximum does NOT converge,
%   because the field at the sharp electrode edge is singular. At Rw = 75 mm, gap 10 mm it was about
%   2.86 (h = 0.5 mm), 3.94 (h = 0.25 mm) and 5.47 (h = 0.125 mm). Report the rim only as mesh-dependent.
%
%   Usage:  N2_electrode_sensitivity            % h = 0.25 mm, full set (Rw 75 and 150, both walls)
%           N2_electrode_sensitivity(0.125)     % finer mesh, same set (slower)
%           N2_electrode_sensitivity(0.25,true) % quick check (75 mm, grounded, 10 mm gap)
%   Output: outputs/electrode_sensitivity.csv (outputs/ folder beside this script)

if nargin < 1 || isempty(h_mm), h_mm = 0.25; end
if nargin < 2, quick = false; end
here = fileparts(mfilename('fullpath'));
OUT = fullfile(here,'outputs'); if ~exist(OUT,'dir'), mkdir(OUT); end

Rw_list = [75 150];
walls = {'grounded','open'};
gaps = [5 10 15];
if quick, Rw_list = 75; walls = {'grounded'}; gaps = 10; end

fid = fopen(fullfile(OUT,'electrode_sensitivity.csv'),'w');
fprintf(fid,'h_mm,Rw_mm,wall,gap_mm,F_axis,F_r10,F_r15,F_r20,F_max_r25\n');
for Rw = Rw_list
  for w = 1:numel(walls)
    for d = gaps
      [F_axis,F_r10,F_r15,F_r20,F_max] = solve_case(h_mm, Rw, walls{w}, d);
      fprintf(fid,'%g,%g,%s,%g,%.3f,%.3f,%.3f,%.3f,%.3f\n', h_mm, Rw, walls{w}, d, F_axis, F_r10, F_r15, F_r20, F_max);
      fprintf('h %.3g mm  Rw %3d mm  %-8s d %2d mm:  F_axis %.3f  F_r10 %.3f  F_r15 %.3f  F_r20 %.3f  F_max(r<=25) %.3f\n', ...
              h_mm, Rw, walls{w}, d, F_axis, F_r10, F_r15, F_r20, F_max);
    end
  end
end
fclose(fid);
fprintf('Written outputs/electrode_sensitivity.csv\n');
end

function [F_axis,F_r10,F_r15,F_r20,F_max] = solve_case(h, Rw, wall, d)
% Grid: r = (i-1)*h, z = (k-1)*h, i = 1..Nr+1, k = 1..Nz+1 (MATLAB 1-based). All lengths in mm.
Nr = round(Rw/h); Nz = round((d + 40)/h);
kd = round(d/h); ktop = Nz; a = round(25/h);
fixed = false(Nr+1, Nz+1); val = zeros(Nr+1, Nz+1);
fixed(:,1) = true;                                  % bottom plate z = 0, V = 0
fixed(:,ktop+1) = true;                             % top plate z = d + 40, V = 0
fixed(1:a+1, kd+1) = true; val(1:a+1, kd+1) = 1;    % HV electrode, r <= 25 mm at z = d, V = 1
if strcmp(wall,'grounded')
  fixed(Nr+1,:) = true;                             % chamber wall at V = 0
end
idx = zeros(Nr+1, Nz+1); free = find(~fixed); idx(free) = 1:numel(free);
n = numel(free);
I = zeros(5*n,1); J = zeros(5*n,1); S = zeros(5*n,1); b = zeros(n,1); m = 0;
for q = 1:n
  [i, k] = ind2sub(size(fixed), free(q));          % 1-based indices
  row = q; ii = i - 1;                              % ii = radial index (0-based)
  if ii == 0
    % axis (r = 0): 4(V_r1 - V0) + (V_z+ + V_z- - 2 V0) = 0, i.e. 4 V_r1 + V_z+ + V_z- - 6 V0 = 0
    terms = [2 k 4; i k+1 1; i k-1 1]; c = -6;
  elseif ii == Nr
    % outer node of an open wall (zero normal field): ghost node mirrors the node inside it,
    % so both radial neighbours land on one node with weight (1 + 1/(2 Nr)) + (1 - 1/(2 Nr)) = 2
    terms = [i-1 k 2; i k+1 1; i k-1 1]; c = -4;
  else
    cp = 1 + 1/(2*ii); cm = 1 - 1/(2*ii);          % cylindrical radial coefficients
    terms = [i+1 k cp; i-1 k cm; i k+1 1; i k-1 1]; c = -4;
  end
  m = m + 1; I(m) = row; J(m) = row; S(m) = c;
  for t = 1:size(terms,1)
    ti = terms(t,1); tk = terms(t,2); w = terms(t,3);
    if fixed(ti,tk)
      b(row) = b(row) - w*val(ti,tk);
    else
      m = m + 1; I(m) = row; J(m) = idx(ti,tk); S(m) = w;
    end
  end
end
A = sparse(I(1:m), J(1:m), S(1:m), n, n);
x = A \ b;
Vn = val; Vn(free) = x;
% Field on the HV electrode underside (node at z = d - h): E = (1 - V)/h; F = E*d/V, with V/d the uniform-field value.
r = (0:Nr)*h;
Fe = (1 - Vn(1:a+1, kd)) / h * d;                  % r = 0..25 mm
F_axis = Fe(1);
rr = r(1:a+1);
F_r10 = interp1(rr, Fe, 10); F_r15 = interp1(rr, Fe, 15); F_r20 = interp1(rr, Fe, 20);
F_max = max(Fe);                                    % rim value: mesh-dependent, see header
end
