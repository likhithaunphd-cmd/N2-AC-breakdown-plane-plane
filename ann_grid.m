function [gd, gp] = ann_grid(s)
% ann_grid  Penalty grid (29 x 21) over d = 1-15 mm and pabs = 0.2-0.4 MPa, in scaled units.
[GD, GP] = meshgrid(linspace(1, 15, s.GAMMA_GRID_H), linspace(0.2, 0.4, s.GAMMA_GRID_P));
gd = 2*(GD(:) - 1)/14 - 1;
gp = 2*(GP(:) - 0.2)/0.2 - 1;
end
