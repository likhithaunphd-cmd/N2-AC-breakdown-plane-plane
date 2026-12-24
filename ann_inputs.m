function [x1, x2, t] = ann_inputs(D, Pa, V)
% ann_inputs  Scale the network inputs and target (Section 3.5).
%   x1 = scaled gap d in [-1, 1] over 1-15 mm (fixed bounds, not estimated from data)
%   x2 = scaled absolute pressure in [-1, 1] over 0.2-0.4 MPa (fixed bounds)
%   t  = V/100, the target in units of 100 kV
x1 = 2*(D(:) - 1)/14 - 1;
x2 = 2*(Pa(:) - 0.2)/0.2 - 1;
t  = V(:)/100;
end
