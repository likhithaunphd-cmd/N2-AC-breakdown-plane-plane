function y = ann_forward(th, H, x1, x2)
% ann_forward  Tanh network with H hidden units: y = sum_j w2_j tanh(w1_j1 x1 + w1_j2 x2 + b1_j) + b2.
%   Parameter vector th (4H+1 entries): [w1_11..w1_H1, w1_12..w1_H2, b1_1..b1_H, w2_1..w2_H, b2].
W1 = [th(1:H), th(H+1:2*H)];
b1 = th(2*H+1:3*H);
w2 = th(3*H+1:4*H);
b2 = th(4*H+1);
z  = x1(:)*W1(:,1).' + x2(:)*W1(:,2).' + b1.';
y  = tanh(z)*w2 + b2;
end
