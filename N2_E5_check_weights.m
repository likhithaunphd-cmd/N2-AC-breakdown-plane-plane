function N2_E5_check_weights
% N2_E5_check_weights
% Checks the exported full-precision weights of the LM-ANN networks (E5):
%   1. Table B1 of the paper against ann_pen_H4_weights.csv (four decimals).
%   2. In-sample MAPE on the 43 condition means (expected 1.878 % penalized, 1.349 % plain).
%   3. Monotonicity audit on the 141 x 101 grid, exact central differences, h = 1e-6
%      (expected 0.169 % / -1.224 kV/MPa penalized; 6.306 % / -40.481 kV/MPa plain).
% Run from the repository root (folders data/ and ann/ must be present).
% Requires only base MATLAB (readmatrix).

dataFile = fullfile('data','N2_43condition_readings.csv');
penFile  = fullfile('ann','ann_pen_H4_weights.csv');
plnFile  = fullfile('ann','ann_plain_H4_weights.csv');

% ---- conditions: column 1 = gauge pressure (MPa), 2 = gap (mm), 13 = mean (kV) ----
D = readmatrix(dataFile, 'NumHeaderLines', 1);
pgauge = D(:,1); gap = D(:,2); meanV = D(:,13);
pabs = pgauge + 0.1;

% ---- 1. Table B1 check (penalized network, paper values) ----
TB1 = [0.2187 -0.5146 -0.0528 -0.4139;
      -0.3013 -0.2181  0.3961 -0.4133;
      -0.1166 -0.1129 -0.0558 -0.2516;
       0.6711 -0.4629  0.6616  0.5487];
TB1_bias = 0.3857;
[wd,wp,bh,wo,bo] = load_weights(penFile);
csvTB1 = [wd wp bh wo];
ok = all(abs(round(csvTB1,4) - TB1) < 1e-9, 'all') && abs(round(bo,4) - TB1_bias) < 1e-9;
fprintf('Table B1 vs CSV (4 decimals): %s\n', pf(ok));

% ---- 2. In-sample MAPE and 3. audit ----
for k = 1:2
    if k == 1, f = penFile; lab = 'penalized H=4'; expMape = 1.878; expShare = 0.169; expMin = -1.224;
    else,      f = plnFile; lab = 'plain H=4';      expMape = 1.349; expShare = 6.306; expMin = -40.481;
    end
    [wd,wp,bh,wo,bo] = load_weights(f);

    Vpred = net(gap, pabs, wd, wp, bh, wo, bo);
    mape = mean(abs(meanV - Vpred) ./ meanV) * 100;

    dgrid = 1:0.1:15;           % 141 points
    pgrid = 0.2:0.002:0.4;      % 101 points (absolute MPa)
    [DD, PP] = meshgrid(dgrid, pgrid);
    h = 1e-6;
    dVdp = (net(DD(:), PP(:)+h, wd, wp, bh, wo, bo) - net(DD(:), PP(:)-h, wd, wp, bh, wo, bo)) / (2*h);
    share = 100 * mean(dVdp < 0);
    minD = min(dVdp);

    fprintf('\n%s\n', lab);
    fprintf('  in-sample MAPE  %.3f %%   (paper %.3f %%)  %s\n', mape, expMape, pf(abs(mape-expMape) < 0.0015));
    fprintf('  audit share     %.3f %%   (paper %.3f %%)  %s\n', share, expShare, pf(abs(share-expShare) < 0.0015));
    fprintf('  audit min dV/dp %.3f kV/MPa (paper %.3f)  %s\n', minD, expMin, pf(abs(minD-expMin) < 0.0015));
end
end

function V = net(d, pabs, wd, wp, bh, wo, bo)
% Output in kV: Vpk = 100*( sum_j wout_j * tanh(wd_j*dhat + wp_j*phat + b_j) + bout )
dhat = 2*(d - 1)/14 - 1;
phat = 2*(pabs - 0.2)/0.2 - 1;
Z = dhat(:) * wd' + phat(:) * wp' + ones(numel(dhat),1) * bh';   % N x H
V = 100 * (tanh(Z) * wo + bo);
end

function [wd,wp,bh,wo,bo] = load_weights(f)
W = readmatrix(f, 'NumHeaderLines', 1);   % rows 1-4 neurons, row 5 output bias
wd = W(1:4,2); wp = W(1:4,3); bh = W(1:4,4); wo = W(1:4,5); bo = W(5,5);
end

function s = pf(ok)
if ok, s = 'PASS'; else, s = 'CHECK'; end
end
