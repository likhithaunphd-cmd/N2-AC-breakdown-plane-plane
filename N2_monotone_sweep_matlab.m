function N2_monotone_sweep_matlab(seeds)
% N2_monotone_sweep_matlab  Monotone-network benchmark (reviewer 2, comment 3).
%   Penalized LM-ANN with H = 4 and a sweep of the monotonicity-penalty weight mu, plus the plain
%   network (no penalty), each evaluated on the same LOCO, LOGO and LOPO folds and audited on the
%   141 x 101 grid. Shows the accuracy versus monotonicity trade-off.
%   The mu = 2 row is configuration C of Table 6 and must reproduce it for seed 1:
%     LOCO 2.4613, LOGO 2.6283, LOPO 9.5509, audit 0.17% (min -1.22 kV/MPa).
%   Usage:  N2_monotone_sweep_matlab        % seed 1 (about 5-10 minutes)
%           N2_monotone_sweep_matlab(1:3)   % three seeds (longer)
%   Output: outputs/monotone_sweep_matlab.csv
if nargin < 1 || isempty(seeds), seeds = 1; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'ann'));
OUT = fullfile(here,'outputs'); if ~exist(OUT,'dir'), mkdir(OUT); end
[D, Pg, V] = read_data(fullfile(here,'data','N2_43condition_readings.csv'));
Pa = Pg + 0.1; n = numel(V);
s0 = ann_settings();
[gd, gp] = ann_grid(s0);
[x1, x2, t] = ann_inputs(D, Pa, V);
% label, penalty flag, mu, seed-offset index (kk: 4 = plain B, 2 = penalized C, as in N2_ann_budget_match)
cfg = struct('label', {'plain H4 (no penalty)','penalized mu=0.5','penalized mu=2 (main, config C)','penalized mu=8','penalized mu=32'}, ...
             'penalty', {false, true, true, true, true}, ...
             'mu', {0, 0.5, 2, 8, 32}, ...
             'kk', {4, 2, 2, 2, 2});
protos = {'LOCO','LOGO','LOPO'};
fid = fopen(fullfile(OUT,'monotone_sweep_matlab.csv'),'w');
fprintf(fid,'seed,config,mu,protocol,MAPE_pct,audit_share_dVdp_negative_pct,audit_min_dVdp_kV_per_MPa\n');
for sd = seeds
  for c = 1:numel(cfg)
    s = s0; s.MU = cfg(c).mu;
    mapeP = nan(1,3);
    for pr = 1:3
      [folds, ~] = ann_folds(protos{pr}, D, Pg);
      pooledP = []; pooledT = [];
      for f = 1:numel(folds)
        te = folds{f}; trn = true(n,1); trn(te) = false;
        rng(100000*sd + 1000*(pr-1) + 10*f + cfg(c).kk);     % same seed scheme as N2_ann_budget_match
        [th, H, ~] = ann_fit(x1(trn), x2(trn), t(trn), 4, cfg(c).penalty, 3, s, gd, gp, []);
        pooledP = [pooledP; ann_predict(th, H, D(te), Pa(te))]; %#ok<AGROW>
        pooledT = [pooledT; V(te)]; %#ok<AGROW>
      end
      mapeP(pr) = mean(100*abs(pooledP - pooledT)./pooledT);
      fprintf('seed %d  %-34s %-4s MAPE %.4f%%\n', sd, cfg(c).label, protos{pr}, mapeP(pr));
    end
    rng(100000*sd + 3000 + cfg(c).kk);                       % same audit seed as N2_ann_budget_match
    [th, H, ~] = ann_fit(x1, x2, t, 4, cfg(c).penalty, 3, s, gd, gp, []);
    [share, mn] = ann_audit(th, H);
    fprintf('seed %d  %-34s audit: %.2f%% of grid dV/dp<0, min %.2f kV/MPa\n', sd, cfg(c).label, share, mn);
    for pr = 1:3
      if pr == 3, a1 = share; a2 = mn; else, a1 = NaN; a2 = NaN; end
      fprintf(fid,'%d,%s,%g,%s,%.4f,', sd, cfg(c).label, cfg(c).mu, protos{pr}, mapeP(pr));
      if pr == 3, fprintf(fid,'%.4f,%.4f\n', share, mn); else, fprintf(fid,'NA,NA\n'); end
    end
  end
end
fclose(fid);
fprintf('Written outputs/monotone_sweep_matlab.csv\n');
end

function [D, Pg, V] = read_data(fname)
fid = fopen(fname,'r'); rows = {};
while true
    L = fgetl(fid); if ~ischar(L), break; end
    v = str2double(strsplit(strtrim(L), ',', 'CollapseDelimiters', false));
    if numel(v) >= 16 && ~isnan(v(1)) && any(abs(v(1)-[0.10 0.20 0.30]) < 1e-9)
        rows{end+1} = v; %#ok<AGROW>
    end
end
fclose(fid);
M = vertcat(rows{:});
Pg = round(M(:,1)*100)/100; D = M(:,2); V = M(:,16);
end
