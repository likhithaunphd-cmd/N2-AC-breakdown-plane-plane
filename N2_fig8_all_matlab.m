function N2_fig8_all_matlab()
% N2_fig8_all_matlab  Figure 8 (all five panels) from MATLAB outputs.
%   Panels: full quadratic (computed here), GPR and SVR (from outputs/gpr_svr_grid_matlab.csv,
%   written by N2_gpr_svr_matlab), plain and penalized LM-ANN (from the weight exports).
%   Inputs : data/N2_43condition_readings.csv, outputs/gpr_svr_grid_matlab.csv,
%            ann/export or the current folder: ann_pen_H4_weights.csv, ann_plain_H*_weights.csv
%   Outputs: figure8_all_panels.png (300 dpi), fig8_all_shares.csv
here = fileparts(mfilename('fullpath')); addpath(here);
root = fileparts(here);
% ---- data
[D, Pg, V] = read_data(fullfile(root,'data','N2_43condition_readings.csv'));
Pa = Pg + 0.1;
% ---- grid (141 gap values x 101 pressure values)
gd = linspace(1,15,141); gp = linspace(0.10,0.30,101);
[GD, GP] = meshgrid(gd, gp);
d = GD(:); pa = GP(:) + 0.1; dp = gp(2)-gp(1); dgap = gd(2)-gd(1);
% ---- full quadratic
Xq = [ones(numel(V),1), D, Pa, D.^2, Pa.^2, D.*Pa];
cq = pinv(Xq) * V;
Vq = [ones(numel(d),1), d, pa, d.^2, pa.^2, d.*pa] * cq;
% ---- GPR and SVR grids (kV) from the MATLAB run
G = read_grid(fullfile(root,'outputs','gpr_svr_grid_matlab.csv'));
% ---- ANN exports
pen = fullfile(root,'outputs','ann_pen_H4_weights.csv');
if exist(pen,'file') ~= 2, pen = fullfile(root,'ann','ann_pen_H4_weights.csv'); end
plainFiles = dir(fullfile(fileparts(pen), 'ann_plain_H*_weights.csv'));
assert(~isempty(plainFiles), 'plain-network weight file not found next to %s', pen);
plainf = fullfile(fileparts(pen), plainFiles(1).name);
Htok = regexp(plainFiles(1).name,'H(\d+)','tokens'); Hp = Htok{1}{1};
Vp = ann_eval_from_csv(pen, d, pa);
Vl = ann_eval_from_csv(plainf, d, pa);
% ---- panels: values on the grid (rows = pressure, cols = gap)
names = {'Full quadratic','GPR','SVR',sprintf('LM-ANN plain (H = %s)',Hp),'LM-ANN penalized (H = 4)'};
vals  = {Vq, G.GPR, G.SVR, Vl, Vp};
fid = fopen('fig8_all_shares.csv','w'); fprintf(fid,'panel,share_dVdp_negative_pct,min_dVdp_kV_per_MPa\n');
figure('visible','off');
for k = 1:5
    Z = reshape(vals{k}(:), numel(gp), numel(gd));
    % derivative in pressure, central differences on the grid (step dp)
    [~, dZ] = gradient(Z, dgap, dp);      % second output = derivative along pressure (rows)
    share = 100*mean(dZ(:) < 0); mn = min(dZ(:));
    fprintf('%-26s %6.2f%% dV/dp<0, min %8.2f kV/MPa\n', names{k}, share, mn);
    fprintf(fid,'%s,%.2f,%.2f\n', names{k}, share, mn);
    subplot(2,3,k);
    imagesc(gd, gp, Z); set(gca,'YDir','normal'); colorbar; hold on;
    contour(gd, gp, dZ, [0 0], 'k', 'LineWidth', 1.4);
    xlabel('gap d (mm)'); ylabel('gauge pressure (MPa)');
    title(sprintf('%s\n%.2f%% of grid dV/dp<0', names{k}, share));
end
fclose(fid);
print('-dpng','-r300','figure8_all_panels.png');
fprintf('Written figure8_all_panels.png and fig8_all_shares.csv\n');
end

function G = read_grid(f)
fid = fopen(f,'r'); fgetl(fid); rows = [];
while true
    L = fgetl(fid); if ~ischar(L), break; end
    rows(end+1,:) = str2double(strsplit(strtrim(L), ',')); %#ok<AGROW>
end
fclose(fid);
G.GPR = rows(:,3); G.SVR = rows(:,4);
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
