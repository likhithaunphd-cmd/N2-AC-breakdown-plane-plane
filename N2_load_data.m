function [D, Pg, Pa, V, S, Gauge] = N2_load_data(here)
% N2_load_data  Read the 43 condition means and their ten shots.
%   here : folder holding data/ (default: folder of this file)
%   Pg   : gauge pressure, MPa      Pa : absolute pressure, MPa (= Pg + 0.1)
%   D    : gap, mm                  V  : reported average, kV (peak)
%   S    : 43 x 10 shots, kV (peak)
if nargin < 1 || isempty(here)
    here = fileparts(mfilename('fullpath'));
end
CSV = 'N2_43condition_readings.csv';
cands = {fullfile(here, 'data', CSV), fullfile(here, CSV), ...
         fullfile(pwd, 'data', CSV), fullfile(pwd, CSV)};
f = '';
for c = 1:numel(cands)
    if exist(cands{c}, 'file') == 2, f = cands{c}; break; end
end
assert(~isempty(f), 'Cannot find %s next to the scripts or in data/.', CSV);
fid = fopen(f, 'r');
rows = {};
while true
    L = fgetl(fid);
    if ~ischar(L), break; end
    v = str2double(strsplit(strtrim(L), ','));
    if numel(v) >= 12 && all(~isnan(v(1:12)))
        rows{end+1} = v; %#ok<AGROW>
    end
end
fclose(fid);
M  = vertcat(rows{:});
Pg = round(M(:,1)*100)/100;
keep = ismember(Pg, [0.10 0.20 0.30]);
M  = M(keep,:);
Pg = Pg(keep);
D  = M(:,2);
S  = M(:,3:12);
V  = M(:,16);
Pa = Pg + 0.1;
Gauge = Pg;
assert(numel(V) == 43, 'Expected 43 conditions, found %d', numel(V));
end
