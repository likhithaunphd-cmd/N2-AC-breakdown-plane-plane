function yk = ann_eval_from_csv(csvfile, D, Pa)
% ann_eval_from_csv  Predict breakdown voltage (kV, peak) from an exported weights file.
%   Reads the CSV written by N2_ann_export_weights (full precision) and evaluates the network.
%   Usage: yk = ann_eval_from_csv('ann_pen_H4_weights.csv', [5;10], [0.3;0.3])
fid = fopen(csvfile, 'r');
assert(fid > 0, 'cannot open %s', csvfile);
fgetl(fid);                               % header
rows = {};
while true
    L = fgetl(fid);
    if ~ischar(L), break; end
    f = strsplit(strtrim(L), ',', 'CollapseDelimiters', false);
    if strcmp(f{1}, 'bias_out')
        b2 = str2double(f{end});
    else
        rows{end+1} = str2double(f(2:5)); %#ok<AGROW>
    end
end
fclose(fid);
M  = vertcat(rows{:});                    % H x 4: w_d, w_p, b, w_out
H  = size(M, 1);
W1 = M(:, 1:2);  b1 = M(:, 3);  w2 = M(:, 4);
x1 = 2*(D(:) - 1)/14 - 1;
x2 = 2*(Pa(:) - 0.2)/0.2 - 1;
yk = 100*(tanh(x1*W1(:,1).' + x2*W1(:,2).' + b1.')*w2 + b2);
end
