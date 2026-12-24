function N2_extra_checks()
% N2_extra_checks
%   (a) Normality of the ten shots in each condition, Lilliefors test (Section 3.2, 4.2).
%   (b) Paschen-similarity pair test (Section 4.3): pairs of conditions with equal
%       absolute pressure x gap (within 3%) at different pressures; ratio of the
%       higher-pressure to the lower-pressure mean voltage.
%   Writes outputs/normality_and_pairs.csv and prints the numbers quoted in the paper.

here = fileparts(mfilename('fullpath'));
M = readmatrix(fullfile(here, 'data', 'N2_43condition_readings.csv'), 'NumHeaderLines', 1);
p_g = M(:,1);            % gauge pressure, MPa
d_mm = M(:,2);           % gap, mm
shots = M(:,3:12);       % ten shots, kV peak
V = M(:,13);             % condition mean, kV
n = size(M,1);
assert(n == 43, 'expected 43 conditions');

% (a) normality
pval = zeros(n,1); rej = 0;
for i = 1:n
    [h, p] = lillietest(shots(i,:));
    pval(i) = p; rej = rej + h;
end
fprintf('Lilliefors: %d of %d conditions rejected at 0.05; smallest p = %.3f\n', rej, n, min(pval));

% (b) Paschen-similarity pairs
pd = (p_g + 0.1) .* d_mm;          % absolute pressure (MPa) x gap (mm), same ratio as Torr.cm
ratio = [];
for i = 1:n
    for j = 1:n
        if p_g(j) > p_g(i) && abs(pd(j) - pd(i)) / pd(i) <= 0.03
            ratio(end+1) = V(j) / V(i); %#ok<AGROW>
        end
    end
end
fprintf('Pairs: %d, mean ratio %.3f, SD %.3f, range %.3f to %.3f\n', numel(ratio), ...
    mean(ratio), std(ratio), min(ratio), max(ratio));

outd = fullfile(here, 'outputs');
if ~exist(outd, 'dir'), mkdir(outd); end
fid = fopen(fullfile(outd, 'normality_and_pairs.csv'), 'w');
fprintf(fid, 'check,value\n');
fprintf(fid, 'lilliefors_rejected_at_0.05,%d\n', rej);
fprintf(fid, 'lilliefors_min_p,%.4f\n', min(pval));
fprintf(fid, 'pairs_n,%d\n', numel(ratio));
fprintf(fid, 'pairs_mean_ratio,%.4f\n', mean(ratio));
fprintf(fid, 'pairs_sd,%.4f\n', std(ratio));
fprintf(fid, 'pairs_min,%.4f\n', min(ratio));
fprintf(fid, 'pairs_max,%.4f\n', max(ratio));
fclose(fid);
end
