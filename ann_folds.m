function [folds, labels] = ann_folds(protocol, D, Pg)
% ann_folds  Outer test sets. LOCO: one condition; LOGO: one gap; LOPO: one gauge pressure.
%   Returns a cell array of index vectors (held-out conditions) and a label per fold.
n = numel(D);
folds = {}; labels = {};
switch protocol
    case 'LOCO'
        for i = 1:n
            folds{end+1} = i; labels{end+1} = sprintf('%gmm_%.2f', D(i), Pg(i)); %#ok<AGROW>
        end
    case 'LOGO'
        for g = unique(D(:)).'
            folds{end+1} = find(D == g); labels{end+1} = sprintf('gap_%gmm', g); %#ok<AGROW>
        end
    case 'LOPO'
        for p = unique(Pg(:)).'
            folds{end+1} = find(abs(Pg - p) < 1e-9); labels{end+1} = sprintf('gauge_%.2f', p); %#ok<AGROW>
        end
    otherwise
        error('unknown protocol %s', protocol);
end
end
