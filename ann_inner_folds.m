function inner = ann_inner_folds(trainIdx, K)
% ann_inner_folds  Random split of the TRAINING conditions into K inner folds.
%   Conditions are the unit of splitting (not gaps or pressures): conditions that share a gap
%   can fall in different inner folds. The split is drawn from the current RNG state.
p = trainIdx(randperm(numel(trainIdx)));
edges = round(linspace(0, numel(p), K+1));
inner = cell(1, K);
for k = 1:K
    inner{k} = p(edges(k)+1:edges(k+1));
end
end
