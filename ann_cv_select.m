function [Hbest, innerMSE, assign] = ann_cv_select(x1, x2, t, V, trainIdx, Hlist, penalty, restartsInner, s, gd, gp)
% ann_cv_select  Inner K-fold cross-validation over H, inside one training set.
%   innerMSE(h) : mean squared inner-validation error in kV^2 for hidden size Hlist(h)
%   Hbest       : Hlist value with the smallest inner error (ties go to the smaller H)
%   assign      : inner fold number of every training index (for the fold-assignment record)
inner = ann_inner_folds(trainIdx, s.INNER_K);
assign = zeros(numel(x1), 1);
for k = 1:numel(inner), assign(inner{k}) = k; end
innerMSE = zeros(numel(Hlist), 1);
for h = 1:numel(Hlist)
    H = Hlist(h);
    se = 0; nn = 0;
    for k = 1:numel(inner)
        te = inner{k};
        trn = setdiff(trainIdx, te);
        [th, ~, ~] = ann_fit(x1(trn), x2(trn), t(trn), H, penalty, restartsInner, s, gd, gp, []);
        pred = 100*ann_forward(th, H, x1(te), x2(te));
        se = se + sum((pred - V(te)).^2);
        nn = nn + numel(te);
    end
    innerMSE(h) = se/nn;
end
[~, ib] = min(innerMSE);
Hbest = Hlist(ib);
end
