function K = rbfK(A, B)
% thin-plate kernel r^2 log r
dx = A(:,1) - B(:,1)';
dy = A(:,2) - B(:,2)';
R = sqrt(dx.^2 + dy.^2);
K = zeros(size(R));
m = R > 0;
K(m) = R(m).^2 .* log(R(m));
end
