function [D] = MatrixD(X,Z_y)
% Computes D, the correlation matrix between X and Z_y.

m=size(X,2);

% X and Z have a variable per row and an observation per column.

D = X*Z_y'/m; % This assumes that X and Z_y are already centered and normalized.
end