function [C] = MatrixC(X,Y)
% Computes C, the correlation matrix between X and Y.

m=size(Y,2);

% X and Y have a variable per row and an observation per column.

Yc=Y-mean(Y,2);

Yc=sqrtm(Yc*Yc'/(m-1))\Yc;


C = X*Yc'/m; % This assumes that X is already centered and normalized.
end