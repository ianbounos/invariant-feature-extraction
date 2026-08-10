function [K] = MatrixK(X,Y)
% Computes K, related to the correlation matrix between X and Y.

m=size(Y,2);

% X and Y have a variable per row and an observation per column.

   C = X*Y';
   K = (C*C'/(X*X'))/m;
   K=(K+K')/2;
end