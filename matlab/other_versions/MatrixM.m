function [M] = MatrixM(X,Z_y)
% Computes M, related to the correlation matrix between X and Z_y.

m=size(X,2);

% X and Z have a variable per row and an observation per column.

   D = X*Z_y';
   M = ((D*D')/(X*X'))/m;
   M=(M+M')/2;
end