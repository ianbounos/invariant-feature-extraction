function [Z_y] = Bar_lin(Z, Y)
% Linear barycenter Z_y = T(Z, Y); residual of linear regression.

Yc=Y-mean(Y,2);

m=size(Y,2);

Z_y = Z - (Z*Yc'/(Yc*Yc'))*Yc;

end