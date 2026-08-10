function [H] = MatrixH(C, D, lambda)
% Computes the matrix H.

H = (1-lambda)*C*C' - lambda*D*D';

end