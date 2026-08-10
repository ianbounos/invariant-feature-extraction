function [H] = MatrixH_new(K, M, lambda)
% Computes the matrix H.

   H = (1-lambda)*K - lambda*M;

end