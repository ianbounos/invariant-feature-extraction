# functions_core.R
#
# Core functions shared by the population-level experiment
# (population_experiment.R) and used to compare the barycentric method
# against Anchor regression (Rothenhausler et al., 2021) at the population
# (covariance) level, as in Section 5.1 of the paper.
#
# All three methods (OLS, barycentric reduction, Anchor regression) are
# implemented directly in terms of a joint covariance matrix, rather than
# from simulated samples, so that results are exact (no Monte Carlo noise).

# -----------------------------------------------------------------------
# covariance_matrix(theta)
#
# Builds the joint covariance matrix of (S, Z, Y, X1, X2) implied by the
# structural model used throughout the paper:
#     X1 = Z + eps1,  eps1 ~ N(0, sigma_1^2)
#     X2 = Y - Z + eps2, eps2 ~ N(0, sigma_2^2)
# with (Z, S, Y) jointly standard Gaussian with correlations
# theta$rho_zs, theta$rho_zy, theta$rho_sy.
#
# theta: named list with rho_zs, rho_zy, rho_sy, sigma_1, sigma_2
#
# NOTE ON VARIABLE ORDERING: internally the matrix is first built in the
# order (Z, S, Y, X1, X2), and then rows/columns 1 and 2 are swapped so
# that the returned matrix is ordered (S, Z, Y, X1, X2). This means that,
# in every downstream function below, row/column index 1 of the returned
# matrix corresponds to S, not Z, even though several variable names below
# (Sigma_ZZ, Sigma_XZ, Sigma_ZY, "zeta") were written as if index 1 were Z.
# This is intentional: throughout the paper, S (the observed contextual
# variable) is used as the surrogate/anchor in place of the unobserved
# confounder Z, so all methods below are correctly using S. The naming is
# kept as in earlier drafts for now but should not be read literally --
# "Sigma_ZZ" below means Var(S), "Sigma_XZ" means Cov(X, S), etc.
covariance_matrix <- function(theta) {
  vals <- c(1, theta$rho_zs, theta$rho_zy, 1, theta$rho_zy - 1,
            theta$rho_zs, 1, theta$rho_sy, theta$rho_zs, theta$rho_sy - theta$rho_zs,
            theta$rho_zy, theta$rho_sy, 1, theta$rho_zy, 1 - theta$rho_zy,
            1, theta$rho_zs, theta$rho_zy, 1 + theta$sigma_1^2, theta$rho_zy - 1,
            theta$rho_zy - 1, theta$rho_sy - theta$rho_zs, 1 - theta$rho_zy,
            theta$rho_zy - 1, 2 * (1 - theta$rho_zy) + theta$sigma_2^2)
  M <- matrix(vals, 5, 5)  # built in order (Z, S, Y, X1, X2)
  M[c(2, 1, 3, 4, 5), c(2, 1, 3, 4, 5)]  # reordered to (S, Z, Y, X1, X2)
}

is_positive_definite <- function(M) {
  ev <- eigen(M, symmetric = TRUE, only.values = TRUE)$values
  all(ev > 0)
}

frobenius_norm <- function(A, B) sqrt(sum((A - B)^2))

# -----------------------------------------------------------------------
# barycentric_reduction(Sigma, d_red, lambda)
#
# Population-level version of the closed-form barycentric feature
# extractor of Section 3-4 of the paper (Lemma "solution"): the optimal
# direction(s) are the top d_red eigenvectors of
#     H = (1 - lambda) * C C' - lambda * D D'
# with C = Cov(X, Y) and D = Cov(X, T(S,Y)), T(S,Y) the linear barycenter
# (regression residual) of S given Y.
#
# Sigma: covariance matrix of (S, Z, Y, X_1, ..., X_k), as returned by
#        covariance_matrix(); k = nrow(Sigma) - 3.
# d_red: dimension of the reduction (number of features to extract).
# lambda: penalization weight in [0, 1).
barycentric_reduction <- function(Sigma, d_red, lambda) {
  k <- nrow(Sigma) - 3
  stopifnot(d_red <= k, lambda >= 0, lambda <= 1, nrow(Sigma) == ncol(Sigma))

  Sigma_XX <- Sigma[4:(k + 3), 4:(k + 3)]
  Sigma_XY <- Sigma[4:(k + 3), 3]
  Sigma_XS <- Sigma[4:(k + 3), 1]   # Cov(X, S); see naming note in covariance_matrix()
  Sigma_YY <- Sigma[3, 3]
  Sigma_SY <- Sigma[1, 3]
  Sigma_SS <- Sigma[1, 1]

  # D = Cov(X, T(S,Y)) is proportional to Cov(X, S) - Cov(X,Y) * Sigma_SY/Sigma_YY
  D <- Sigma_XS - Sigma_XY * Sigma_SY / Sigma_YY
  var_barycenter_S <- Sigma_SS - Sigma_SY^2 / Sigma_YY  # Var(T(S,Y))

  # IMPORTANT: the paper's closed-form H (Section 4) is derived for X already
  # centered and whitened (X_tilde = Sigma_X^{-1/2}(X - E[X])), with the
  # reduction direction constrained to unit norm in that whitened space. We
  # must whiten X here before building H, then map the resulting direction
  # back to raw-X coordinates -- skipping this step silently gives a WRONG
  # (non-optimal) answer, since the raw-X problem is a generalized
  # (not ordinary) eigenvalue problem.
  eigX <- eigen(Sigma_XX, symmetric = TRUE)
  Sigma_XX_inv_sqrt <- eigX$vectors %*% diag(1 / sqrt(eigX$values), nrow = length(eigX$values)) %*% t(eigX$vectors)

  C_tilde <- Sigma_XX_inv_sqrt %*% Sigma_XY
  D_tilde <- Sigma_XX_inv_sqrt %*% D

  H <- (1 - lambda) * (C_tilde %*% t(C_tilde)) - (lambda / var_barycenter_S) * (D_tilde %*% t(D_tilde))
  H <- (H + t(H)) / 2

  eig <- eigen(H, symmetric = TRUE)
  a <- eig$vectors[, seq_len(d_red), drop = FALSE]
  M <- Sigma_XX_inv_sqrt %*% a  # map back to raw-X coefficient space
  list(M = M, eigenvalues = eig$values)
}

# -----------------------------------------------------------------------
# anchor_regression(Sigma, eta)
#
# Population-level Anchor regression (Rothenhausler et al., 2021), using S
# as the anchor variable (see naming note in covariance_matrix()).
# Parametrized by eta in [0, 1), with eta = 1 - 1/gamma, where gamma in
# [1, Inf) is the usual Anchor-regression tuning parameter (gamma = 1 is
# OLS; gamma -> Inf approaches the instrumental-variables solution). This
# reparametrization keeps the tuning grid comparable to the barycentric
# method's lambda in [0, 1).
#
# The objective is quadratic in b and admits a closed-form solution via a
# linear system; here it is solved by direct linear algebra rather than
# generic numerical optimization, for both speed and exactness.
anchor_regression <- function(Sigma, eta) {
  stopifnot(eta >= 0, eta < 1)
  k <- nrow(Sigma) - 3
  stopifnot(k >= 1)

  Sigma_XX <- Sigma[4:(k + 3), 4:(k + 3)]
  Sigma_XY <- Sigma[4:(k + 3), 3]
  Sigma_XS <- Sigma[4:(k + 3), 1]
  Sigma_SS <- Sigma[1, 1]
  Sigma_SY <- Sigma[1, 3]

  stopifnot(Sigma_SS != 0)

  # Closed-form solution of
  #   min_b (1-eta) E[(Y - X'b)^2] + eta * Cov(S, Y - X'b)^2 / Var(S)
  # Differentiating w.r.t. b gives the linear system A b = c, with
  #   A = (1-eta) Sigma_XX + eta/Sigma_SS * Sigma_XS Sigma_XS'
  #   c = (1-eta) Sigma_XY + eta/Sigma_SS * Sigma_SY * Sigma_XS
  A <- (1 - eta) * Sigma_XX + (eta / Sigma_SS) * (Sigma_XS %o% Sigma_XS)
  c_vec <- (1 - eta) * Sigma_XY + (eta / Sigma_SS) * Sigma_SY * Sigma_XS
  as.numeric(solve(A, c_vec))
}

# -----------------------------------------------------------------------
# ols_error_extended(Sigma_test, Sigma_train, M, include_confounder = FALSE)
#
# Trains an OLS predictor of Y on M'X (or on [M'X, S] if
# include_confounder = TRUE) using Sigma_train, and evaluates its mean
# squared error both in-sample (train) and out-of-sample (test), using the
# closed-form population MSE formula Var(Y) - Cov(Y,W)' Var(W)^-1 Cov(Y,W).
#
# M: k x d_red matrix defining the feature W = M'X.
ols_error_extended <- function(Sigma_test, Sigma_train, M, include_confounder = FALSE) {
  k <- nrow(Sigma_train) - 3
  stopifnot(nrow(M) == k, nrow(Sigma_train) == nrow(Sigma_test))
  tol <- 1e-8

  mse_for <- function(Sigma, beta = NULL) {
    Sigma_XX <- Sigma[4:(k + 3), 4:(k + 3)]
    Sigma_XY <- Sigma[4:(k + 3), 3]
    Sigma_YY <- Sigma[3, 3]

    if (!include_confounder) {
      W_var <- t(M) %*% Sigma_XX %*% M
      W_Y_cov <- t(M) %*% Sigma_XY
    } else {
      Sigma_XS <- Sigma[4:(k + 3), 1]
      Sigma_SS <- Sigma[1, 1]
      Sigma_SY <- Sigma[1, 3]
      MX_S_cov <- t(M) %*% Sigma_XS
      d_red <- ncol(M)
      W_var <- rbind(cbind(t(M) %*% Sigma_XX %*% M, MX_S_cov),
                      cbind(t(MX_S_cov), Sigma_SS))
      W_Y_cov <- c(t(M) %*% Sigma_XY, Sigma_SY)
    }
    if (det(W_var) < tol) stop("Var(W) is singular")
    if (is.null(beta)) beta <- solve(W_var, W_Y_cov)
    # MSE of the predictor beta'W under Sigma. Note: the shortcut
    # Sigma_YY - Cov(W,Y)'beta is only valid when beta is the optimal
    # coefficient for this same Sigma (i.e. in source), not in target.
    mse <- Sigma_YY - 2 * t(W_Y_cov) %*% beta + t(beta) %*% W_var %*% beta
    list(mse = as.numeric(mse), beta = beta)
  }

  train <- mse_for(Sigma_train)
  test <- mse_for(Sigma_test, beta = train$beta)
  c(ecm_train = train$mse, ecm_test = test$mse)
}
