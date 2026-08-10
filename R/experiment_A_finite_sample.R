# experiment_A_finite_sample.R
#
# Finite-sample check for the multivariate Gaussian setting of Experiment A
# (Section 5.3 of the paper), with dimensions d_S = d_Z = d_Y = 2, d_X = 6.
#
# NOTE ON SCOPE: this script does NOT reproduce Figure 4 of the paper
# (the conditional-correlation curves lambda -> ||Corr(W_lambda, Z | Y)||_F,
# fig:multirep_lambda). That figure was produced separately by E. Tabak in
# MATLAB (see matlab/ folder / README for details). This script is kept as
# a complementary finite-sample diagnostic with the same dimensions: for
# many random train/test covariance-shift pairs, it selects the smallest
# lambda that yields a non-negligible improvement in test MSE over OLS,
# and relates that choice to the Frobenius distance between the source and
# target covariance matrices.
#
# Requires: ggplot2.

suppressPackageStartupMessages(library(ggplot2))

dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

set.seed(3088)

# -----------------------------------------------------------------------
# 1) Dimensions and fixed signal matrices
# -----------------------------------------------------------------------
d_S <- 2
d_Z <- 2
d_Y <- 2
d_X <- 6
d_total <- d_S + d_Z + d_Y
sample_size <- 5000
n_rep <- 5000

A <- matrix(rnorm(d_X * d_Z, sd = 1), d_X, d_Z)   # X <- Z %*% t(A) + Y %*% t(B) + noise
B <- matrix(rnorm(d_X * d_Y, sd = 0.5), d_X, d_Y)

idx_S <- 1:d_S
idx_Z <- (d_S + 1):(d_S + d_Z)
idx_Y <- (d_S + d_Z + 1):(d_S + d_Z + d_Y)

# -----------------------------------------------------------------------
# 2) Fixed source covariance matrix (correlation matrix of (S, Z, Y))
# -----------------------------------------------------------------------
A0 <- matrix(rnorm(d_total^2), d_total, d_total)
Sigma0 <- crossprod(A0)
D_inv <- diag(1 / sqrt(diag(Sigma0)))
Sigma_train <- D_inv %*% Sigma0 %*% D_inv

# -----------------------------------------------------------------------
# 3) Helpers
# -----------------------------------------------------------------------
rmvn_base <- function(n, Sigma) {
  L <- chol(Sigma)
  Z <- matrix(rnorm(n * ncol(Sigma)), n, ncol(Sigma))
  Z %*% L
}

inv_sqrt <- function(M) {
  M <- as.matrix(M)
  sv <- svd(M)
  sv$u %*% diag(1 / sqrt(sv$d), nrow = length(sv$d)) %*% t(sv$u)
}

simulate_data <- function(n, Sigma) {
  U <- rmvn_base(n, Sigma)
  S <- U[, idx_S, drop = FALSE]
  Z <- U[, idx_Z, drop = FALSE]
  Y <- U[, idx_Y, drop = FALSE]
  epsX <- rmvn_base(n, diag(d_X) * 0.5)
  X <- Z %*% t(A) + Y %*% t(B) + epsX
  list(S = S, Y = Y, X = X)
}

# -----------------------------------------------------------------------
# 4) Main loop: for many random target covariance shifts, find the
#    smallest lambda that gives a non-negligible test-MSE improvement
#    over OLS, and record it together with the Frobenius shift distance.
# -----------------------------------------------------------------------
lambda_selected <- rep(NA_real_, n_rep)
frobenius_sq <- rep(NA_real_, n_rep)
mse_gain <- rep(NA_real_, n_rep)

for (i in seq_len(n_rep)) {
  res <- try({
    # Random target covariance matrix (structural shift)
    A1 <- matrix(rnorm(d_total^2), d_total, d_total)
    Sigma1 <- crossprod(A1)
    D_inv_test <- diag(1 / sqrt(diag(Sigma1)))
    Sigma_test <- D_inv_test %*% Sigma1 %*% D_inv_test

    train <- simulate_data(sample_size, Sigma_train)
    test  <- simulate_data(sample_size, Sigma_test)

    # Whiten Y (train statistics applied to both train and test)
    Y_bar <- colMeans(train$Y)
    Y_whitener <- inv_sqrt(cov(train$Y))
    Y_tr <- scale(train$Y, center = Y_bar, scale = FALSE) %*% t(Y_whitener)
    Y_te <- scale(test$Y,  center = Y_bar, scale = FALSE) %*% t(Y_whitener)

    # Linear barycenter (regression residual) of S given Y, computed on
    # train and applied out-of-sample to test using train-fitted coefficients
    E_SY <- t(train$S) %*% Y_tr / nrow(train$S)
    S_bary_tr <- train$S - Y_tr %*% t(E_SY)
    S_bary_te <- test$S  - Y_te %*% t(E_SY)

    S_bar <- colMeans(S_bary_tr)
    S_whitener <- inv_sqrt(cov(S_bary_tr))
    S_std_tr <- scale(S_bary_tr, center = S_bar, scale = FALSE) %*% t(S_whitener)
    S_std_te <- scale(S_bary_te, center = S_bar, scale = FALSE) %*% t(S_whitener)

    # Whiten X (train statistics)
    X_bar <- colMeans(train$X)
    X_whitener <- inv_sqrt(cov(train$X))
    X_std_tr <- scale(train$X, center = X_bar, scale = FALSE) %*% t(X_whitener)
    X_std_te <- scale(test$X,  center = X_bar, scale = FALSE) %*% t(X_whitener)

    # OLS baseline (first component of Y)
    Y_train_vec <- train$Y[, 1, drop = TRUE]
    Y_test_vec  <- test$Y[, 1, drop = TRUE]
    df_train_X <- data.frame(Y = Y_train_vec, X_std_tr)
    df_test_X  <- data.frame(Y = Y_test_vec,  X_std_te)
    fit_ols <- lm(Y ~ ., df_train_X)
    mse_ols <- mean((Y_test_vec - predict(fit_ols, df_test_X))^2)

    # Sweep lambda: closed-form barycentric reduction (top-k eigenvectors of H)
    lambdas <- seq(0, 0.99, length.out = 25)
    mse_W <- numeric(length(lambdas))
    d_red <- 2
    n_tr <- nrow(X_std_tr)
    C <- t(X_std_tr) %*% Y_tr / n_tr
    D <- t(X_std_tr) %*% S_std_tr / n_tr

    for (j in seq_along(lambdas)) {
      lam <- lambdas[j]
      H <- (1 - lam) * (C %*% t(C)) - lam * (D %*% t(D))
      eig <- eigen(H, symmetric = TRUE)
      M <- eig$vectors[, 1:d_red, drop = FALSE]

      df_tr_W <- data.frame(Y = Y_train_vec, X_std_tr %*% M)
      df_te_W <- data.frame(Y = Y_test_vec,  X_std_te %*% M)
      fit_W <- lm(Y ~ ., df_tr_W)
      mse_W[j] <- mean((Y_test_vec - predict(fit_W, df_te_W))^2)
    }

    # Select smallest lambda giving a >0.05% relative MSE improvement over OLS
    improvement_pct <- (mse_ols - mse_W) / mse_ols
    idx_candidate <- which.max(improvement_pct)
    lambda_star <- if (improvement_pct[idx_candidate] > 0.0005) lambdas[idx_candidate] else 0

    list(
      lambda_star = lambda_star,
      frob = sum((Sigma_train - Sigma_test)^2),
      mse_gain = min(mse_W - mse_ols)
    )
  }, silent = TRUE)

  if (inherits(res, "try-error")) next
  lambda_selected[i] <- res$lambda_star
  frobenius_sq[i] <- res$frob
  mse_gain[i] <- res$mse_gain
}

results_experimentA <- na.omit(data.frame(
  lambda = lambda_selected,
  frobenius_sq = frobenius_sq,
  mse_gain = mse_gain
))

# -----------------------------------------------------------------------
# 5) Supplementary figures (NOT Figure 4 of the paper -- see note above)
# -----------------------------------------------------------------------
fig_hist <- ggplot(results_experimentA, aes(x = lambda)) +
  geom_histogram(bins = 20, fill = "#440154FF", color = "white") +
  theme_minimal() +
  labs(x = expression(lambda), y = "Frequency",
       title = "Selected lambda across random covariance shifts (supplementary)")

ggsave("figures/supplementary_experimentA_lambda_histogram.pdf", fig_hist, width = 6, height = 4)

fig_bin2d <- ggplot(results_experimentA, aes(frobenius_sq, lambda)) +
  geom_bin2d(bins = 15) +
  scale_fill_viridis_c() +
  theme_minimal() +
  labs(x = "Squared Frobenius distance (source vs target covariance)",
       y = expression(lambda),
       title = "Selected lambda vs. covariance shift (supplementary)")

ggsave("figures/supplementary_experimentA_lambda_vs_frobenius.pdf", fig_bin2d, width = 6, height = 5)

save(results_experimentA, file = "results/experimentA.RData")
