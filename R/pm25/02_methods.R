#' Methods compared in the "A real-data illustration" subsection.
#'
#' Notation, following the paper:
#'   Y = scalar response, S = scalar contextual variable, X = predictors.
#'   T(S,Y) = S_Y = residual of the linear regression of S on Y (the
#'     paper's Lemma T.Gauss -- the Gaussian case, applied directly).
#'   a* = extractor: leading eigenvector of H=(1-lambda) C C' - lambda D D'
#'     (the paper's "solution" Lemma, Sections "One-dimensional response
#'     and confounder" + "surrogate"), with C=Cov(X,y~), D=Cov(X,S_Y~).
#'
#' lambda=0.9 and gamma=10 are FIXED throughout this work (not selected
#' by cross-validation); see the discussion of this choice in the
#' "Avenues for further development" subsection of the paper.

LAMBDA_FIXED <- 0.9
GAMMA_FIXED  <- 10

#' T(S,Y) in the Gaussian case: residual of the linear regression of S on Y.
T_gaussian <- function(S, Y) {
  as.numeric(lm.fit(cbind(1, Y), S)$residuals)
}

#' Precomputes the statistics needed for the closed-form extractor:
#' C = Cov(X,y~), D = Cov(X,u~), Sx = Cov(X) -- all in standardized
#' variables. u is the already-computed T(S,Y) (T_gaussian(S,Y)).
make_stats <- function(X, y, u) {
  mx <- colMeans(X); sx <- apply(X, 2, sd) + 1e-12
  Xs <- scale(X, center = mx, scale = sx)
  my <- mean(y); sy <- sd(y) + 1e-12
  ys <- (y - my) / sy
  us <- (u - mean(u)) / (sd(u) + 1e-12)

  n <- length(y)
  list(
    mx = mx, sx = sx, my = my, sy = sy,
    C  = as.numeric(t(Xs) %*% ys) / n,
    D  = as.numeric(t(Xs) %*% us) / n,
    Sx = (t(Xs) %*% Xs) / n,
    d  = ncol(X), Xtr = X, ytr = y
  )
}

std_X <- function(st, X) scale(X, center = st$mx, scale = st$sx)

#' Reference OLS (no invariance correction, no S in X).
fit_ols <- function(st) {
  a <- solve(st$Sx + 1e-8 * diag(st$d), st$C)
  a / sqrt(sum(a^2))
}

#' Barycentric extractor: leading eigenvector of
#' H = (1-lambda) C C' - lambda D D'. Closed form, no optimization.
fit_barycentric <- function(st, lambda = LAMBDA_FIXED) {
  H <- (1 - lambda) * outer(st$C, st$C) - lambda * outer(st$D, st$D)
  ei <- eigen(H, symmetric = TRUE)
  ei$vectors[, which.max(ei$values)]
}

#' Anchor Regression (Rothenhausler, Meinshausen, Buhlmann and Peters,
#' 2021). Implemented via the low-rank projection formula (avoids
#' forming the explicit n x n matrix, which is the bottleneck for large n).
fit_anchor <- function(Xs, ys, anchor, gamma = GAMMA_FIXED) {
  A <- cbind(1, anchor)
  AtA_inv <- solve(t(A) %*% A)
  project <- function(Z) A %*% (AtA_inv %*% (t(A) %*% Z))

  Xt <- (Xs - project(Xs)) + sqrt(gamma) * project(Xs)
  yt <- (ys - project(matrix(ys, ncol = 1))) +
        sqrt(gamma) * project(matrix(ys, ncol = 1))
  b <- solve(t(Xt) %*% Xt + 1e-8 * diag(ncol(Xt)), t(Xt) %*% yt)
  b <- as.numeric(b)
  b / sqrt(sum(b^2))
}

#' "Naive" OLS: S is added directly as one more column of X, with no
#' special invariance treatment. This is the "OLS+S" baseline.
fit_ols_with_S <- function(Xtr, S, ytr) {
  Xaug <- cbind(Xtr, S = S)
  mx <- colMeans(Xaug); sx <- apply(Xaug, 2, sd) + 1e-12
  my <- mean(ytr); sy <- sd(ytr) + 1e-12
  Xs <- scale(Xaug, mx, sx); ys <- (ytr - my) / sy
  Sxx <- (t(Xs) %*% Xs) / nrow(Xs)
  Cc <- as.numeric(t(Xs) %*% ys) / nrow(Xs)
  b <- solve(Sxx + 1e-8 * diag(ncol(Xaug)), Cc)
  list(mx = mx, sx = sx, my = my, sy = sy, b = b)
}

predict_ols_with_S <- function(fit, Xte, Ste) {
  Xaug <- cbind(Xte, S = Ste)
  Xs <- scale(Xaug, fit$mx, fit$sx)
  as.numeric(fit$my + fit$sy * (Xs %*% fit$b))
}

#' Ridge with alpha chosen by internal CV (only for the one-sentence
#' regularization check mentioned in the text; it does not enter any
#' table or figure of the paper).
fit_ridge_cv <- function(Xtr, ytr, alphas = 10^seq(-2, 3, length.out = 25),
                         k = 5, seed = 1) {
  set.seed(seed)
  n <- nrow(Xtr); folds <- sample(rep(1:k, length.out = n))
  mse_alpha <- sapply(alphas, function(a) {
    errs <- numeric(k)
    for (f in 1:k) {
      tr <- folds != f; va <- folds == f
      mx <- colMeans(Xtr[tr, , drop = FALSE]); sx <- apply(Xtr[tr, , drop = FALSE], 2, sd) + 1e-12
      my <- mean(ytr[tr]); sy <- sd(ytr[tr]) + 1e-12
      Xs <- scale(Xtr[tr, , drop = FALSE], mx, sx); ys <- (ytr[tr] - my) / sy
      Sx <- (t(Xs) %*% Xs) / sum(tr); Cc <- as.numeric(t(Xs) %*% ys) / sum(tr)
      b <- solve(Sx + a * diag(ncol(Xtr)), Cc)
      Xva <- scale(Xtr[va, , drop = FALSE], mx, sx)
      errs[f] <- mean(((my + sy * (Xva %*% b)) - ytr[va])^2)
    }
    mean(errs)
  })
  alpha_star <- alphas[which.min(mse_alpha)]
  mx <- colMeans(Xtr); sx <- apply(Xtr, 2, sd) + 1e-12
  my <- mean(ytr); sy <- sd(ytr) + 1e-12
  Xs <- scale(Xtr, mx, sx); ys <- (ytr - my) / sy
  Sx <- (t(Xs) %*% Xs) / nrow(Xtr); Cc <- as.numeric(t(Xs) %*% ys) / nrow(Xtr)
  b <- solve(Sx + alpha_star * diag(ncol(Xtr)), Cc)
  list(mx = mx, sx = sx, my = my, sy = sy, b = b, alpha = alpha_star)
}

predict_ridge <- function(fit, Xte) {
  Xs <- scale(Xte, fit$mx, fit$sx)
  as.numeric(fit$my + fit$sy * (Xs %*% fit$b))
}

#' Relative MSE: fits y ~ 1 + W on train (W = a'X), evaluates on test,
#' normalized by the variance of y on the test set.
rel_mse <- function(a, st, Xte, yte) {
  Wtr <- as.numeric(std_X(st, st$Xtr) %*% a)
  Wte <- as.numeric(std_X(st, Xte) %*% a)
  b <- coef(lm.fit(cbind(1, Wtr), st$ytr))
  pred <- b[1] + b[2] * Wte
  mean((pred - yte)^2) / var(yte)
}

rel_mse_ols_with_S <- function(fit, Xte, Ste, yte) {
  pred <- predict_ols_with_S(fit, Xte, Ste)
  mean((pred - yte)^2) / var(yte)
}

rel_mse_ridge <- function(fit, Xte, yte) {
  pred <- predict_ridge(fit, Xte)
  mean((pred - yte)^2) / var(yte)
}
