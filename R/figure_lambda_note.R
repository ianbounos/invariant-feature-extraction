# figure_lambda_note.R
#
# Reproduces Figure `fig:lambda` of the short note (Overleaf project
# "Notas Transporte Optimo y Causalidad", file Note version/note_main.tex,
# Section "Evidence", Experiment 1): source and target relative MSE of the
# barycentric feature as a function of lambda, plus the conditional
# correlation |Corr(W, Z | Y)| in the source.
#
# How the numbers reach the paper: the CSV written below is pasted
# verbatim into note_main.tex inside \pgfplotstableread{...}\figlambdadata.
# If this script is changed and rerun, paste the new CSV there again.
#
# Run from the repository root:  Rscript R/figure_lambda_note.R
#
# This experiment is NOT the population experiment of Table 1 (that one
# uses the two-feature toy model; see population_experiment.R). Here:
#
#   * Y, Z, S scalar, all with unit variance.
#   * Corr(Z, Y) = rho_e, with rho_s = 0.8 (source) and rho_t = 0 (target).
#   * S = c_SZ * Z + sqrt(1 - c_SZ^2) * eps_S, with c_SZ = 0.85, so
#     Corr(S, Z) = 0.85 and S acts on X only through Z.
#   * X = B_Y * Y + B_Z * Z + eps_X in R^6, eps_X ~ N(0, sigma_X^2 I_6),
#     with B_Y, B_Z drawn once (seed below) and shared by both environments.
#   * Z is never used by the method: D is built from S.
#
# Everything is computed at the population level, from the exact joint
# covariance of (S, Z, Y, X) in each environment (no Monte Carlo noise).
# The predictor is the population least-squares regression of Y on W
# fitted in the source and evaluated in the target. Relative MSE =
# MSE / Var(Y) = MSE, since Var(Y) = 1 in both environments.
#
# At lambda = 1 the feature is defined as the limit lambda -> 1, i.e. the
# most predictive direction among those with A D = 0 (footnote in the
# paper): a proportional to the projection of C onto the orthogonal
# complement of D (in whitened coordinates).
#
# Output: output/tables/fig_lambda_note.csv (read directly by the .tex).

set.seed(20261210)

d_X     <- 6
rho_s   <- 0.8
rho_t   <- 0.0
c_SZ    <- 0.85
sigma_X <- 1
B_Y <- runif(d_X, -1, 1)
B_Z <- runif(d_X, -1, 1) * 2      # Z weighs more on X than Y does
lambdas <- c(seq(0, 0.8, by = 0.1), 0.85, 0.9, 0.95, 1)

# Joint covariance of (S, Z, Y, X_1..X_6) for a given Corr(Z, Y) = rho
joint_cov <- function(rho) {
  # (S, Z, Y) block
  Szy <- matrix(c(1,           c_SZ,  c_SZ * rho,
                  c_SZ,        1,     rho,
                  c_SZ * rho,  rho,   1), 3, 3, byrow = TRUE)
  # X = L %*% (Z, Y) + noise, with L = [B_Z B_Y]
  L <- cbind(B_Z, B_Y)
  Zy  <- Szy[2:3, 2:3]
  Sxx <- L %*% Zy %*% t(L) + sigma_X^2 * diag(d_X)
  Sx_szy <- L %*% Szy[2:3, ]          # Cov(X, (S, Z, Y)), d_X x 3
  rbind(cbind(Szy, t(Sx_szy)), cbind(Sx_szy, Sxx))
}
iS <- 1; iZ <- 2; iY <- 3; iX <- 4:(3 + d_X)

inv_sqrt <- function(M) { e <- eigen(M, symmetric = TRUE)
  e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors) }

# Barycentric direction (raw-X coefficients) fitted on Sigma
bary_direction <- function(Sigma, lambda) {
  R  <- inv_sqrt(Sigma[iX, iX])
  C  <- R %*% Sigma[iX, iY]
  Dr <- Sigma[iX, iS] - Sigma[iX, iY] * Sigma[iS, iY] / Sigma[iY, iY]  # Cov(X, S_Y)
  vb <- Sigma[iS, iS] - Sigma[iS, iY]^2 / Sigma[iY, iY]               # Var(S_Y)
  D  <- R %*% Dr / sqrt(vb)                                           # Cov(X_tilde, S_tilde)
  if (lambda < 1) {
    H <- (1 - lambda) / Sigma[iY, iY] * C %*% t(C) - lambda * D %*% t(D)
    a <- eigen((H + t(H)) / 2, symmetric = TRUE)$vectors[, 1]
  } else {
    a <- C - D %*% solve(crossprod(D), crossprod(D, C))
    a <- a / sqrt(sum(a^2))
  }
  R %*% a
}

rows <- lapply(lambdas, function(lam) {
  Ss <- joint_cov(rho_s); St <- joint_cov(rho_t)
  m  <- bary_direction(Ss, lam)
  w_var  <- function(S) drop(t(m) %*% S[iX, iX] %*% m)
  wy_cov <- function(S) drop(t(m) %*% S[iX, iY])
  beta   <- wy_cov(Ss) / w_var(Ss)                       # fitted in source
  mse    <- function(S) S[iY, iY] - 2 * beta * wy_cov(S) + beta^2 * w_var(S)
  # Corr(W, Z | Y) in the source
  wz <- drop(t(m) %*% Ss[iX, iZ])
  c_wz <- wz - wy_cov(Ss) * Ss[iZ, iY] / Ss[iY, iY]
  v_w  <- w_var(Ss) - wy_cov(Ss)^2 / Ss[iY, iY]
  v_z  <- Ss[iZ, iZ] - Ss[iZ, iY]^2 / Ss[iY, iY]
  data.frame(lambda = lam, mse_source = mse(Ss), mse_target = mse(St),
             cond_corr = abs(c_wz) / sqrt(v_w * v_z))
})
out <- do.call(rbind, rows)

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
write.csv(round(out, 4), "output/tables/fig_lambda_note.csv", row.names = FALSE, quote = FALSE)
print(round(out, 4))
cat(sprintf("Target/source ratio at lambda = 0: %.2f\n",
            out$mse_target[1] / out$mse_source[1]))
