#' Regularization check (one sentence in the paper's text):
#' "we also fit a ridge-regularized version of OLS on the same data; in
#' every season it differs from unregularized OLS by less than 2%, ruling
#' out regularization as an explanation for any of the results below."
#'
#' This script reproduces exactly that comparison. It does not feed into
#' any table or figure -- it is only the check that supports that sentence.

source("R/pm25/01_load_data.R")
source("R/pm25/02_methods.R")

run_ridge_check <- function(path = "data/pm25.csv") {
  dat <- load_pm25(path)
  seasons <- c("DJF", "MAM", "JJA", "SON")

  cat("=== Regularization check: OLS vs Ridge (within each season) ===\n")
  rows <- list()
  for (s in seasons) {
    tr <- dat$season == s
    Xtr <- dat$X[tr, , drop = FALSE]; ytr <- dat$Y[tr]

    u <- T_gaussian(dat$S[tr], ytr)
    st <- make_stats(Xtr, ytr, u)
    a_ols <- fit_ols(st)

    ridge_fit <- fit_ridge_cv(Xtr, ytr, seed = 1)

    other <- dat$season != s
    Xte <- dat$X[other, , drop = FALSE]; yte <- dat$Y[other]

    mse_ols   <- rel_mse(a_ols, st, Xte, yte)
    mse_ridge <- rel_mse_ridge(ridge_fit, Xte, yte)
    pct_diff  <- 100 * abs(mse_ridge - mse_ols) / mse_ols

    rows[[s]] <- data.frame(season = s, OLS = mse_ols, Ridge = mse_ridge,
                            pct_diff = pct_diff, ridge_alpha = ridge_fit$alpha)
    cat(sprintf("  %s: OLS=%.3f  Ridge=%.3f  diff=%.2f%%  (alpha=%.2f)\n",
               s, mse_ols, mse_ridge, pct_diff, ridge_fit$alpha))
  }
  tab <- do.call(rbind, rows)
  cat(sprintf("\nmaximum percent difference: %.2f%% (the text says '<2%%')\n",
             max(tab$pct_diff)))
  tab
}

if (sys.nframe() == 0) {
  tab <- run_ridge_check()
  write.csv(tab, "output/tables/ridge_check.csv", row.names = FALSE)
}
