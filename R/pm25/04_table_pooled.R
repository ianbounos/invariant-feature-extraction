#' Reproduces the paper's "tab:pm25.pooled" table (4 rows, targets
#' pooled). OLS, OLS+S and Anchor are averaged over 200 bootstrap
#' resamples of the pooled test set; Barycentric is a point estimate
#' (as reported in the paper).

source("R/pm25/01_load_data.R")
source("R/pm25/02_methods.R")

run_table_pooled <- function(path = "data/pm25.csv", n_boot = 200, seed = 1) {
  dat <- load_pm25(path)
  seasons <- c("DJF", "MAM", "JJA", "SON")
  rows <- list()

  for (s in seasons) {
    tr <- dat$season == s
    Xtr <- dat$X[tr, , drop = FALSE]; ytr <- dat$Y[tr]; Str <- dat$S[tr]

    u <- T_gaussian(Str, ytr)
    st <- make_stats(Xtr, ytr, u)
    a_ols  <- fit_ols(st)
    a_bary <- fit_barycentric(st)
    a_anch <- fit_anchor(std_X(st, Xtr), (ytr - st$my) / st$sy, Str)
    ols_s_fit <- fit_ols_with_S(Xtr, Str, ytr)

    other <- dat$season != s
    Xte_full <- dat$X[other, , drop = FALSE]; yte_full <- dat$Y[other]; Ste_full <- dat$S[other]

    # Barycentric: point estimate, no bootstrap
    bary_point <- rel_mse(a_bary, st, Xte_full, yte_full)

    # OLS, OLS+S, Anchor: bootstrap of the pooled test set
    set.seed(seed)
    n <- length(yte_full)
    boot <- matrix(NA_real_, n_boot, 3, dimnames = list(NULL, c("OLS", "OLS_S", "Anchor")))
    for (b in seq_len(n_boot)) {
      idx <- sample(seq_len(n), n, replace = TRUE)
      Xte <- Xte_full[idx, , drop = FALSE]; yte <- yte_full[idx]; Ste <- Ste_full[idx]
      boot[b, "OLS"]    <- rel_mse(a_ols, st, Xte, yte)
      boot[b, "OLS_S"]  <- rel_mse_ols_with_S(ols_s_fit, Xte, Ste, yte)
      boot[b, "Anchor"] <- rel_mse(a_anch, st, Xte, yte)
    }

    rows[[s]] <- data.frame(
      Source = s,
      OLS    = mean(boot[, "OLS"]),   OLS_ee    = sd(boot[, "OLS"]),
      OLS_S  = mean(boot[, "OLS_S"]), OLS_S_ee  = sd(boot[, "OLS_S"]),
      Anchor = mean(boot[, "Anchor"]), Anchor_ee = sd(boot[, "Anchor"]),
      Barycentric = bary_point, Barycentric_ee = NA  # point estimate, no se
    )
    cat(sprintf("%s: OLS=%.2f  OLS+S=%.2f  Anchor=%.2f  Barycentric=%.2f\n",
               s, rows[[s]]$OLS, rows[[s]]$OLS_S, rows[[s]]$Anchor, rows[[s]]$Barycentric))
  }
  do.call(rbind, rows)
}

if (sys.nframe() == 0) {
  tab <- run_table_pooled()
  write.csv(tab, "output/tables/table_pooled.csv", row.names = FALSE)
  cat("\nsaved to output/tables/table_pooled.csv\n")
  cat("(values published in the paper, Table tab:pm25.pooled:\n")
  cat(" Winter: 13.86 / 9.15 / 10.40 / 5.17\n")
  cat(" Spring: 1.03 / 0.85 / 0.93 / 0.93\n")
  cat(" Summer: 4.62 / 4.14 / 4.22 / 4.84\n")
  cat(" Autumn: 1.07 / 0.86 / 1.11 / 1.31)\n")
}
