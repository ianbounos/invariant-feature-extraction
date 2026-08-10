#' Repeats the analysis at the monthly instead of seasonal resolution:
#' 12 x 11 = 132 ordered pairs. Each source month is fit ONCE (~3,500
#' observations), then evaluated (cheaply) on each of the other 11 months.

source("R/pm25/01_load_data.R")
source("R/pm25/02_methods.R")

run_month_analysis <- function(path = "data/pm25.csv") {
  dat <- load_pm25(path)
  months <- sprintf("%02d", 1:12)
  rows <- list()

  for (m in months) {
    tr <- dat$month == m
    Xtr <- dat$X[tr, , drop = FALSE]; ytr <- dat$Y[tr]; Str <- dat$S[tr]

    u <- T_gaussian(Str, ytr)
    st <- make_stats(Xtr, ytr, u)
    a_ols  <- fit_ols(st)
    a_bary <- fit_barycentric(st)
    a_anch <- fit_anchor(std_X(st, Xtr), (ytr - st$my) / st$sy, Str)
    ols_s_fit <- fit_ols_with_S(Xtr, Str, ytr)

    for (t in setdiff(months, m)) {
      te <- dat$month == t
      Xte <- dat$X[te, , drop = FALSE]; yte <- dat$Y[te]; Ste <- dat$S[te]

      rows[[length(rows) + 1]] <- data.frame(
        Source = m, Target = t,
        OLS    = rel_mse(a_ols, st, Xte, yte),
        OLS_S  = rel_mse_ols_with_S(ols_s_fit, Xte, Ste, yte),
        Anchor = rel_mse(a_anch, st, Xte, yte),
        Barycentric = rel_mse(a_bary, st, Xte, yte)
      )
    }
    cat("month", m, "done\n")
  }
  do.call(rbind, rows)
}

if (sys.nframe() == 0) {
  tab <- run_month_analysis()
  cat("\nrows:", nrow(tab), "(expected: 12*11=132)\n")
  write.csv(tab, "output/tables/month_analysis.csv", row.names = FALSE)

  winner <- apply(tab[, c("OLS", "OLS_S", "Anchor", "Barycentric")], 1,
                  function(r) c("OLS", "OLS+S", "Anchor", "Barycentric")[which.min(r)])
  cat("\ncell win counts (should be Barycentric=81, OLS+S=27, OLS=16, Anchor=8):\n")
  print(table(winner))
}
