#' Reproduces the paper's "tab:pm25" table (12 rows: each source season
#' against each of the other three, unpooled). Point estimates for all
#' 4 methods (no bootstrap, unlike the pooled table).

source("R/pm25/01_load_data.R")
source("R/pm25/02_methods.R")

run_table_disaggregated <- function(path = "data/pm25.csv") {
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

    for (t in setdiff(seasons, s)) {
      te <- dat$season == t
      Xte <- dat$X[te, , drop = FALSE]; yte <- dat$Y[te]; Ste <- dat$S[te]

      rows[[length(rows) + 1]] <- data.frame(
        Source = s, Target = t,
        OLS    = rel_mse(a_ols, st, Xte, yte),
        OLS_S  = rel_mse_ols_with_S(ols_s_fit, Xte, Ste, yte),
        Anchor = rel_mse(a_anch, st, Xte, yte),
        Barycentric = rel_mse(a_bary, st, Xte, yte)
      )
    }
  }
  do.call(rbind, rows)
}

if (sys.nframe() == 0) {
  tab <- run_table_disaggregated()
  season_order <- c("DJF", "MAM", "JJA", "SON")
  tab$Source <- factor(tab$Source, levels = season_order)
  tab$Target <- factor(tab$Target, levels = season_order)
  tab <- tab[order(tab$Source, tab$Target), ]
  print(tab, row.names = FALSE, digits = 3)
  write.csv(tab, "output/tables/table_disaggregated.csv", row.names = FALSE)
  cat("\nsaved to output/tables/table_disaggregated.csv\n")

  winner <- apply(tab[, c("OLS", "OLS_S", "Anchor", "Barycentric")], 1,
                  function(r) c("OLS", "OLS+S", "Anchor", "Barycentric")[which.min(r)])
  cat("\ncell win counts (should be OLS+S=6, Barycentric=5, Anchor=1):\n")
  print(table(winner))
}
