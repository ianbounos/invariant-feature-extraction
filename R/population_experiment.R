# population_experiment.R
#
# Reproduces Table 1 and Figures 1-2 of the paper: a population-level
# (exact, covariance-based) comparison of the barycentric method against
# Anchor regression and OLS, under a grid of source/target covariance
# shifts for the toy structural model of Section 2 / Subsection 5.1.
#
# Requires: functions_core.R (barycentric_reduction, anchor_regression,
# ols_error_extended, covariance_matrix, is_positive_definite,
# frobenius_norm), ggplot2, dplyr.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

source("R/functions_core.R")

dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# -----------------------------------------------------------------------
# 1) Build the grid of source/target correlation parameters
# -----------------------------------------------------------------------
rho_vals <- seq(-0.9, 0.9, length.out = 6)
grid_par <- expand.grid(
  rho_zs = rho_vals,
  rho_zy = rho_vals,
  rho_sy = rho_vals,
  sigma_1 = 1,
  sigma_2 = 1
)

lambdas <- seq(0, 0.99, by = 0.1)  # shared grid for lambda (barycentric) and eta (anchor)

results <- data.frame()
counter <- 0

# -----------------------------------------------------------------------
# 2) Loop over all source x target combinations
# -----------------------------------------------------------------------
for (i in seq_len(nrow(grid_par))) {
  for (j in seq_len(nrow(grid_par))) {
    counter <- counter + 1

    theta_train <- as.list(grid_par[i, ])
    theta_test  <- as.list(grid_par[j, ])

    Sigma_train <- covariance_matrix(theta_train)
    Sigma_test  <- covariance_matrix(theta_test)

    if (!is_positive_definite(Sigma_train) || !is_positive_definite(Sigma_test)) next

    # ---- Barycentric method: sweep lambda, keep best test MSE ----
    ecm_test_bar <- rep(NA_real_, length(lambdas))
    for (l in seq_along(lambdas)) {
      res <- tryCatch({
        M <- barycentric_reduction(Sigma_train, d_red = 1, lambda = lambdas[l])$M
        ols_error_extended(Sigma_test, Sigma_train, M)
      }, error = function(e) NULL)
      if (!is.null(res)) ecm_test_bar[l] <- res["ecm_test"]
    }
    valid_bar <- which(!is.na(ecm_test_bar))
    best_lambda_bar   <- if (length(valid_bar)) lambdas[valid_bar[which.min(ecm_test_bar[valid_bar])]] else NA
    best_ecm_test_bar <- if (length(valid_bar)) min(ecm_test_bar[valid_bar]) else NA

    # ---- Anchor regression: sweep eta, keep best test MSE ----
    ecm_test_anc <- rep(NA_real_, length(lambdas))
    for (l in seq_along(lambdas)) {
      res <- tryCatch({
        M <- matrix(anchor_regression(Sigma_train, eta = lambdas[l]), ncol = 1)
        ols_error_extended(Sigma_test, Sigma_train, M)
      }, error = function(e) NULL)
      if (!is.null(res)) ecm_test_anc[l] <- res["ecm_test"]
    }
    valid_anc <- which(!is.na(ecm_test_anc))
    best_eta_anc      <- if (length(valid_anc)) lambdas[valid_anc[which.min(ecm_test_anc[valid_anc])]] else NA
    best_ecm_test_anc <- if (length(valid_anc)) min(ecm_test_anc[valid_anc]) else NA

    frob_dist <- frobenius_norm(Sigma_train, Sigma_test)

    results <- rbind(results, data.frame(
      iteration = counter,
      best_ecm_test_bar = best_ecm_test_bar,
      best_lambda_bar = best_lambda_bar,
      best_ecm_test_anc = best_ecm_test_anc,
      best_eta_anc = best_eta_anc,
      frobenius_distance = frob_dist
    ))
  }
}

# -----------------------------------------------------------------------
# 3) Determine the winning method for each source/target pair
# -----------------------------------------------------------------------
results <- results %>%
  mutate(
    best_method = case_when(
      best_lambda_bar == 0 & best_eta_anc == 0 ~ "OLS",
      best_ecm_test_anc < best_ecm_test_bar    ~ "Anchor",
      best_ecm_test_anc > best_ecm_test_bar    ~ "Barycentric",
      TRUE                                     ~ "Tie"
    ),
    best_ecm = pmin(best_ecm_test_bar, best_ecm_test_anc)
  )

# ---- Table 1: number of wins per method ----
table(results$best_method)

# -----------------------------------------------------------------------
# 4) Figure 1: scatterplot of best test MSE, barycentric vs Anchor
# -----------------------------------------------------------------------
axis_limits <- range(c(results$best_ecm_test_bar, results$best_ecm_test_anc))

fig_scatter <- ggplot(results, aes(x = best_ecm_test_bar, y = best_ecm_test_anc)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
  geom_point(alpha = 0.35, size = 1.3, color = "steelblue4") +
  coord_equal(xlim = axis_limits, ylim = axis_limits) +
  labs(x = "Best test MSE (barycentric method)",
       y = "Best test MSE (Anchor regression)") +
  theme_classic(base_size = 13, base_family = "serif") +
  theme(panel.grid.major = element_line(color = "grey92", linewidth = 0.3))

ggsave("figures/scatter_barycentric_vs_anchor.pdf", fig_scatter, width = 5.5, height = 5.5)

# -----------------------------------------------------------------------
# 5) Figure 2: Frobenius distance between source/target covariances,
#    grouped by winning method
# -----------------------------------------------------------------------
fig_frobenius <- ggplot(results, aes(x = best_method, y = frobenius_distance, fill = best_method)) +
  geom_boxplot(alpha = 0.75, outlier.size = 0.8, width = 0.55) +
  scale_fill_manual(values = c("Anchor" = "#F2A490", "Barycentric" = "#8FBF8F",
                                "OLS" = "#9EC1E0", "Tie" = "grey80")) +
  labs(x = NULL, y = "Frobenius distance (source vs target covariance)") +
  theme_classic(base_size = 13, base_family = "serif") +
  theme(legend.position = "none")

ggsave("figures/boxplot_frobenius_by_method.pdf", fig_frobenius, width = 5.5, height = 5)

save(results, file = "results/population_experiment.RData")
