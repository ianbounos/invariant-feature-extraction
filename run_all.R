#!/usr/bin/env Rscript
#' Runs every R pipeline in this repository end to end:
#'   1) the population experiment (Table 1, Figures 1-2)
#'   2) the finite-sample supplementary check (Experiment A)
#'   3) the PM2.5 real-data illustration (Tables and Figures of that
#'      subsection)
#'
#' The MATLAB pipelines (matlab/figures_5_to_8, matlab/figure_4_...) are
#' not run from here -- they require MATLAB and are run separately; see
#' matlab/README.md.
#'
#' IMPORTANT: run this script with the repository root as the working
#' directory. E.g., from a terminal, standing in the repo folder:
#'   Rscript run_all.R
#'
#' Estimated time: ~5-6 minutes total (population experiment: under a
#' minute, closed form; PM2.5 monthly analysis is the heaviest single
#' step, ~3-4 minutes; Experiment A, at its full n_rep=5000, is the
#' slowest part and is SKIPPED by default -- see the note below).

cat("############################################################\n")
cat("# 1) Population experiment -- Table 1, Figures 1-2\n")
cat("############################################################\n")
source("R/functions_core.R")
source("R/population_experiment.R")

cat("\n############################################################\n")
cat("# 2) Experiment A -- finite-sample supplementary check\n")
cat("############################################################\n")
cat("Skipped by default: at its full n_rep = 5000 this script takes on\n")
cat("the order of 15-30 minutes. To run it, either source it directly\n")
cat("(source(\"R/experiment_A_finite_sample.R\")) or edit n_rep at the\n")
cat("top of that file for a quicker smoke test.\n")

cat("\n############################################################\n")
cat("# 3) PM2.5 real-data illustration\n")
cat("############################################################\n")
dir.create("output/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)

source("R/pm25/03_ridge_check.R")
tab_ridge <- run_ridge_check()
write.csv(tab_ridge, "output/tables/ridge_check.csv", row.names = FALSE)

source("R/pm25/04_table_pooled.R")
tab_pooled <- run_table_pooled()
write.csv(tab_pooled, "output/tables/table_pooled.csv", row.names = FALSE)

source("R/pm25/05_table_disaggregated.R")
tab_disagg <- run_table_disaggregated()
write.csv(tab_disagg, "output/tables/table_disaggregated.csv", row.names = FALSE)

source("R/pm25/06_month_analysis.R")
tab_month <- run_month_analysis()
write.csv(tab_month, "output/tables/month_analysis.csv", row.names = FALSE)

source("R/pm25/07_make_figures.R")
make_figures()

cat("\n############################################################\n")
cat("# DONE\n")
cat("############################################################\n")
cat("Population experiment:  figures/, results/population_experiment.RData\n")
cat("PM2.5 illustration:     output/tables/, output/figures/\n")
cat("MATLAB pipelines:       run separately, see matlab/README.md\n")
