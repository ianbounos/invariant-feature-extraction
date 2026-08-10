# install_packages.R
#
# Installs the R packages required to run everything in this repository.
# Run once, from the repository root:
#   Rscript R/install_packages.R

required <- c("ggplot2", "dplyr")
missing <- required[!sapply(required, requireNamespace, quietly = TRUE)]

if (length(missing) > 0) {
  install.packages(missing, repos = "https://cloud.r-project.org")
} else {
  message("All required packages are already installed.")
}
