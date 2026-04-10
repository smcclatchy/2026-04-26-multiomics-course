#!/usr/bin/env Rscript
# Script to install all R packages required for the LIF Multi-Omics Workshop.
#
# IMPORTANT: curl and httr2 Compatibility
# =========================================
# The gtexr package depends on httr2 (≥1.0.0) for HTTP requests.
# On Windows, previous versions had compatibility issues with older curl builds.
# This script installs httr2 from CRAN binaries, which ensures compatible
# versions are used together. If you encounter curl errors during API calls,
# ensure httr2 is reinstalled: install.packages("httr2", type = "binary")
# See tests/test_gtex_pagination.R for validation of this dependency.

#' Install a Package if Not Already Installed
#'
#' Safely installs an R package from a specified repository, checking first
#' if the package is already available in the environment. This avoids
#' unnecessary re-installation and speeds up script execution.
#'
#' @param pkg Character string. Name of the package to install.
#' @param repo Character string. URL of the repository to install from.
#'   Defaults to CRAN cloud repository.
#'
#' @return Invisibly installs package if needed; no return value.
#'
#' @details
#' This is a helper function that wraps [install.packages()] with a prior
#' check using [requireNamespace()] for efficiency. Messages are suppressed
#' during the check, allowing for clean output.
#'
#' @examples
#' \dontrun{
#'   try_install("dplyr")
#'   try_install("httr2", repo = "https://cloud.r-project.org")
#' }
#'
try_install <- function(pkg, repo = "https://cloud.r-project.org") {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = repo)
  }
}

# Preferred repos: r-universe (ropensci) then CRAN
repos <- c("https://ropensci.r-universe.dev", "https://cloud.r-project.org")

# Ensure remotes available to install GitHub packages if needed
try_install("remotes", repo = repos[2])

# Install gtexr required dependencies (Imports)
message("Installing gtexr dependencies...")
try_install("cli")
try_install("dplyr")
try_install("httr2")
try_install("purrr")
try_install("rlang")
try_install("tibble")
try_install("tidyr")
try_install("httptest2")

# Install suggested packages
message("Installing suggested packages...")
try_install("curl")
try_install("httptest2")
try_install("knitr")
try_install("rmarkdown")

# Install gtexr
message("Installing gtexr...")
if (!requireNamespace("gtexr", quietly = TRUE)) {
  # Try CRAN/r-universe first
  try_install("gtexr", repo = repos[1])

  # If still not installed, try GitHub
  if (!requireNamespace("gtexr", quietly = TRUE)) {
    message("r-universe/CRAN install did not succeed; attempting GitHub install...")
    remotes::install_github("ropensci/gtexr", upgrade = "never")
  }
}

# Install workshop analysis packages
message("Installing workshop analysis packages...")
try_install("readr")
try_install("stringr")
try_install("ggplot2")
try_install("pheatmap")
try_install("RColorBrewer")
try_install("matrixStats")
try_install("msigdbr")

# Install Bioconductor packages
message("Installing Bioconductor packages...")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("fgsea", quietly = TRUE)) BiocManager::install("fgsea")

# Install local gtexworkshopr helper package
message("Installing gtexworkshopr...")
try_install("devtools")
if (!requireNamespace("gtexworkshopr", quietly = TRUE)) {
  devtools::install("utilities/gtexworkshopr")
}

si <- capture.output(sessionInfo())
dir.create("utilities/logs", recursive = TRUE, showWarnings = FALSE)
writeLines(si, con = "utilities/logs/package_install_session_info.txt")
message("Installation complete. Session info written to utilities/logs/package_install_session_info.txt")
