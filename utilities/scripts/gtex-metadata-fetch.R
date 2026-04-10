#!/usr/bin/env Rscript

options(repos = c(CRAN = "https://cloud.r-project.org"))

# Parse optional CLI switches.
args <- commandArgs(trailingOnly = TRUE)
force_refresh <- "--force-refresh" %in% args

suppressPackageStartupMessages({
  library(gtexr)
  library(dplyr)
  library(tibble)
})

# Determine project root from script location.
bootstrap_args <- commandArgs(trailingOnly = FALSE)
bootstrap_file_arg <- grep("^--file=", bootstrap_args, value = TRUE)

if (length(bootstrap_file_arg) > 0) {
  script_path <- sub("^--file=", "", bootstrap_file_arg[[1]])
  script_dir <- dirname(normalizePath(script_path, winslash = "/", mustWork = FALSE))
  project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = FALSE)
} else {
  project_root <- normalizePath(".", winslash = "/", mustWork = FALSE)
}

log_dir <- file.path(project_root, "utilities", "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
metadata_log_path <- file.path(log_dir, "meta-data-fetch-log.txt")
metadata_log_con <- file(metadata_log_path, open = "at")
sink(metadata_log_con, split = TRUE)
sink(metadata_log_con, type = "message")
on.exit({
  while (sink.number(type = "message") > 0) sink(type = "message")
  while (sink.number() > 0) sink()
  close(metadata_log_con)
}, add = TRUE)

run_timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
cat(sprintf("\n===== Metadata Fetch Run: %s =====\n", run_timestamp))
cat(sprintf("Command args: %s\n", paste(args, collapse = " ")))
cat(sprintf("Logging metadata fetch output to: %s\n", metadata_log_path))

# Load shared helpers from package (preferred) or local source fallback.
if (requireNamespace("gtexworkshopr", quietly = TRUE)) {
  read_gtex_preferences <- gtexworkshopr::read_gtex_preferences
  parse_dataset_id <- gtexworkshopr::parse_dataset_id
  fetch_sample_metadata_paginated <- gtexworkshopr::fetch_sample_metadata_paginated
  save_metadata_subsets_and_update_manifest <- gtexworkshopr::save_metadata_subsets_and_update_manifest
  resolve_manifest_path <- gtexworkshopr::resolve_manifest_path
} else {
  helpers_path <- file.path(project_root, "utilities", "gtexworkshopr", "R", "helpers.R")
  if (!file.exists(helpers_path)) {
    stop("Unable to load shared helpers. Install gtexworkshopr or ensure helpers exist at: ", helpers_path)
  }
  source(helpers_path, local = FALSE)
}

# -----------------------------
# Configuration
# -----------------------------

# Default workshop preferences.
default_gtex_preferences <- list(
  dataset_id = "gtex_v10",
  tissues = c(
    "Adipose_Subcutaneous",
    "Adipose_Visceral_Omentum",
    "Liver",
    "Muscle_Skeletal"
  )
)

preferences_path <- file.path(project_root, "usr-inputs", "gtex-workshop-preferences.txt")
gtex_prefs <- read_gtex_preferences(preferences_path, default_gtex_preferences)

dataset_id <- gtex_prefs$dataset_id
tissues <- gtex_prefs$tissues

page_size <- 1000
request_pause_sec <- 0.3

# Output paths.
save_dir <- file.path(project_root, "data", "gtex")
cache_dir <- file.path(save_dir, "meta-data-cache")
manifest_path <- file.path(cache_dir, "gtex-metadata-manifest.csv")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

cat(sprintf("Using GTEx dataset: %s\n", dataset_id))
cat(sprintf("Target tissues: %s\n", paste(tissues, collapse = ", ")))
cat(sprintf("Force refresh: %s\n", ifelse(force_refresh, "TRUE", "FALSE")))

# -----------------------------
# Manifest setup
# -----------------------------

# Parse dataset version token used for manifest matching.
dataset_info <- parse_dataset_id(dataset_id)
manifest_version <- dataset_info$manifest_version
cache_stub <- dataset_info$cache_stub

# Load existing manifest or initialize empty schema.
if (file.exists(manifest_path)) {
  manifest_df <- read.csv(manifest_path, stringsAsFactors = FALSE)
} else {
  manifest_df <- data.frame(
    tissueSiteDetailId = character(0),
    version = character(0),
    n_samples = integer(0),
    path = character(0),
    stringsAsFactors = FALSE
  )
}

if (!"version" %in% names(manifest_df)) {
  manifest_df$version <- NA_character_
}

# Resolve stored paths to absolute paths for existence checks.
manifest_dir <- dirname(manifest_path)
manifest_df$path_resolved <- vapply(
  manifest_df$path,
  FUN.VALUE = character(1),
  FUN = function(p) resolve_manifest_path(p, manifest_dir)
)

# Identify cached tissues for this version.
cached_rows <- manifest_df[
  manifest_df$tissueSiteDetailId %in% tissues &
    manifest_df$version == manifest_version &
    file.exists(manifest_df$path_resolved),
  c("tissueSiteDetailId", "path"),
  drop = FALSE
]

cached_tissues <- unique(cached_rows$tissueSiteDetailId)
missing_tissues <- if (force_refresh) tissues else setdiff(tissues, cached_tissues)

if (length(cached_tissues) > 0) {
  cat(sprintf("Using cached tissues: %s\n", paste(cached_tissues, collapse = ", ")))
}
if (force_refresh) {
  cat("Force refresh enabled: fetching all requested tissues.\n")
} else if (length(missing_tissues) == 0) {
  cat("All requested tissues are cached. No API call needed.\n")
}

# -----------------------------
# Fetch missing tissues
# -----------------------------

fetched_res <- data.frame(stringsAsFactors = FALSE)

if (length(missing_tissues) > 0) {
  fetched_res <- fetch_sample_metadata_paginated(
    dataset_id = dataset_id,
    tissues = missing_tissues,
    page_size = page_size,
    pause_sec = request_pause_sec,
    verbose = TRUE
  )
}

# -----------------------------
# Save tissues + update manifest
# -----------------------------

if (nrow(fetched_res) > 0) {
  save_metadata_subsets_and_update_manifest(
    fetched_res = fetched_res,
    manifest_path = manifest_path,
    cache_dir = cache_dir,
    cache_stub = cache_stub,
    manifest_version = manifest_version,
    verbose = TRUE
  )
  cat(sprintf("Manifest updated: %s\n", manifest_path))
} else {
  cat("No new tissues fetched. Manifest unchanged.\n")
}

# -----------------------------
# Verify cache entries for this version
# -----------------------------

# Validate that manifest rows resolve and RDS files load.
manifest_check <- read.csv(manifest_path, stringsAsFactors = FALSE)
if (!"version" %in% names(manifest_check)) manifest_check$version <- NA_character_
manifest_check <- manifest_check[manifest_check$version == manifest_version, , drop = FALSE]

if (nrow(manifest_check) == 0) {
  stop("Manifest has no rows for version ", manifest_version)
}

manifest_check$path_resolved <- vapply(
  manifest_check$path,
  FUN.VALUE = character(1),
  FUN = function(p) resolve_manifest_path(p, manifest_dir)
)

cat(sprintf("\nManifest contains %d tissue entries for version %s\n",
            nrow(manifest_check), manifest_version))

for (i in seq_len(nrow(manifest_check))) {
  p <- manifest_check$path_resolved[i]
  if (!file.exists(p)) {
    cat(sprintf("✗ %s: missing file %s\n", manifest_check$tissueSiteDetailId[i], p))
    next
  }
  tissue_data <- readRDS(p)
  cat(sprintf("✓ %s: %d samples loaded\n", manifest_check$tissueSiteDetailId[i], nrow(tissue_data)))
}
