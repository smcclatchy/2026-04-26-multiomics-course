#!/usr/bin/env Rscript
#
# gtex-expression-qc.R
# --------------------
# Loads saved GTEx sample metadata, applies QC filters, loads per-tissue GCT
# expression matrices, aligns samples across metadata and expression, and saves
# the expression QC cache used by all downstream analysis scripts and vignettes.
#
# Gene summary (mean TPM per tissue) is logged for all genes in the template.
# Visualization (distribution boxplots) is in docs/set-up/gtex-expression-qc.qmd.
#
# Output:
#   data/expression_qc_cache.rds
#     named list, one entry per tissue: $expression (gene × sample matrix), $metadata (df)
#
# Usage:
#   Rscript utilities/scripts/gtex-expression-qc.R
#   Rscript utilities/scripts/gtex-expression-qc.R --cache-refresh
#   Rscript scripts/gtex-expression-qc.R --rin-min 6.5
#   Rscript scripts/gtex-expression-qc.R --autolysis-ok None
#   Rscript scripts/gtex-expression-qc.R --tissues Liver,Muscle_Skeletal

options(repos = c(CRAN = "https://cloud.r-project.org"))

# ---- CLI args ----------------------------------------------------------------

args          <- commandArgs(trailingOnly = TRUE)
force_refresh <- "--cache-refresh" %in% args

get_cli_option <- function(args, flag) {
  inline_prefix <- paste0(flag, "=")
  inline_idx <- which(startsWith(args, inline_prefix))
  if (length(inline_idx) > 0) {
    return(sub(inline_prefix, "", args[[inline_idx[[1]]]], fixed = TRUE))
  }
  if (flag %in% args) {
    idx <- which(args == flag)[1]
    if (!is.na(idx) && idx < length(args)) return(args[[idx + 1]])
  }
  NULL
}

get_cli_option_num <- function(args, flag, default) {
  val <- get_cli_option(args, flag)
  if (is.null(val)) return(as.numeric(default))
  parsed <- suppressWarnings(as.numeric(val))
  if (is.na(parsed) || parsed <= 0) {
    stop(sprintf("Invalid value for %s: '%s' (must be a positive number)", flag, val))
  }
  parsed
}

rin_min_arg      <- get_cli_option_num(args, "--rin-min", 7.0)
autolysis_ok_arg <- get_cli_option(args, "--autolysis-ok")   # comma-separated, e.g. "None,Mild"
tissues_arg      <- get_cli_option(args, "--tissues")         # comma-separated tissue IDs

# ---- Project root & logging --------------------------------------------------

bootstrap_args     <- commandArgs(trailingOnly = FALSE)
bootstrap_file_arg <- grep("^--file=", bootstrap_args, value = TRUE)

if (length(bootstrap_file_arg) > 0) {
  script_path  <- sub("^--file=", "", bootstrap_file_arg[[1]])
  script_dir   <- dirname(normalizePath(script_path, winslash = "/", mustWork = FALSE))
  project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = FALSE)
} else {
  project_root <- normalizePath(".", winslash = "/", mustWork = FALSE)
}

log_dir  <- file.path(project_root, "utilities", "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_path <- file.path(log_dir, "expression-qc-log.txt")
log_con  <- file(log_path, open = "at")
sink(log_con, split = TRUE)
sink(log_con, type = "message")
on.exit({
  while (sink.number(type = "message") > 0) sink(type = "message")
  while (sink.number() > 0) sink()
  close(log_con)
}, add = TRUE)

# ---- Packages ----------------------------------------------------------------

suppressPackageStartupMessages({
  library(cli)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(matrixStats)
})

# ---- Load helpers ------------------------------------------------------------

helpers_path <- file.path(project_root, "utilities", "gtexworkshopr", "R", "helpers.R")
if (file.exists(helpers_path)) {
  source(helpers_path, local = FALSE)
} else if (requireNamespace("gtexworkshopr", quietly = TRUE)) {
  read_gtex_preferences    <- gtexworkshopr::read_gtex_preferences
  parse_dataset_id         <- gtexworkshopr::parse_dataset_id
  resolve_manifest_path    <- gtexworkshopr::resolve_manifest_path
  normalize_tissue_key     <- gtexworkshopr::normalize_tissue_key
  read_manual_gct_expression <- gtexworkshopr::read_manual_gct_expression
} else {
  cli_abort("Unable to load gtexworkshopr helpers. Install the package or ensure helpers.R exists at: {helpers_path}")
}

# ---- Session header ----------------------------------------------------------

cli_h1("GTEx Expression QC: {format(Sys.time(), '%Y-%m-%d %H:%M:%S %Z')}")
cli_alert_info("Args: {paste(args, collapse = ' ')}")
cli_alert_info("Project root: {.path {project_root}}")
if (force_refresh) cli_alert_warning("--cache-refresh set: existing cache will be overwritten")

# ---- Configuration -----------------------------------------------------------

cli_h2("Configuration")

save_dir <- file.path(project_root, "data", "gtex")

default_gtex_preferences <- list(
  dataset_id = "gtex_v10",
  tissues = c(
    "Adipose_Subcutaneous",
    "Adipose_Visceral_Omentum",
    "Liver",
    "Muscle_Skeletal"
  )
)

preferences_path <- file.path(project_root, "utilities", "usr-inputs", "gtex-workshop-preferences.txt")
gtex_prefs <- read_gtex_preferences(path = preferences_path, defaults = default_gtex_preferences)

# CLI overrides
tissues_to_run <- if (!is.null(tissues_arg)) {
  strsplit(tissues_arg, ",")[[1]]
} else {
  gtex_prefs$tissues
}

rin_min <- rin_min_arg

autolysis_ok <- if (!is.null(autolysis_ok_arg)) {
  strsplit(autolysis_ok_arg, ",")[[1]]
} else {
  c("None", "Mild")
}

# Gene template
genes_file <- file.path(project_root, "utilities", "usr-inputs", "user-genes-template.tsv")
if (!file.exists(genes_file)) {
  cli_abort("Gene template not found: {.path {genes_file}}")
}
genes_df <- read.delim(genes_file, comment.char = "#")

cli_alert_info("Tissues: {paste(tissues_to_run, collapse = ', ')}")
cli_alert_info("RIN minimum: {rin_min}")
cli_alert_info("Autolysis allowed: {paste(autolysis_ok, collapse = ', ')}")
cli_alert_info("Template genes: {paste(genes_df$geneSymbol, collapse = ', ')}")

# Output path
cache_path <- file.path(project_root, "data", "expression_qc_cache.rds")
dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)

if (file.exists(cache_path) && !force_refresh) {
  cli_alert_success("Cache already exists at {.path {cache_path}}")
  cli_alert_info("Use --cache-refresh to regenerate.")
  quit(save = "no", status = 0)
}

# ---- Load metadata -----------------------------------------------------------

cli_h2("Loading metadata")

manifest_path <- file.path(save_dir, "meta-data-cache", "gtex-metadata-manifest.csv")

if (!file.exists(manifest_path)) {
  cli_abort(c(
    "Metadata manifest not found.",
    "i" = "Run the metadata fetch script first.",
    "x" = "Expected: {.path {manifest_path}}"
  ))
}

manifest_df <- read.csv(manifest_path, stringsAsFactors = FALSE)

if (!"version" %in% names(manifest_df)) {
  manifest_df$version <- NA_character_
}

dataset_info     <- parse_dataset_id(gtex_prefs$dataset_id)
manifest_version <- dataset_info$manifest_version

manifest_dir <- dirname(normalizePath(manifest_path, winslash = "/", mustWork = FALSE))
manifest_df$path_resolved <- vapply(
  manifest_df$path,
  FUN.VALUE = character(1),
  FUN = function(p) resolve_manifest_path(p, manifest_dir)
)

manifest_subset <- manifest_df[
  manifest_df$version == manifest_version & file.exists(manifest_df$path_resolved),
  ,
  drop = FALSE
]

if (nrow(manifest_subset) == 0) {
  cli_abort("No metadata files found for dataset version {manifest_version}.")
}

samples_all <- do.call(rbind, lapply(manifest_subset$path_resolved, readRDS))
cli_alert_success("Loaded {nrow(samples_all)} samples from saved tissue metadata")

# ---- QC filtering ------------------------------------------------------------

cli_h2("Applying QC filters")

samples_qc <- samples_all %>%
  mutate(has_rin = !is.na(rin)) %>%
  filter(has_rin) %>%
  filter(rin >= rin_min) %>%
  filter(if_any(matches("autolysis", ignore.case = TRUE),
                ~is.na(.) | . %in% autolysis_ok,
                !if_any(matches("autolysis", ignore.case = TRUE), ~TRUE))) %>%
  filter(tissueSiteDetailId %in% tissues_to_run) %>%
  select(-has_rin, -matches("^X\\."))

total  <- nrow(samples_all)
kept   <- nrow(samples_qc)
pct    <- round(100 * kept / total, 1)

cli_alert_info("Total samples:    {total}")
cli_alert_info("After RIN >= {rin_min}: {nrow(samples_all %>% filter(!is.na(rin), rin >= rin_min))}")
cli_alert_info("After autolysis:  {nrow(samples_all %>% filter(!is.na(rin), rin >= rin_min) %>% filter(if_any(matches('autolysis', ignore.case = TRUE), ~is.na(.) | . %in% autolysis_ok, !if_any(matches('autolysis', ignore.case = TRUE), ~TRUE))))}")
cli_alert_success("Final QC sample count: {kept} / {total} ({pct}%)")

tissue_counts <- samples_qc %>%
  group_by(tissueSiteDetailId) %>%
  summarise(n = n(), mean_rin = round(mean(rin, na.rm = TRUE), 2), .groups = "drop")

for (i in seq_len(nrow(tissue_counts))) {
  cli_alert_info(
    "  {tissue_counts$tissueSiteDetailId[i]}: {tissue_counts$n[i]} samples (mean RIN {tissue_counts$mean_rin[i]})"
  )
}

# ---- Load GCT expression files -----------------------------------------------

cli_h2("Loading expression data")

manual_expression_directory <- file.path(save_dir, "expression-raw")

resolve_manual_gct_path <- function(tissue_id) {
  if (!dir.exists(manual_expression_directory)) return(NA_character_)
  gct_files  <- list.files(manual_expression_directory, pattern = "\\.gct$",
                            full.names = TRUE, ignore.case = TRUE)
  if (length(gct_files) == 0) return(NA_character_)
  target_key <- normalize_tissue_key(tissue_id)
  file_names <- basename(gct_files)
  # Strip date prefix (e.g. gene_tpm_2022-06-06_v10_) and .gct suffix
  suffixes   <- sub("^gene[-_]tpm[-_][0-9]{4}-[0-9]{2}-[0-9]{2}[-_]v[0-9]+[-_]", "", file_names, ignore.case = TRUE)
  suffixes   <- sub("\\.gct$", "", suffixes, ignore.case = TRUE)
  suffixes   <- gsub("[-]", "_", suffixes)
  matches    <- which(normalize_tissue_key(suffixes) == target_key)
  if (length(matches) == 0) return(NA_character_)
  gct_files[[matches[[1]]]]
}

tissues_in_qc <- intersect(tissues_to_run, unique(samples_qc$tissueSiteDetailId))

if (length(tissues_in_qc) == 0) {
  cli_abort("No configured tissues remain after QC filtering.")
}

expression_data   <- list()
expression_errors <- list()

for (tissue in tissues_in_qc) {
  cli_alert_info("Loading {tissue}...")
  gct_path <- resolve_manual_gct_path(tissue)

  if (is.na(gct_path)) {
    cli_alert_warning("{tissue}: no GCT file found in {.path {manual_expression_directory}}")
    expression_errors[[tissue]] <- "Missing GCT file"
    expression_data[[tissue]]   <- NULL
    next
  }

  expr_mat <- tryCatch(
    read_manual_gct_expression(gct_path),
    error = function(e) {
      cli_alert_danger("{tissue}: GCT load failed — {conditionMessage(e)}")
      expression_errors[[tissue]] <<- conditionMessage(e)
      NULL
    }
  )

  if (!is.null(expr_mat) && nrow(expr_mat) > 0 && ncol(expr_mat) > 0) {
    cli_alert_success("{tissue}: {nrow(expr_mat)} genes x {ncol(expr_mat)} samples loaded")
    expression_data[[tissue]] <- expr_mat
  } else {
    cli_alert_warning("{tissue}: empty matrix after load")
    expression_errors[[tissue]] <- "Empty matrix"
    expression_data[[tissue]]   <- NULL
  }
}

# ---- Align expression with QC metadata ---------------------------------------

cli_h2("Aligning expression and metadata")

valid_tissues <- names(expression_data)[
  !vapply(expression_data, function(x) is.null(x) || nrow(x) == 0 || ncol(x) == 0, logical(1))
]

if (length(valid_tissues) == 0) {
  cli_abort(c(
    "No expression data loaded successfully.",
    "i" = "Check that GCT files are present in {.path {manual_expression_directory}}"
  ))
}

expr_combined <- vector("list", length(valid_tissues))
names(expr_combined) <- valid_tissues

normalize_gencode_id <- function(x) sub("\\..*$", "", as.character(x))

resolve_target_row_strict <- function(mat, target_id) {
  rn <- rownames(mat)
  if (is.null(rn) || length(rn) == 0) return(NA_character_)
  target_core <- normalize_gencode_id(target_id)
  rn_core     <- normalize_gencode_id(rn)
  matches     <- rn[rn_core == target_core]
  if (length(matches) == 0) return(NA_character_)
  matches[[1]]
}

for (i in seq_along(valid_tissues)) {
  tissue   <- valid_tissues[i]
  expr_mat <- expression_data[[tissue]]

  tissue_metadata <- samples_qc %>%
    filter(tissueSiteDetailId == tissue) %>%
    as.data.frame() %>%
    column_to_rownames("sampleId")

  common_samples <- intersect(rownames(tissue_metadata), colnames(expr_mat))

  expr_combined[[i]] <- list(
    expression = expr_mat[, common_samples, drop = FALSE],
    metadata   = tissue_metadata[common_samples, , drop = FALSE]
  )

  cli_alert_success(
    "{tissue}: {length(common_samples)} samples after alignment ({ncol(expr_mat) - length(common_samples)} dropped)"
  )
}

# ---- Gene-of-interest expression summary -------------------------------------

cli_h2("Gene expression summary")

gene_summary <- bind_rows(lapply(names(expr_combined), function(tissue) {
  expr_mat <- expr_combined[[tissue]]$expression
  row_ids  <- sapply(genes_df$gencodeID,
                     function(id) resolve_target_row_strict(expr_mat, id))
  found    <- !is.na(row_ids)
  if (!any(found)) return(NULL)
  expr_subset <- expr_mat[row_ids[found], , drop = FALSE]
  tibble(
    Gene      = genes_df$geneSymbol[found],
    Tissue    = tissue,
    Mean_TPM  = round(rowMeans(expr_subset, na.rm = TRUE), 2),
    SD_TPM    = round(matrixStats::rowSds(expr_subset, na.rm = TRUE), 2),
    N_samples = ncol(expr_mat)
  )
}))

if (nrow(gene_summary) > 0) {
  for (i in seq_len(nrow(gene_summary))) {
    r <- gene_summary[i, ]
    cli_alert_info(
      "{r$Gene} in {r$Tissue}: mean {r$Mean_TPM} TPM (SD {r$SD_TPM}, n={r$N_samples})"
    )
  }
} else {
  cli_alert_warning("No template genes found in any expression matrix")
}

# ---- Save cache --------------------------------------------------------------

cli_h2("Saving outputs")

saveRDS(expr_combined, cache_path)
cli_alert_success("Cache saved: {length(expr_combined)} tissues")
cli_alert_info("  → {.path {cache_path}}")

if (length(expression_errors) > 0) {
  cli_alert_warning("Tissues with loading errors:")
  for (tissue in names(expression_errors)) {
    cli_alert_warning("  {tissue}: {expression_errors[[tissue]]}")
  }
}

cli_h1("Done: {format(Sys.time(), '%Y-%m-%d %H:%M:%S %Z')}")
