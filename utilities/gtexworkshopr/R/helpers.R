#' Convert text to a file-safe slug
#'
#' @param x Character string to normalize.
#'
#' @return Lowercase, hyphenated string suitable for filenames.
#' @export
slugify <- function(x) {
  x <- tolower(x)
  x <- gsub("[^a-z0-9]+", "-", x)
  x <- gsub("(^-|-$)", "", x)
  x
}

#' Resolve project root by walking upward for marker directories
#'
#' @param start_dir Directory to start searching from.
#' @param markers Character vector of required marker paths at project root.
#'
#' @return Absolute path to project root.
#' @export
find_project_root_local <- function(start_dir = getwd(), markers = c("docs", "scripts", "gtexworkshopr")) {
  current <- normalizePath(start_dir, winslash = "/", mustWork = FALSE)

  repeat {
    marker_paths <- file.path(current, markers)
    if (all(file.exists(marker_paths))) {
      return(current)
    }

    parent <- dirname(current)
    if (identical(parent, current)) {
      stop("Could not resolve project root from: ", start_dir)
    }

    current <- parent
  }
}

#' Normalize tissue identifiers for robust matching
#'
#' Removes non-alphanumeric characters and lowercases text so tissue labels
#' from preferences, directory names, and metadata can be compared safely.
#'
#' @param x Character vector to normalize.
#'
#' @return Character vector with normalized tissue keys.
#' @export
normalize_tissue_key <- function(x) {
  tolower(gsub("[^A-Za-z0-9]+", "", x))
}

#' Extract tissue label from manual GTEx directory name
#'
#' Converts manual directory names like
#' `gene_tpm_v10_adipose_subcutaneous.gct` into
#' `adipose_subcutaneous`.
#'
#' @param dir_name Directory name to parse.
#'
#' @return Tissue label string.
#' @export
extract_manual_tissue_label <- function(dir_name) {
  tissue <- sub("\\.gct$", "", dir_name, ignore.case = TRUE)
  tissue <- sub("^gene_tpm_v[0-9]+_", "", tissue, ignore.case = TRUE)
  tissue <- gsub("-", "_", tissue)
  tissue
}

#' Read manual GTEx GCT file into numeric expression matrix
#'
#' Parses the GCT header, validates required columns, and returns a numeric
#' matrix with genes as rows and samples as columns.
#'
#' @param gct_path Path to a manual `.gct` file.
#'
#' @return Numeric matrix of expression values.
#' @export
read_manual_gct_expression <- function(gct_path) {
  gct_df <- read.delim(
    gct_path,
    header = TRUE,
    sep = "\t",
    skip = 2,
    quote = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (!("Name" %in% names(gct_df))) {
    stop("GCT file missing required 'Name' column: ", gct_path)
  }

  sample_cols <- setdiff(colnames(gct_df), c("Name", "Description"))
  if (length(sample_cols) == 0) {
    stop("No sample columns found in GCT file: ", gct_path)
  }

  expr_mat <- as.matrix(gct_df[, sample_cols, drop = FALSE])
  mode(expr_mat) <- "numeric"
  rownames(expr_mat) <- make.unique(as.character(gct_df$Name))
  expr_mat
}

#' Inspect raw GCT header structure
#'
#' Reads the first three GCT lines and returns header-level structural metadata,
#' including declared dimensions and required column presence.
#'
#' @param gct_path Path to a manual `.gct` file.
#'
#' @return One-row data frame with GCT structural summary.
#' @export
extract_gct_structure <- function(gct_path) {
  header_lines <- readLines(gct_path, n = 3, warn = FALSE)

  gct_version <- if (length(header_lines) >= 1) trimws(header_lines[[1]]) else NA_character_

  dim_tokens <- if (length(header_lines) >= 2) {
    strsplit(trimws(header_lines[[2]]), "\\s+")[[1]]
  } else {
    character(0)
  }

  declared_genes <- if (length(dim_tokens) >= 1) suppressWarnings(as.integer(dim_tokens[[1]])) else NA_integer_
  declared_samples <- if (length(dim_tokens) >= 2) suppressWarnings(as.integer(dim_tokens[[2]])) else NA_integer_

  header_tokens <- if (length(header_lines) >= 3) {
    strsplit(header_lines[[3]], "\t", fixed = TRUE)[[1]]
  } else {
    character(0)
  }

  sample_header_count <- length(setdiff(header_tokens, c("Name", "Description")))

  data.frame(
    gct_version = gct_version,
    declared_genes = declared_genes,
    declared_samples = declared_samples,
    header_has_name = "Name" %in% header_tokens,
    header_has_description = "Description" %in% header_tokens,
    header_column_count = length(header_tokens),
    header_sample_columns = sample_header_count,
    sample_count_matches_header = !is.na(declared_samples) && declared_samples == sample_header_count,
    header_preview = paste(utils::head(header_tokens, 8), collapse = " | "),
    stringsAsFactors = FALSE
  )
}

#' Coerce matrix-like expression object to numeric matrix
#'
#' Preserves dimensions and dimnames while converting all values to numeric.
#'
#' @param x Matrix or data frame expression object.
#'
#' @return Numeric matrix.
#' @export
coerce_numeric_matrix <- function(x) {
  if (is.data.frame(x)) {
    x <- as.matrix(x)
  }

  if (!is.matrix(x)) {
    stop("Expression object must be matrix/data.frame; got: ", paste(class(x), collapse = ", "))
  }

  suppressWarnings(
    matrix(
      as.numeric(unlist(x, use.names = FALSE)),
      nrow = nrow(x),
      ncol = ncol(x),
      byrow = FALSE,
      dimnames = dimnames(x)
    )
  )
}

#' Extract donor-level subject ID from GTEx sample ID
#'
#' @param sample_id GTEx sample ID.
#'
#' @return Subject ID using first two hyphen-delimited tokens.
#' @export
extract_subject_id <- function(sample_id) {
  sub("^([^-]+-[^-]+).*$", "\\1", sample_id)
}

#' Read workshop preferences from key-value text file
#'
#' Supports `dataset_id` and `tissues` (comma-separated). Missing files return
#' defaults unchanged.
#'
#' @param path Path to preferences file.
#' @param defaults Named list of fallback preferences.
#'
#' @return List of resolved preferences.
#' @export
read_gtex_preferences <- function(path, defaults) {
  prefs <- defaults

  if (!file.exists(path)) {
    return(prefs)
  }

  lines <- readLines(path, warn = FALSE)
  lines <- trimws(lines)
  lines <- lines[nzchar(lines) & !grepl("^#", lines)]

  kv <- strsplit(lines, "=", fixed = TRUE)
  kv <- kv[vapply(kv, length, integer(1)) >= 2]

  for (entry in kv) {
    key <- trimws(entry[[1]])
    value <- trimws(paste(entry[-1], collapse = "="))

    if (identical(key, "dataset_id") && nzchar(value)) {
      prefs$dataset_id <- value
    }

    if (identical(key, "tissues") && nzchar(value)) {
      tissues <- trimws(strsplit(value, ",", fixed = TRUE)[[1]])
      tissues <- tissues[nzchar(tissues)]
      if (length(tissues) > 0) {
        prefs$tissues <- unique(tissues)
      }
    }
  }

  prefs
}

#' Resolve script file path when launched with Rscript
#'
#' @return Script path from command args, or `NA_character_`.
#' @export
get_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 0) return(NA_character_)
  sub("^--file=", "", file_arg[[1]])
}

#' Convert absolute path to manifest-friendly path entry
#'
#' Uses a relative path when target is under `manifest_dir`; otherwise keeps
#' absolute path.
#'
#' @param abs_path Absolute path to file.
#' @param manifest_dir Directory where manifest is stored.
#'
#' @return Relative path (preferred) or absolute path.
#' @export
path_for_manifest <- function(abs_path, manifest_dir) {
  abs_path <- normalizePath(abs_path, winslash = "/", mustWork = FALSE)
  manifest_dir <- normalizePath(manifest_dir, winslash = "/", mustWork = FALSE)
  prefix <- paste0(manifest_dir, "/")

  if (startsWith(abs_path, prefix)) {
    pattern <- paste0("^", gsub("([.|()\\^{}+$*?]|\\[|\\])", "\\\\\\1", prefix))
    return(sub(pattern, "", abs_path))
  }

  abs_path
}

#' Resolve manifest path entry to absolute filesystem path
#'
#' Accepts either absolute or manifest-relative path entries.
#'
#' @param path_entry Path stored in manifest.
#' @param manifest_dir Directory containing manifest.
#'
#' @return Absolute normalized path.
#' @export
resolve_manifest_path <- function(path_entry, manifest_dir) {
  if (is.na(path_entry) || !nzchar(path_entry)) return(NA_character_)
  if (grepl("^[A-Za-z]:[/\\\\]|^/", path_entry)) {
    return(normalizePath(path_entry, winslash = "/", mustWork = FALSE))
  }
  normalizePath(file.path(manifest_dir, path_entry), winslash = "/", mustWork = FALSE)
}

#' Parse GTEx dataset ID into reusable naming parts
#'
#' @param dataset_id Dataset ID such as `gtex_v10`.
#' @param cache_prefix Cache filename prefix before dataset/version suffix.
#'
#' @return Named list with `dataset_base`, `dataset_version`,
#'   `manifest_version`, and `cache_stub`.
#' @export
parse_dataset_id <- function(dataset_id, cache_prefix = "gtex-sample-metadata") {
  dataset_parts <- strsplit(dataset_id, "_", fixed = TRUE)[[1]]
  dataset_base <- dataset_parts[1]
  dataset_version <- if (length(dataset_parts) > 1) dataset_parts[2] else ""

  if (nzchar(dataset_version) && !grepl("^v", dataset_version)) {
    dataset_version <- paste0("v", dataset_version)
  }

  manifest_version <- if (nzchar(dataset_version)) dataset_version else dataset_id
  cache_stub <- paste0(
    cache_prefix,
    "-",
    dataset_base,
    if (nzchar(dataset_version)) paste0("-", dataset_version) else ""
  )

  list(
    dataset_base = dataset_base,
    dataset_version = dataset_version,
    manifest_version = manifest_version,
    cache_stub = cache_stub
  )
}

#' Fetch GTEx sample metadata pages for selected tissues
#'
#' @param dataset_id Dataset ID.
#' @param tissues Character vector of GTEx tissue IDs.
#' @param page_size Rows requested per API page.
#' @param pause_sec Delay between pages.
#' @param verbose Whether to print progress.
#'
#' @return Data frame with all fetched pages combined.
#' @export
fetch_sample_metadata_paginated <- function(
  dataset_id,
  tissues,
  page_size = 1000,
  pause_sec = 0.3,
  verbose = TRUE
) {
  page <- 0
  pages <- list()

  if (length(tissues) == 0) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  if (isTRUE(verbose)) {
    cat("Fetching missing GTEx tissues with pagination...\n")
  }

  repeat {
    current_page <- tryCatch(
      gtexr::get_sample_datasets(
        datasetId = dataset_id,
        tissueSiteDetailId = tissues,
        itemsPerPage = page_size,
        page = page
      ),
      error = function(e) {
        stop("API call failed on page ", page, ": ", e$message)
      }
    )

    if (is.null(current_page) || nrow(current_page) == 0) {
      if (isTRUE(verbose)) {
        cat("Pagination complete.\n")
      }
      break
    }

    pages[[length(pages) + 1]] <- current_page
    if (isTRUE(verbose)) {
      cat(sprintf("✓ Page %d: retrieved %d samples\n", page, nrow(current_page)))
    }

    if (nrow(current_page) < page_size) {
      if (isTRUE(verbose)) {
        cat("Last page reached.\n")
      }
      break
    }

    page <- page + 1
    Sys.sleep(pause_sec)
  }

  if (length(pages) == 0) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  do.call(rbind, pages)
}

#' Save metadata RDS subsets and upsert cache manifest
#'
#' @param fetched_res Data frame of fetched sample metadata.
#' @param manifest_path Path to metadata manifest CSV.
#' @param cache_dir Output directory for per-tissue RDS files.
#' @param cache_stub Filename stub for tissue files.
#' @param manifest_version Version token stored in manifest.
#' @param verbose Whether to print save progress.
#'
#' @return Updated manifest data frame.
#' @export
save_metadata_subsets_and_update_manifest <- function(
  fetched_res,
  manifest_path,
  cache_dir,
  cache_stub,
  manifest_version,
  verbose = TRUE
) {
  if (is.null(fetched_res) || nrow(fetched_res) == 0) {
    if (file.exists(manifest_path)) {
      out <- read.csv(manifest_path, stringsAsFactors = FALSE)
      if (!"version" %in% names(out)) out$version <- NA_character_
      return(out)
    }
    return(data.frame(
      tissueSiteDetailId = character(0),
      version = character(0),
      n_samples = integer(0),
      path = character(0),
      stringsAsFactors = FALSE
    ))
  }

  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  manifest_dir <- dirname(manifest_path)

  new_manifest <- data.frame(
    tissueSiteDetailId = character(0),
    version = character(0),
    n_samples = integer(0),
    path = character(0),
    stringsAsFactors = FALSE
  )

  for (tissue in unique(fetched_res$tissueSiteDetailId)) {
    tissue_df <- fetched_res[fetched_res$tissueSiteDetailId == tissue, , drop = FALSE]
    tissue_slug <- slugify(tissue)
    tissue_file <- paste0(cache_stub, "-tissue-", tissue_slug, ".rds")
    tissue_path_abs <- file.path(cache_dir, tissue_file)
    saveRDS(tissue_df, tissue_path_abs)

    new_manifest <- rbind(
      new_manifest,
      data.frame(
        tissueSiteDetailId = tissue,
        version = manifest_version,
        n_samples = nrow(tissue_df),
        path = path_for_manifest(tissue_path_abs, manifest_dir),
        stringsAsFactors = FALSE
      )
    )

    if (isTRUE(verbose)) {
      cat(sprintf("✓ Saved %s: %d samples\n", tissue, nrow(tissue_df)))
    }
  }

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
  if ("path_resolved" %in% names(manifest_df)) {
    manifest_df$path_resolved <- NULL
  }

  manifest_df <- rbind(manifest_df, new_manifest)
  manifest_df <- manifest_df[
    !duplicated(manifest_df[, c("tissueSiteDetailId", "version", "path")]),
    ,
    drop = FALSE
  ]

  write.csv(manifest_df, manifest_path, row.names = FALSE)
  manifest_df
}

flatten_expression_tbl <- function(expr_tbl) {
  get_first_present <- function(x, candidates) {
    match_name <- intersect(candidates, names(x))[1]
    if (is.na(match_name)) return(NULL)
    x[[match_name]]
  }

  flatten_data_entry <- function(entry) {
    if (is.null(entry)) return(list())

    if (is.data.frame(entry)) {
      if (nrow(entry) == 0) return(list())
      return(as.list(entry[1, , drop = FALSE]))
    }

    if (!is.list(entry)) {
      entry <- as.list(entry)
    }

    nm <- names(entry)
    if (is.null(nm)) {
      nm <- rep("", length(entry))
    }

    if (any(!nzchar(nm))) {
      unnamed_idx <- which(!nzchar(nm))
      nm[unnamed_idx] <- paste0("value_", seq_along(unnamed_idx))
      names(entry) <- nm
    }

    entry
  }

  if ("data" %in% names(expr_tbl) && !any(c("sampleId", "sampleID", "sample_id") %in% names(expr_tbl))) {
    gene_parent_col <- intersect(c("geneSymbol", "gencodeId", "gene_id", "gene"), names(expr_tbl))[1]
    parsed_rows <- vector("list", 0)

    for (row_idx in seq_len(nrow(expr_tbl))) {
      payload <- expr_tbl$data[[row_idx]]
      if (is.null(payload) || length(payload) == 0) next

      payload_entries <- if (is.list(payload) && !is.null(payload[[1]]) && (is.list(payload[[1]]) || is.data.frame(payload[[1]]))) {
        payload
      } else {
        list(payload)
      }

      parent_gene <- if (!is.na(gene_parent_col)) expr_tbl[[gene_parent_col]][[row_idx]] else NA_character_

      for (entry in payload_entries) {
        entry_flat <- flatten_data_entry(entry)

        sample_id <- get_first_present(entry_flat, c("sampleId", "sampleID", "sample_id", "sample"))
        gene_value <- get_first_present(entry_flat, c("geneSymbol", "gencodeId", "gene_id", "gene"))
        expr_value <- get_first_present(entry_flat, c("expression", "exp", "value", "median", "data", "tpm"))

        if (is.null(sample_id) && length(entry_flat) >= 1) {
          sample_id <- entry_flat[[1]]
        }

        if (is.null(expr_value) && length(entry_flat) >= 2) {
          expr_value <- entry_flat[[2]]
        }

        if (is.null(gene_value) || (length(gene_value) == 1 && (is.na(gene_value) || !nzchar(gene_value)))) {
          gene_value <- parent_gene
        }

        parsed_rows[[length(parsed_rows) + 1]] <- list(
          Gene = if (length(gene_value) == 0) NA_character_ else as.character(gene_value[[1]]),
          sampleId = if (length(sample_id) == 0) NA_character_ else as.character(sample_id[[1]]),
          expression = if (length(expr_value) == 0) NA_real_ else suppressWarnings(as.numeric(expr_value[[1]]))
        )
      }
    }

    if (length(parsed_rows) == 0) {
      return(data.frame(Gene = character(0), sampleId = character(0), expression = numeric(0), stringsAsFactors = FALSE))
    }

    return(do.call(rbind, lapply(parsed_rows, as.data.frame, stringsAsFactors = FALSE)))
  }

  sample_col <- intersect(c("sampleId", "sampleID", "sample_id", "sample"), names(expr_tbl))[1]
  gene_col <- intersect(c("geneSymbol", "gencodeId", "gene_id", "gene"), names(expr_tbl))[1]
  expr_col <- intersect(c("expression", "exp", "value", "median", "data", "tpm"), names(expr_tbl))[1]

  if (is.na(sample_col) || is.na(gene_col) || is.na(expr_col)) {
    stop(sprintf(
      "Unexpected get_gene_expression schema. Columns returned: %s",
      paste(names(expr_tbl), collapse = ", ")
    ))
  }

  data.frame(
    Gene = as.character(expr_tbl[[gene_col]]),
    sampleId = as.character(expr_tbl[[sample_col]]),
    expression = suppressWarnings(as.numeric(expr_tbl[[expr_col]])),
    stringsAsFactors = FALSE
  )
}

#' Fetch tissue-level GTEx expression matrix
#'
#' @param tissue GTEx tissue identifier.
#' @param dataset_id GTEx dataset ID.
#' @param gene_id_page_size Rows per top-expressed-genes page.
#' @param expression_page_size Rows per expression page.
#' @param gene_chunk_size Number of genes per expression request chunk.
#' @param pause_sec Delay between API requests.
#'
#' @return Numeric matrix with genes in rows and samples in columns.
#' @export
fetch_expression_matrix_for_tissue <- function(
  tissue,
  dataset_id,
  gene_id_page_size = 1000,
  expression_page_size = 1000,
  gene_chunk_size = 200,
  pause_sec = 0.2
) {
  gene_page <- 0
  gencode_ids <- character(0)

  repeat {
    gene_page_df <- gtexr::get_top_expressed_genes(
      tissueSiteDetailId = tissue,
      datasetId = dataset_id,
      itemsPerPage = gene_id_page_size,
      page = gene_page
    )

    if (is.null(gene_page_df) || nrow(gene_page_df) == 0) break
    gencode_ids <- c(gencode_ids, gene_page_df$gencodeId)
    if (nrow(gene_page_df) < gene_id_page_size) break

    gene_page <- gene_page + 1
    Sys.sleep(pause_sec)
  }

  gencode_ids <- unique(gencode_ids[!is.na(gencode_ids)])
  if (length(gencode_ids) == 0) {
    stop("No gencode IDs returned for tissue")
  }

  expr_pages <- list()
  gene_chunks <- split(gencode_ids, ceiling(seq_along(gencode_ids) / gene_chunk_size))

  for (chunk_idx in seq_along(gene_chunks)) {
    expr_page <- 0

    repeat {
      current_page <- gtexr::get_gene_expression(
        gencodeIds = gene_chunks[[chunk_idx]],
        datasetId = dataset_id,
        tissueSiteDetailIds = tissue,
        itemsPerPage = expression_page_size,
        page = expr_page
      )

      if (is.null(current_page) || nrow(current_page) == 0) break
      expr_pages[[length(expr_pages) + 1]] <- current_page
      if (nrow(current_page) < expression_page_size) break

      expr_page <- expr_page + 1
      Sys.sleep(pause_sec)
    }
  }

  if (length(expr_pages) == 0) {
    return(matrix(numeric(0), nrow = 0, ncol = 0))
  }

  expr_tbl <- do.call(rbind, expr_pages)
  expr_long <- flatten_expression_tbl(expr_tbl)
  expr_long <- expr_long[!is.na(expr_long$Gene) & !is.na(expr_long$sampleId), , drop = FALSE]
  expr_long <- unique(expr_long)

  if (nrow(expr_long) == 0) {
    return(matrix(numeric(0), nrow = 0, ncol = 0))
  }

  mat <- with(expr_long, tapply(expression, list(Gene, sampleId), function(x) x[[1]]))
  if (is.null(mat)) {
    return(matrix(numeric(0), nrow = 0, ncol = 0))
  }

  as.matrix(mat)
}
