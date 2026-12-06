# GNPC Data Loading Helper Functions
# Standardized functions for loading GNPC cohort data from the thromboinflammation
# repository. Mirrors the Python helper_gnpc_loading.py for consistency.
#
# Data Structure:
# - Data is symlinked from GNPC_Data_Processing to thromboinflammation/Data/GNPC/
# - Cohorts are organized as: cohorts_{strict|loose}/{cohort}/{subgroup}/
# - Each subgroup has: {cohort}_{subgroup}_expr.csv and {cohort}_{subgroup}_meta.csv
#
# SeqID Format:
# - R/GNPC uses: seq_XXXX_XX (e.g., seq_4907_56)
# - Python uses: XXXX-XX (e.g., 4907-56)
# - Use convert_seqid_format() to convert between formats

library(data.table)

# MARKER DEFINITIONS (seq_XXXX_XX format for R)

#' Fibrinogen SOMAmer ID
FIBRINOGEN_SEQID <- "seq_4907_56"

#' Neurodegeneration marker SOMAmer IDs
#' Named vector: seq_id -> gene_name
NEURO_MARKER_SEQIDS <- c(
  "seq_18303_39" = "NRGN",
  "seq_17367_5" = "STMN1", 
  "seq_13242_134" = "SHANK3",
  "seq_15325_14" = "GAP43"
)

#' Key marker mapping (seq_id -> display name)
MARKER_DISPLAY_NAMES <- c(
  "seq_4907_56" = "Fibrinogen (RFU)",
  "seq_18303_39" = "NG36 (RFU)",
  "seq_17367_5" = "STMN1 (RFU)",
  "seq_13242_134" = "SHANK3 (RFU)",
  "seq_15325_14" = "GAP43 (RFU)",
  "seq_13105_7" = "SNAP25 (RFU)",
  "seq_5854_60" = "MAPT (RFU)"
)

# SEQID FORMAT CONVERSION

#' Convert SeqID format between R (seq_XXXX_XX) and Python (XXXX-XX)
#'
#' convert_seqid_format("seq_4907_56", to = "python")  # Returns "4907-56"
#' convert_seqid_format("4907-56", to = "r")           # Returns "seq_4907_56"
convert_seqid_format <- function(seqid, to = c("python", "r")) {
  to <- match.arg(to)
  
  if (to == "python") {
    # seq_XXXX_XX -> XXXX-XX
    result <- gsub("^seq_", "", seqid)
    result <- gsub("_", "-", result)
  } else {
    # XXXX-XX -> seq_XXXX_XX
    result <- gsub("-", "_", seqid)
    result <- paste0("seq_", result)
  }
  
  return(result)
}

#' Convert column names from seq_XXXX_XX to XXXX-XX format
#'
convert_columns_to_python_format <- function(df) {
  old_names <- colnames(df)
  new_names <- sapply(old_names, function(col) {
    if (grepl("^seq_\\d+_\\d+$", col)) {
      convert_seqid_format(col, to = "python")
    } else {
      col
    }
  })
  colnames(df) <- new_names
  return(df)
}

# DATA LOADING FUNCTIONS

#' Load GNPC cohort data
#'
#' Load expression and metadata for a specific GNPC cohort and subgroup.
#'
#'   "longitudinal_csf", "longitudinal_plasma", "csf_plasma_ratio"
#'   or NULL if files not found
#' data <- load_gnpc_cohort("first_encounter_csf", "control", "strict")
#' data$meta  # Metadata
#' data$expr  # Expression data
load_gnpc_cohort <- function(cohort = "first_encounter_csf",
                              subgroup = "control",
                              control_type = "strict",
                              data_dir = NULL,
                              markers = NULL) {
  

  # Auto-detect data directory
  if (is.null(data_dir)) {
    # Try to find THROMBO_DIR from environment or common locations
    if (exists("THROMBO_DIR")) {
      data_dir <- file.path(THROMBO_DIR, "Data")
    } else if (exists("DATA_DIR")) {
      data_dir <- DATA_DIR
    } else {
      # Default fallback
      data_dir <- file.path(Sys.getenv("THROMBO_ROOT", here::here()), "Data")
    }
  }
  
  # Build paths
  cohort_subdir <- if (control_type == "loose") "cohorts_loose" else "cohorts_strict"
  cohort_path <- file.path(data_dir, "GNPC", cohort_subdir, cohort, subgroup)
  base_name <- paste0(cohort, "_", subgroup)
  
  meta_file <- file.path(cohort_path, paste0(base_name, "_meta.csv"))
  expr_file <- file.path(cohort_path, paste0(base_name, "_expr.csv"))
  
  # Check files exist

  if (!file.exists(meta_file) || !file.exists(expr_file)) {
    warning(sprintf("GNPC cohort files not found: %s", cohort_path))
    return(NULL)
  }
  
  # Load metadata
  meta <- fread(meta_file)
  
  # Load expression - optionally subset to specific markers
  if (!is.null(markers)) {
    # Read header to check available columns
    expr_cols <- colnames(fread(expr_file, nrows = 0))
    cols_to_read <- intersect(markers, expr_cols)
    
    if (length(cols_to_read) == 0) {
      warning("None of the requested markers found in expression file")
      expr <- fread(expr_file)
    } else {
      # Always include sample_id if present
      if ("sample_id" %in% expr_cols) {
        cols_to_read <- c("sample_id", cols_to_read)
      }
      expr <- fread(expr_file, select = cols_to_read)
    }
  } else {
    expr <- fread(expr_file)
  }
  
  # Validate row counts match
  if (nrow(meta) != nrow(expr)) {
    warning(sprintf("Row count mismatch: meta=%d, expr=%d", nrow(meta), nrow(expr)))
    return(NULL)
  }
  
  message(sprintf("Loaded GNPC %s %s (%s): N=%d", cohort, subgroup, control_type, nrow(meta)))
  
  return(list(
    meta = as.data.frame(meta),
    expr = as.data.frame(expr)
  ))
}

#' Load GNPC cohort with merged expression and metadata
#'
#' Convenience function that loads and merges expression and metadata.
#'
#' @inheritParams load_gnpc_cohort
load_gnpc_merged <- function(cohort = "first_encounter_csf",
                              subgroup = "control", 
                              control_type = "strict",
                              data_dir = NULL,
                              markers = NULL) {
  
  data <- load_gnpc_cohort(cohort, subgroup, control_type, data_dir, markers)
  if (is.null(data)) return(NULL)
  
  # Merge by row position (they should align)
  merged <- cbind(data$meta, data$expr)
  
  # Remove duplicate sample_id column if present
  if (sum(colnames(merged) == "sample_id") > 1) {
    dup_idx <- which(colnames(merged) == "sample_id")[-1]
    merged <- merged[, -dup_idx, drop = FALSE]
  }
  
  return(merged)
}

#' Prepare GNPC data for validation analysis
#'
#' Standardizes column names and creates derived variables (NDG-S) to match
#' the format expected by validation analysis scripts.
#'
prepare_gnpc_for_validation <- function(expr_df, meta_df, compute_ndgs = TRUE) {
  
  # Combine expression and metadata
  combined <- cbind(meta_df, expr_df)
  
  # Standardize column names for validation scripts
  if ("age_at_visit" %in% colnames(combined)) {
    combined$Age <- combined$age_at_visit
  }
  if ("sex" %in% colnames(combined)) {
    # GNPC codes sex 1 = male, 2 = female; Female is 0/1
    stopifnot(all(combined$sex %in% c(1, 2, NA)))
    combined$Female <- as.integer(combined$sex == 2)
  }
  
  # Rename markers to display names
  for (seqid in names(MARKER_DISPLAY_NAMES)) {
    if (seqid %in% colnames(combined)) {
      colnames(combined)[colnames(combined) == seqid] <- MARKER_DISPLAY_NAMES[seqid]
    }
  }
  
  # Compute NDG-S if requested
  if (compute_ndgs) {
    neuro_display_names <- c("GAP43 (RFU)", "NG36 (RFU)", "STMN1 (RFU)", "SHANK3 (RFU)")
    available_neuro <- intersect(neuro_display_names, colnames(combined))
    
    if (length(available_neuro) >= 2) {
      # Scale markers and compute PC1
      marker_matrix <- as.matrix(combined[, available_neuro, drop = FALSE])
      complete_rows <- complete.cases(marker_matrix)
      
      if (sum(complete_rows) >= 30) {
        marker_scaled <- scale(marker_matrix[complete_rows, , drop = FALSE])
        pca_result <- tryCatch(
          prcomp(marker_scaled, center = FALSE, scale. = FALSE),
          error = function(e) NULL
        )
        
        if (!is.null(pca_result)) {
          pc1 <- pca_result$x[, 1]
          # Ensure PC1 is positively correlated with first marker
          if (cor(pc1, marker_scaled[, 1]) < 0) pc1 <- -pc1
          
          combined$`NDG-S` <- NA_real_
          combined$`NDG-S`[complete_rows] <- pc1
          message("Created NDG-S for GNPC")
        }
      }
    }
  }
  
  return(combined)
}

# CONVENIENCE FUNCTIONS

#' Get available GNPC cohorts
#'
get_available_gnpc_cohorts <- function(data_dir = NULL, control_type = "strict") {
  if (is.null(data_dir)) {
    data_dir <- file.path(Sys.getenv("THROMBO_ROOT", here::here()), "Data")
  }
  
  cohort_subdir <- if (control_type == "loose") "cohorts_loose" else "cohorts_strict"
  cohorts_path <- file.path(data_dir, "GNPC", cohort_subdir)
  
  if (!dir.exists(cohorts_path)) {
    warning(sprintf("Cohorts directory not found: %s", cohorts_path))
    return(character(0))
  }
  
  list.dirs(cohorts_path, recursive = FALSE, full.names = FALSE)
}

#' Get available subgroups for a GNPC cohort
#'
get_available_gnpc_subgroups <- function(cohort, data_dir = NULL, control_type = "strict") {
  if (is.null(data_dir)) {
    data_dir <- file.path(Sys.getenv("THROMBO_ROOT", here::here()), "Data")
  }
  
  cohort_subdir <- if (control_type == "loose") "cohorts_loose" else "cohorts_strict"
  cohort_path <- file.path(data_dir, "GNPC", cohort_subdir, cohort)
  
  if (!dir.exists(cohort_path)) {
    warning(sprintf("Cohort directory not found: %s", cohort_path))
    return(character(0))
  }
  
  list.dirs(cohort_path, recursive = FALSE, full.names = FALSE)
}

# END OF HELPER FUNCTIONS
