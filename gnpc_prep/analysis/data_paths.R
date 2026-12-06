#' Data Path Configuration for GNPC Analysis
#' 
#' This module provides a unified interface for loading cohort data from the
#' deduplicated data structure. Disease data (AD, PD, FTD, ALS, MCI, all, ci_no_disease)
#' is stored once in a shared location, while control data is stored separately
#' for strict vs loose definitions.
#'
#' Directory Structure:
#'   data/thromboinflammation_cohorts/          <- Shared disease data + strict controls
#'   data/thromboinflammation_cohorts_loose/    <- Symlinks to shared + loose controls
#'
#' @author GNPC Analysis Pipeline
#' @date 2024

# CONFIGURATION

#' Base directory for all data
DATA_BASE_DIR <- function() {

  # Try to find the project root
  if (exists("BASE_DIR")) {
    return(BASE_DIR)
  }
  
  # Check common locations
  candidates <- c(
    Sys.getenv("GNPC_ROOT", file.path(Sys.getenv("THROMBO_ROOT", here::here()), "gnpc_prep")),
    here::here(),
    getwd()
  )
  
  for (dir in candidates) {
    if (dir.exists(file.path(dir, "data"))) {
      return(dir)
    }
  }
  
  stop("Could not find GNPC_Data_Processing directory")
}

#' Get the data directory for a given control type
#' 
get_cohort_dir <- function(control_type = c("strict", "loose")) {
  control_type <- match.arg(control_type)
  base <- DATA_BASE_DIR()
  
  if (control_type == "loose") {
    file.path(base, "data/thromboinflammation_cohorts_loose")
  } else {
    file.path(base, "data/thromboinflammation_cohorts")
  }
}

#' Get the shared data directory (disease data stored here)
get_shared_data_dir <- function() {
  file.path(DATA_BASE_DIR(), "data/thromboinflammation_cohorts")
}

# DATA LOADING FUNCTIONS

#' Load cohort data with automatic path resolution
#' 
#' This function handles the complexity of the deduplicated data structure.
#' Disease subgroups are loaded from the shared location, while controls
#' are loaded from the appropriate strict/loose directory.
#'
#'                    "longitudinal_csf", "longitudinal_plasma", "csf_plasma_ratio"
#'                 "mci", "ci_no_disease"
#' 
#' # Load AD patients (same data regardless of control_type)
#' ad_data <- load_cohort("first_encounter_csf", "ad", "strict")
#' 
#' # Load strict controls
#' strict_ctrl <- load_cohort("first_encounter_csf", "control", "strict")
#' 
#' # Load loose controls
#' loose_ctrl <- load_cohort("first_encounter_csf", "control", "loose")
load_cohort <- function(cohort_name, 
                        subgroup = "all",
                        control_type = c("strict", "loose"),
                        format = c("rds", "csv")) {
  
  control_type <- match.arg(control_type)
  format <- match.arg(format)
  
  # Validate inputs
  valid_cohorts <- c("first_encounter_csf", "first_encounter_plasma",
                     "longitudinal_csf", "longitudinal_plasma", "csf_plasma_ratio")
  valid_subgroups <- c("all", "control", "ad", "pd", "ftd", "als", "mci", "ci_no_disease")
  

  if (!cohort_name %in% valid_cohorts) {
    stop("Invalid cohort_name. Must be one of: ", paste(valid_cohorts, collapse = ", "))
  }
  
  subgroup <- tolower(subgroup)
  if (!subgroup %in% valid_subgroups) {
    stop("Invalid subgroup. Must be one of: ", paste(valid_subgroups, collapse = ", "))
  }
  
  # Determine which directory to use
  # Control subgroup uses control_type-specific directory

# Disease subgroups use shared directory (strict) since data is identical
  if (subgroup == "control") {
    data_dir <- get_cohort_dir(control_type)
  } else {
    # Disease data is shared - always use strict directory
    data_dir <- get_shared_data_dir()
  }
  
  cohort_path <- file.path(data_dir, cohort_name, subgroup)
  
  if (!dir.exists(cohort_path)) {
    warning("Cohort path does not exist: ", cohort_path)
    return(NULL)
  }
  
  if (format == "rds") {
    rds_file <- file.path(cohort_path, paste0(cohort_name, "_", subgroup, ".rds"))
    if (!file.exists(rds_file)) {
      warning("RDS file not found: ", rds_file)
      return(NULL)
    }
    return(readRDS(rds_file))
  } else {
    # CSV format - load meta and expr separately
    meta_file <- file.path(cohort_path, paste0(cohort_name, "_", subgroup, "_meta.csv"))
    expr_file <- file.path(cohort_path, paste0(cohort_name, "_", subgroup, "_expr.csv"))
    
    if (!file.exists(meta_file) || !file.exists(expr_file)) {
      warning("CSV files not found in: ", cohort_path)
      return(NULL)
    }
    
    list(
      meta = data.table::fread(meta_file, stringsAsFactors = FALSE),
      expr = data.table::fread(expr_file, stringsAsFactors = FALSE)
    )
  }
}

#' Load all subgroups for a cohort
#' 
load_all_subgroups <- function(cohort_name,
                               control_type = c("strict", "loose"),
                               subgroups = c("all", "control", "ad", "pd", "ftd", "mci")) {
  
  control_type <- match.arg(control_type)
  
  result <- list()
  for (sg in subgroups) {
    data <- load_cohort(cohort_name, sg, control_type)
    if (!is.null(data)) {
      result[[sg]] <- data
    }
  }
  
  result
}

#' Get diagnosis column name based on control type
#' 
get_diagnosis_column <- function(control_type = c("strict", "loose")) {
  control_type <- match.arg(control_type)
  if (control_type == "loose") {
    "Diagnosis_Loose"
  } else {
    "Diagnosis_Strict"
  }
}

# UTILITY FUNCTIONS

#' Check if a cohort/subgroup combination exists
#' 
cohort_exists <- function(cohort_name, subgroup, control_type = "strict") {
  if (subgroup == "control") {
    data_dir <- get_cohort_dir(control_type)
  } else {
    data_dir <- get_shared_data_dir()
  }
  
  cohort_path <- file.path(data_dir, cohort_name, subgroup)
  dir.exists(cohort_path)
}

#' List available cohorts
#' 
list_available_cohorts <- function(control_type = "strict") {
  data_dir <- get_cohort_dir(control_type)
  
  cohorts <- c("first_encounter_csf", "first_encounter_plasma",
               "longitudinal_csf", "longitudinal_plasma", "csf_plasma_ratio")
  subgroups <- c("all", "control", "ad", "pd", "ftd", "als", "mci", "ci_no_disease")
  
  result <- expand.grid(cohort = cohorts, subgroup = subgroups, stringsAsFactors = FALSE)
  result$exists <- mapply(cohort_exists, result$cohort, result$subgroup, control_type)
  result$n_samples <- NA_integer_
  
  # Get sample counts for existing cohorts
  for (i in which(result$exists)) {
    data <- load_cohort(result$cohort[i], result$subgroup[i], control_type, "csv")
    if (!is.null(data)) {
      result$n_samples[i] <- nrow(data$meta)
    }
  }
  
  result[result$exists, ]
}

# LEGACY COMPATIBILITY

#' Legacy function for backward compatibility
#' 
load_cohort_data_legacy <- function(cohort_path, subgroup = "all") {
  meta_file <- file.path(cohort_path, subgroup, 
                         paste0(basename(cohort_path), "_", subgroup, "_meta.csv"))
  expr_file <- file.path(cohort_path, subgroup,
                         paste0(basename(cohort_path), "_", subgroup, "_expr.csv"))
  
  if (!file.exists(meta_file) || !file.exists(expr_file)) {
    return(NULL)
  }
  
  list(
    meta = data.table::fread(meta_file, stringsAsFactors = FALSE),
    expr = data.table::fread(expr_file, stringsAsFactors = FALSE)
  )
}

cat("GNPC Data Paths module loaded.\n")
cat("Use load_cohort() to load data from the deduplicated structure.\n")
