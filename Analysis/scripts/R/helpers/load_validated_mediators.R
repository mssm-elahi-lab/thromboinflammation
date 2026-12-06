# LOAD VALIDATED MEDIATORS
# Shared helper to load validated mediators from CSV for all R scripts
# Source: Generated from validated_mediators.pkl via export_mediators_to_csv.py

#' Load validated mediator genes from CSV
#' 
#' @export
load_validated_mediator_genes <- function() {
  # Path relative to Analysis/scripts/R/
  csv_path <- file.path(
    dirname(dirname(dirname(getwd()))),
    "Results", "mediation", "Data", "validated_mediators.csv"
  )
  
  # Try alternative paths if the first doesn't work
  if (!file.exists(csv_path)) {
    # Try from repo root
    csv_path <- "Results/mediation/Data/validated_mediators.csv"
  }
  
  if (!file.exists(csv_path)) {
    # Try absolute path on HPC
    csv_path <- file.path(Sys.getenv("THROMBO_ROOT", here::here()), "Results/mediation/Data/validated_mediators.csv")
  }
  
  if (!file.exists(csv_path)) {
    stop("validated_mediators.csv not found; run Analysis/scripts/helpers/python/mediation/export_mediators_to_csv.py")
  }
  
  mediators <- read.csv(csv_path, stringsAsFactors = FALSE)
  genes <- unique(toupper(mediators$gene))
  
  message(sprintf("Loaded %d unique validated mediator genes from CSV", length(genes)))
  return(genes)
}

#' Load validated mediators with SeqIds from CSV
#' 
#' @export
load_validated_mediators_full <- function() {
  csv_path <- file.path(
    dirname(dirname(dirname(getwd()))),
    "Results", "mediation", "Data", "validated_mediators.csv"
  )
  
  if (!file.exists(csv_path)) {
    csv_path <- "Results/mediation/Data/validated_mediators.csv"
  }
  
  if (!file.exists(csv_path)) {
    csv_path <- file.path(Sys.getenv("THROMBO_ROOT", here::here()), "Results/mediation/Data/validated_mediators.csv")
  }
  
  if (!file.exists(csv_path)) {
    stop("validated_mediators.csv not found; run Analysis/scripts/helpers/python/mediation/export_mediators_to_csv.py")
  }
  
  mediators <- read.csv(csv_path, stringsAsFactors = FALSE)
  mediators$gene <- toupper(mediators$gene)
  
  message(sprintf("Loaded %d mediators (%d unique genes) from CSV", 
                  nrow(mediators), length(unique(mediators$gene))))
  return(mediators)
}
