# Supplementary Demographics Tables — gtsummary + flextable + officer → .docx
# Produces:
#   Supplementary Table 1 – Main Cohort Demographics (7 cohorts)
#   Supplementary Table 2 – Analysis Subset Demographics (12 subsets)

# Load required libraries
library(dplyr)
library(tidyr)
library(readr)
library(data.table)
library(gtsummary)
library(flextable)
library(officer)
library(pagedown)   # for chrome_print() → PDF

# PATHS

DATA_DIR   <- file.path(Sys.getenv("THROMBO_ROOT", here::here()), "Data")
OUTPUT_DIR <- file.path(Sys.getenv("THROMBO_ROOT", here::here()), "Results/Tables/Supplementary")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# UTILITY FUNCTIONS

# Apply consistent manuscript-quality styling to a flextable
style_demographics_table <- function(ft) {
  ft %>%
    theme_booktabs() %>%
    font(fontname = "Helvetica", part = "all") %>%
    fontsize(size = 9, part = "body") %>%
    fontsize(size = 10, part = "header") %>%
    bold(part = "header") %>%
    align(align = "center", part = "header") %>%
    align(j = 1, align = "left", part = "body") %>%
    align(j = -1, align = "center", part = "body") %>%
    padding(padding.top = 2, padding.bottom = 2, part = "all") %>%
    bg(i = seq(2, nrow_part(ft, part = "body"), by = 2), bg = "#F7F7F7", part = "body") %>%
    autofit(add_w = 0.15, add_h = 0.05)
}

# Function to clean column names
clean_column_names <- function(data) {
  col_names <- colnames(data)
  col_names <- gsub("\\.+", ".", col_names)
  col_names <- gsub("\\.$", "", col_names)
  col_names <- gsub("^\\.+", "", col_names)
  col_names <- gsub("Ã±", "_", col_names)
  col_names <- gsub("Ã²", "beta", col_names)
  col_names <- gsub("AÃÃ¢¤", "Abeta", col_names)
  col_names <- gsub("AÃ²", "Abeta", col_names)
  col_names <- gsub("ÃµU", "uU", col_names)
  col_names <- gsub("[^A-Za-z0-9._]", "_", col_names)
  col_names <- gsub("_+", "_", col_names)
  col_names <- gsub("_$", "", col_names)
  col_names <- gsub("^_", "", col_names)
  colnames(data) <- col_names
  return(data)
}

# Resolve first matching column name from a list of candidates
find_col <- function(data, candidates) {
  for (col in candidates) {
    if (col %in% names(data)) return(col)
  }
  return(NULL)
}

# Convert GNPC -1 values to NA for specified columns
gnpc_clean_neg1 <- function(data, cols) {
  for (col in cols) {
    if (col %in% names(data)) {
      data[[col]][data[[col]] == -1] <- NA
    }
  }
  return(data)
}

# SUPPLEMENTARY TABLE 1 — MAIN COHORT DEMOGRAPHICS

cat("\n=== Building Supplementary Table 1: Main Cohort Demographics ===\n")

# Load and harmonize each cohort into a common schema
# Columns: Cohort, Age, Female, APOE4_pos, Education, MMSE, CDRSB, TRAILB,
#           Diabetes, Hypertension, Hyperlipidemia, Stroke, Depression,
#           Cancer, CHF, MI, Afib,
#           Glucose, HbA1c, Insulin, TotalCholesterol, Triglycerides,
#           HDL, LDL, hsCRP, CholHDL_Ratio, NonHDL_Cholesterol

harmonize_main_cohort <- function(data, cohort_label, is_gnpc = FALSE) {
  data <- clean_column_names(data)

  # Age
  age_col <- find_col(data, c("Age", "age_at_visit", "AGE_AT_SOMALOGIC"))
  age <- if (!is.null(age_col)) as.numeric(data[[age_col]]) else rep(NA_real_, nrow(data))

  # Sex → Female (binary 0/1)
  if ("Female" %in% names(data)) {
    female <- as.numeric(data$Female)
  } else if ("PTGENDER" %in% names(data)) {
    female <- ifelse(data$PTGENDER == "Female", 1, 0)
  } else if ("sex" %in% names(data) && is_gnpc) {
    sex_raw <- as.numeric(data$sex)
    sex_raw[sex_raw == -1] <- NA
    female <- ifelse(sex_raw == 2, 1, 0)
  } else {
    female <- rep(NA_real_, nrow(data))
  }

  # APOE4+ (binary 0/1)
  if ("apoe_gene_group" %in% names(data)) {
    apoe4 <- ifelse(as.numeric(data$apoe_gene_group) > 1, 1, 0)
  } else if ("APOE4" %in% names(data)) {
    apoe4 <- ifelse(as.numeric(data$APOE4) > 0, 1, 0)
  } else if ("variant" %in% names(data) && is_gnpc) {
    v <- data$variant
    v[v == -1 | is.na(v)] <- NA
    apoe4 <- ifelse(grepl("4", as.character(v)), 1, 0)
    apoe4[is.na(v)] <- NA
  } else {
    apoe4 <- rep(NA_real_, nrow(data))
  }

  # Education
  edu_col <- find_col(data, c("years_of_education", "PTEDUCAT", "education"))
  edu <- if (!is.null(edu_col)) as.numeric(data[[edu_col]]) else rep(NA_real_, nrow(data))

  # MMSE / cognitive test score
  mmse_col <- find_col(data, c("mini_mental_state_exam_total", "MMSE", "MMSETot", "cognitive_test_score"))
  mmse <- if (!is.null(mmse_col)) as.numeric(data[[mmse_col]]) else rep(NA_real_, nrow(data))

  # CDR-SB
  cdr_col <- find_col(data, c("clinical_dementia_rating_box_score", "CDRSB", "cdr"))
  cdrsb <- if (!is.null(cdr_col)) as.numeric(data[[cdr_col]]) else rep(NA_real_, nrow(data))

  # Trail Making B
  trail_col <- find_col(data, c("trail_making_test_b_score", "TRABSCOR"))
  trailb <- if (!is.null(trail_col)) as.numeric(data[[trail_col]]) else rep(NA_real_, nrow(data))

  # Medical history (binary)
  med_cols_map <- list(
    Diabetes = "diabetes", Hypertension = "hypertension",
    Hyperlipidemia = c("hyperlipidaemia", "hyperlipidemia"),
    Stroke = "stroke", Depression = "depression",
    Cancer = "cancer", CHF = "chf", MI = "mi", Afib = "afib"
  )
  med_list <- list()
  for (cond in names(med_cols_map)) {
    mc <- find_col(data, med_cols_map[[cond]])
    if (!is.null(mc)) {
      vals <- as.numeric(data[[mc]])
      if (is_gnpc) vals[vals == -1] <- NA
      med_list[[cond]] <- factor(vals, levels = c(0, 1), labels = c("No", "Yes"))
    } else {
      med_list[[cond]] <- factor(rep(NA, nrow(data)), levels = c("No", "Yes"))
    }
  }

  # Metabolic measures (UCSF only typically)
  metab_map <- list(
    Glucose = "glucose_mg_dl", HbA1c = "hemoglobin_a1c_percent",
    Insulin = "insulin_uu_ml", TotalCholesterol = "total_cholesterol_mg_dl",
    Triglycerides = "triglycerides_mg_dl", HDL = "hdl_cholesterol_mg_dl",
    LDL = "ldl_cholesterol_mg_dl", hsCRP = "high_sensitivity_crp_mg_l",
    CholHDL_Ratio = "cholesterol_hdl_ratio", NonHDL_Cholesterol = "non_hdl_cholesterol"
  )
  metab_list <- list()
  for (m in names(metab_map)) {
    mc <- find_col(data, metab_map[[m]])
    metab_list[[m]] <- if (!is.null(mc)) as.numeric(data[[mc]]) else rep(NA_real_, nrow(data))
  }

  # Assemble
  out <- tibble(
    Cohort     = cohort_label,
    Age        = age,
    Female     = factor(female, levels = c(0, 1), labels = c("Male", "Female")),
    APOE4      = factor(apoe4, levels = c(0, 1), labels = c("No", "Yes")),
    Education  = edu,
    MMSE       = mmse,
    CDRSB      = cdrsb,
    TRAILB     = trailb
  )
  for (cond in names(med_list)) out[[cond]] <- med_list[[cond]]
  for (m in names(metab_list)) out[[m]] <- metab_list[[m]]

  # Clean GNPC -1 from numeric columns
  if (is_gnpc) {
    num_cols <- c("Age", "Education", "MMSE", "CDRSB", "TRAILB")
    for (nc in num_cols) {
      out[[nc]][out[[nc]] == -1] <- NA
    }
  }

  return(out)
}

# Load raw data
cat("  Loading cohort data...\n")
ucsf_typical  <- read.csv(file.path(DATA_DIR, "Misc/Demographics/CSF_Somalogic7k_Typical_UCSF_meta.csv"), stringsAsFactors = FALSE)
washu_typical <- read.csv(file.path(DATA_DIR, "Misc/Demographics/CSF_Somalogic7k_Typical_WashU_meta.csv"), stringsAsFactors = FALSE)
adni_typical  <- read.csv(file.path(DATA_DIR, "Misc/Demographics/CSF_Somalogic7k_Typical_ADNI_meta.csv"), stringsAsFactors = FALSE)
gnpc_controls <- read.csv(file.path(DATA_DIR, "GNPC/cohorts_strict/first_encounter_csf/control/first_encounter_csf_control_meta.csv"), stringsAsFactors = FALSE)
washu_amyloid <- read.csv(file.path(DATA_DIR, "Misc/Demographics/CSF_Somalogic7k_Amyloid_WashU_meta.csv"), stringsAsFactors = FALSE)
adni_amyloid  <- read.csv(file.path(DATA_DIR, "Misc/Demographics/CSF_Somalogic7k_Amyloid_ADNI_meta.csv"), stringsAsFactors = FALSE)
gnpc_amyloid  <- read.csv(file.path(DATA_DIR, "GNPC/cohorts_strict/first_encounter_csf/ad/first_encounter_csf_ad_meta.csv"), stringsAsFactors = FALSE)

# Harmonize and stack
cat("  Harmonizing columns...\n")
main_df <- bind_rows(
  harmonize_main_cohort(ucsf_typical,  "UCSF Typical"),
  harmonize_main_cohort(washu_typical, "WashU Typical"),
  harmonize_main_cohort(adni_typical,  "ADNI Typical"),
  harmonize_main_cohort(gnpc_controls, "GNPC Controls", is_gnpc = TRUE),
  harmonize_main_cohort(washu_amyloid, "WashU Amyloid"),
  harmonize_main_cohort(adni_amyloid,  "ADNI Amyloid"),
  harmonize_main_cohort(gnpc_amyloid,  "GNPC Amyloid", is_gnpc = TRUE)
)

# Set cohort ordering
main_df$Cohort <- factor(main_df$Cohort, levels = c(
  "UCSF Typical", "WashU Typical", "ADNI Typical", "GNPC Controls",
  "WashU Amyloid", "ADNI Amyloid", "GNPC Amyloid"
))

# Identify which variables are all-NA across all cohorts (drop them)
drop_all_na <- function(df, exclude_cols = "Cohort") {
  keep <- sapply(names(df), function(col) {
    if (col %in% exclude_cols) return(TRUE)
    !all(is.na(df[[col]]))
  })
  df[, keep, drop = FALSE]
}
main_df <- drop_all_na(main_df)

# Build gtsummary Table 1
cat("  Building gtsummary table...\n")
tbl1 <- main_df %>%
  tbl_summary(
    by = Cohort,
    type = list(
      where(is.numeric) ~ "continuous",
      where(is.factor) ~ "categorical"
    ),
    statistic = list(
      all_continuous() ~ "{mean} ± {sd}",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      all_continuous() ~ 1,
      all_categorical() ~ c(0, 1)
    ),
    missing = "ifany",
    missing_text = "Missing"
  ) %>%
  bold_labels() %>%
  modify_caption("**Supplementary Table 1.** Demographics of Main Cohorts") %>%
  modify_spanning_header(
    c(stat_1, stat_2, stat_3, stat_4) ~ "**Typical Aging Cohorts**",
    c(stat_5, stat_6, stat_7) ~ "**Amyloid Cohorts**"
  )

tbl1_ft <- tbl1 %>%
  as_flex_table() %>%
  style_demographics_table() %>%
  set_caption(
    caption = as_paragraph(
      as_chunk("Supplementary Table 1. ", props = fp_text(bold = TRUE, font.size = 11, font.family = "Helvetica")),
      as_chunk("Demographics of typical aging and amyloid cohorts.", props = fp_text(font.size = 11, font.family = "Helvetica"))
    )
  ) %>%
  add_footer_lines("Values are mean \u00b1 SD for continuous variables and n (%) for categorical variables. APOE4 = apolipoprotein E \u03b54 carrier status; MMSE = Mini-Mental State Examination; CDR-SB = Clinical Dementia Rating Sum of Boxes.")
cat("  Table 1 complete.\n")

# SUPPLEMENTARY TABLE 2 — ANALYSIS SUBSET DEMOGRAPHICS

cat("\n=== Building Supplementary Table 2: Analysis Subset Demographics ===\n")

# Helper: load ADNI combined meta (typical + amyloid)
load_adni_combined_meta <- function() {
  amyloid_meta <- read.csv(file.path(DATA_DIR, "Meta/Spreadsheet/CSF_Somalogic7k_ADNI_Amyloid_meta.csv"), stringsAsFactors = FALSE)
  typical_meta <- read.csv(file.path(DATA_DIR, "Meta/Spreadsheet/CSF_Somalogic7k_ADNI_Typical_meta.csv"), stringsAsFactors = FALSE)
  amyloid_meta <- clean_column_names(amyloid_meta)
  typical_meta <- clean_column_names(typical_meta)
  amyloid_meta$Cohort <- "Amyloid+"
  typical_meta$Cohort <- "Control"
  cohort_meta <- rbind(amyloid_meta, typical_meta)
  numeric_cols <- c("AGE_AT_SOMALOGIC", "PTEDUCAT", "APOE4", "ADAS13", "MMSE", "CDRSB")
  for (col in numeric_cols) {
    if (col %in% names(cohort_meta)) cohort_meta[[col]] <- as.numeric(cohort_meta[[col]])
  }
  cohort_meta$RID <- as.character(cohort_meta$RID)
  cohort_meta$Female <- ifelse(cohort_meta$PTGENDER == "Female", 1, 0)
  return(cohort_meta)
}

# Harmonize an ADNI subset into the common schema for Table 2
harmonize_adni_subset <- function(meta, subset_label) {
  tibble(
    Subset    = subset_label,
    Age       = as.numeric(meta$AGE_AT_SOMALOGIC),
    Female    = factor(meta$Female, levels = c(0, 1), labels = c("Male", "Female")),
    APOE4     = factor(ifelse(as.numeric(meta$APOE4) > 0, 1, 0), levels = c(0, 1), labels = c("No", "Yes")),
    Education = as.numeric(meta$PTEDUCAT),
    MMSE      = as.numeric(meta$MMSE),
    CDRSB     = as.numeric(meta$CDRSB),
    ADAS13    = if ("ADAS13" %in% names(meta)) as.numeric(meta$ADAS13) else NA_real_
  )
}

# Harmonize a GNPC subset into the common schema for Table 2
harmonize_gnpc_subset <- function(data, subset_label) {
  data <- clean_column_names(data)
  # Clean -1 → NA
  for (col in c("age_at_visit", "sex", "years_of_education", "cognitive_test_score", "cdr", "variant",
                "stroke", "hypertension", "diabetes", "depression")) {
    if (col %in% names(data)) data[[col]][data[[col]] == -1] <- NA
  }

  # Sex
  sex_raw <- as.numeric(data$sex)
  female <- ifelse(sex_raw == 2, 1, 0)

  # APOE4
  if ("variant" %in% names(data)) {
    v <- data$variant
    v[is.na(v)] <- NA
    apoe4 <- ifelse(grepl("4", as.character(v)), 1, 0)
    apoe4[is.na(v)] <- NA
  } else {
    apoe4 <- rep(NA_real_, nrow(data))
  }

  # Stroke / hypertension
  stroke <- if ("stroke" %in% names(data)) {
    factor(data$stroke, levels = c(0, 1), labels = c("No", "Yes"))
  } else {
    factor(rep(NA, nrow(data)), levels = c("No", "Yes"))
  }
  hypertension <- if ("hypertension" %in% names(data)) {
    factor(data$hypertension, levels = c(0, 1), labels = c("No", "Yes"))
  } else {
    factor(rep(NA, nrow(data)), levels = c("No", "Yes"))
  }

  tibble(
    Subset       = subset_label,
    Age          = as.numeric(data$age_at_visit),
    Female       = factor(female, levels = c(0, 1), labels = c("Male", "Female")),
    APOE4        = factor(apoe4, levels = c(0, 1), labels = c("No", "Yes")),
    Education    = as.numeric(data$years_of_education),
    MMSE         = as.numeric(data$cognitive_test_score),
    CDRSB        = as.numeric(data$cdr),
    ADAS13       = NA_real_,
    Stroke       = stroke,
    Hypertension = hypertension
  )
}

# Build each subset
subsets_list <- list()

# (a) UCSF DTI / FA subset
cat("  (a) UCSF DTI/FA...\n")
tryCatch({
  ucsf <- read.csv(file.path(DATA_DIR, "Misc/Demographics/CSF_Somalogic7k_Typical_UCSF_meta.csv"), stringsAsFactors = FALSE)
  ucsf <- clean_column_names(ucsf)
  fa_cols <- grep("^FA", names(ucsf), value = TRUE)
  if (length(fa_cols) > 0) {
    has_fa <- apply(ucsf[, fa_cols, drop = FALSE], 1, function(x) any(!is.na(x)))
    ucsf_dti <- ucsf[has_fa, ]
  } else {
    cat("    NOTE: FA columns not in meta file; using full UCSF as placeholder.\n")
    ucsf_dti <- ucsf
  }
  subsets_list[["UCSF DTI/FA"]] <- harmonize_main_cohort(ucsf_dti, "UCSF DTI/FA") %>%
    select(Age, Female, APOE4, Education, MMSE, CDRSB) %>%
    mutate(Subset = "UCSF DTI/FA", .before = 1)
}, error = function(e) cat("    ERROR:", e$message, "\n"))

# (b) ADNI Longitudinal TAU PET
cat("  (b) ADNI Long. TAU PET...\n")
tryCatch({
  cohort_meta <- load_adni_combined_meta()
  berkeley <- read.csv(file.path(DATA_DIR, "Misc/ADNI/UCBERKELEY_TAU_6MM_02Dec2025.csv"), stringsAsFactors = FALSE)
  berkeley <- clean_column_names(berkeley)
  berkeley$RID <- as.character(berkeley$RID)
  berkeley <- berkeley[berkeley$TRACER == "FTP", ]
  berkeley_counts <- as.data.frame(table(berkeley$RID))
  names(berkeley_counts) <- c("RID", "N_Scans")
  long_rids <- berkeley_counts$RID[berkeley_counts$N_Scans >= 2]
  tau_long_meta <- cohort_meta[cohort_meta$RID %in% long_rids, ]
  subsets_list[["ADNI Long. TAU PET"]] <- harmonize_adni_subset(tau_long_meta, "ADNI Long. TAU PET")
}, error = function(e) cat("    ERROR:", e$message, "\n"))

# (c) ADNI TAU PET Baseline
cat("  (c) ADNI TAU PET Baseline...\n")
tryCatch({
  cohort_meta <- load_adni_combined_meta()
  berkeley <- read.csv(file.path(DATA_DIR, "Misc/ADNI/UCBERKELEY_TAU_6MM_02Dec2025.csv"), stringsAsFactors = FALSE)
  berkeley <- clean_column_names(berkeley)
  berkeley$RID <- as.character(berkeley$RID)
  berkeley <- berkeley[berkeley$TRACER == "FTP", ]
  berkeley <- berkeley[order(berkeley$RID, berkeley$SCANDATE), ]
  berkeley_first <- berkeley[!duplicated(berkeley$RID), ]
  tau_meta <- cohort_meta[cohort_meta$RID %in% berkeley_first$RID, ]
  subsets_list[["ADNI TAU Baseline"]] <- harmonize_adni_subset(tau_meta, "ADNI TAU Baseline")
}, error = function(e) cat("    ERROR:", e$message, "\n"))

# (d) ADNI WMH / Amyloid PET cross-sectional
cat("  (d) ADNI WMH/Amy PET...\n")
tryCatch({
  cohort_meta <- load_adni_combined_meta()
  wmh <- read.csv(file.path(DATA_DIR, "Misc/ADNI/ADSP_PHC_FLAIR_03Dec2025.csv"), stringsAsFactors = FALSE)
  wmh <- clean_column_names(wmh)
  wmh$RID <- as.character(wmh$RID)
  wmh <- wmh[!is.na(wmh$PHC_WMHVOL_Harmonized), ]
  wmh <- wmh[order(wmh$RID, wmh$PHC_SCANDATE), ]
  wmh_first <- wmh[!duplicated(wmh$RID), ]
  amyloid_pet <- read.csv(file.path(DATA_DIR, "Misc/ADNI/CSF_Somalogic7k_Typical_ADNI_amyloid_pet.csv"), stringsAsFactors = FALSE)
  amyloid_pet <- clean_column_names(amyloid_pet)
  amyloid_pet$RID <- as.character(amyloid_pet$RID)
  amyloid_pet <- amyloid_pet[!is.na(amyloid_pet$PHC_CENTILOIDS), ]
  amyloid_pet <- amyloid_pet[order(amyloid_pet$RID, amyloid_pet$PHC_SCANDATE), ]
  amyloid_pet_first <- amyloid_pet[!duplicated(amyloid_pet$RID), ]
  combined_rids <- unique(c(wmh_first$RID, amyloid_pet_first$RID))
  combined_meta <- cohort_meta[cohort_meta$RID %in% combined_rids, ]
  subsets_list[["ADNI WMH/Amy PET"]] <- harmonize_adni_subset(combined_meta, "ADNI WMH/Amy PET")
}, error = function(e) cat("    ERROR:", e$message, "\n"))

# (e) ADNI CSF pTau Longitudinal
cat("  (e) ADNI CSF pTau Long...\n")
tryCatch({
  cohort_meta <- load_adni_combined_meta()
  csf_long <- read.csv(file.path(DATA_DIR, "Misc/ADNI/CSF_Somalogic7k_Typical_ADNI_AD_biomarkers.csv"), stringsAsFactors = FALSE)
  csf_long <- clean_column_names(csf_long)
  csf_long$RID <- as.character(csf_long$RID)
  csf_long <- csf_long[!is.na(csf_long$PTAU) & !is.na(csf_long$DRAWDTE), ]
  csf_long$BIO_DATE <- as.Date(csf_long$DRAWDTE)
  csf_long <- csf_long[order(csf_long$RID, csf_long$BIO_DATE), ]
  ptau_rate_data <- do.call(rbind, lapply(split(csf_long, csf_long$RID), function(df) {
    if (nrow(df) < 2) return(NULL)
    years <- as.numeric(difftime(max(df$BIO_DATE), min(df$BIO_DATE), units = "days")) / 365.25
    if (years < 0.5) return(NULL)
    data.frame(RID = df$RID[1], stringsAsFactors = FALSE)
  }))
  if (!is.null(ptau_rate_data)) {
    ptau_meta <- cohort_meta[cohort_meta$RID %in% ptau_rate_data$RID, ]
    subsets_list[["ADNI CSF pTau Long."]] <- harmonize_adni_subset(ptau_meta, "ADNI CSF pTau Long.")
  }
}, error = function(e) cat("    ERROR:", e$message, "\n"))

# (f) ADNI Amyloid PET Longitudinal
cat("  (f) ADNI Amy PET Long...\n")
tryCatch({
  cohort_meta <- load_adni_combined_meta()
  amyloid_long <- read.csv(file.path(DATA_DIR, "Misc/ADNI/CSF_Somalogic7k_Typical_ADNI_amyloid_pet.csv"), stringsAsFactors = FALSE)
  amyloid_long <- clean_column_names(amyloid_long)
  amyloid_long$RID <- as.character(amyloid_long$RID)
  amyloid_long <- amyloid_long[!is.na(amyloid_long$PHC_CENTILOIDS), ]
  amyloid_long$AMYLOID_DATE <- as.Date(amyloid_long$PHC_SCANDATE)
  amyloid_long <- amyloid_long[order(amyloid_long$RID, amyloid_long$AMYLOID_DATE), ]
  amy_rate_data <- do.call(rbind, lapply(split(amyloid_long, amyloid_long$RID), function(df) {
    if (nrow(df) < 2) return(NULL)
    years <- as.numeric(difftime(max(df$AMYLOID_DATE), min(df$AMYLOID_DATE), units = "days")) / 365.25
    if (years < 0.5) return(NULL)
    data.frame(RID = df$RID[1], stringsAsFactors = FALSE)
  }))
  if (!is.null(amy_rate_data)) {
    amy_rate_data <- amy_rate_data[amy_rate_data$RID %in% cohort_meta$RID, , drop = FALSE]
    amy_meta <- cohort_meta[cohort_meta$RID %in% amy_rate_data$RID, ]
    subsets_list[["ADNI Amy PET Long."]] <- harmonize_adni_subset(amy_meta, "ADNI Amy PET Long.")
  }
}, error = function(e) cat("    ERROR:", e$message, "\n"))

# (g) ADNI ADAS-13 Cognitive
cat("  (g) ADNI ADAS-13...\n")
tryCatch({
  cohort_meta <- load_adni_combined_meta()
  berkeley <- read.csv(file.path(DATA_DIR, "Misc/ADNI/UCBERKELEY_TAU_6MM_02Dec2025.csv"), stringsAsFactors = FALSE)
  berkeley <- clean_column_names(berkeley)
  berkeley$RID <- as.character(berkeley$RID)
  berkeley <- berkeley[berkeley$TRACER == "FTP", ]
  berkeley <- berkeley[order(berkeley$RID, berkeley$SCANDATE), ]
  berkeley_first <- berkeley[!duplicated(berkeley$RID), ]
  tau_meta <- cohort_meta[cohort_meta$RID %in% berkeley_first$RID, ]
  adas_meta <- tau_meta[tau_meta$Cohort == "Amyloid+" & !is.na(tau_meta$ADAS13) & !is.na(tau_meta$PTEDUCAT), ]
  subsets_list[["ADNI ADAS-13"]] <- harmonize_adni_subset(adas_meta, "ADNI ADAS-13")
}, error = function(e) cat("    ERROR:", e$message, "\n"))

# (h) GNPC First Encounter CSF (All Dx)
cat("  (h) GNPC CSF All Dx...\n")
tryCatch({
  gnpc_all <- read.csv(file.path(DATA_DIR, "GNPC/cohorts_strict/first_encounter_csf/all/first_encounter_csf_all_meta.csv"), stringsAsFactors = FALSE)
  subsets_list[["GNPC CSF All Dx"]] <- harmonize_gnpc_subset(gnpc_all, "GNPC CSF All Dx")
}, error = function(e) cat("    ERROR:", e$message, "\n"))

# (i) GNPC Longitudinal PD
cat("  (i) GNPC Long. PD...\n")
tryCatch({
  gnpc_pd <- read.csv(file.path(DATA_DIR, "GNPC/cohorts_strict/longitudinal_csf/pd/longitudinal_csf_pd_meta.csv"), stringsAsFactors = FALSE)
  gnpc_pd <- clean_column_names(gnpc_pd)
  gnpc_pd <- gnpc_pd[order(gnpc_pd$person_id, gnpc_pd$visit), ]
  gnpc_baseline <- gnpc_pd[!duplicated(gnpc_pd$person_id), ]
  subsets_list[["GNPC Long. PD"]] <- harmonize_gnpc_subset(gnpc_baseline, "GNPC Long. PD")
}, error = function(e) cat("    ERROR:", e$message, "\n"))

# (j) GNPC Mass Spectrometry Replication
cat("  (j) GNPC Mass Spec...\n")
tryCatch({
  ms_data_file <- file.path(DATA_DIR, "GNPC/raw/MassSpecV1_anonymized.csv")
  clinical_file <- file.path(DATA_DIR, "GNPC/raw/ClinicalV1_anonymized.csv")
  if (file.exists(ms_data_file) && file.exists(clinical_file)) {
    ms_data <- fread(ms_data_file)
    clinical <- fread(clinical_file)
    colnames(ms_data) <- tolower(colnames(ms_data))
    ms_clinical <- merge(ms_data, clinical, by = "sample_id", all.x = TRUE)
    ms_clinical$age <- as.numeric(ms_clinical$age_at_visit)
    ms_clinical <- ms_clinical[ms_clinical$age >= 37 & !is.na(ms_clinical$age), ]
    # Assign diagnosis
    plasma_all_file <- file.path(DATA_DIR, "GNPC/cohorts_strict/first_encounter_plasma/all/first_encounter_plasma_all_meta.csv")
    if (file.exists(plasma_all_file)) {
      plasma_meta <- fread(plasma_all_file)
      plasma_diagnosis <- unique(plasma_meta[, .(sample_id, plasma_diag = Diagnosis_Loose)])
      ms_clinical <- merge(ms_clinical, plasma_diagnosis, by = "sample_id", all.x = TRUE)
    } else {
      ms_clinical$plasma_diag <- NA_character_
    }
    MMSE_CUTOFF <- 24
    ms_clinical$cog_normal <- ms_clinical$cognitive_test_score >= MMSE_CUTOFF
    ms_clinical$diagnosis <- ifelse(!is.na(ms_clinical$plasma_diag), ms_clinical$plasma_diag,
      ifelse(ms_clinical$ad == 1, "AD",
      ifelse(ms_clinical$pd == 1, "PD",
      ifelse(ms_clinical$ftd == 1, "FTD",
      ifelse(ms_clinical$mci_sci == 1, "MCI",
      ifelse(ms_clinical$cog_normal == TRUE, "Control", "Other"))))))
    ms_controls <- as.data.frame(ms_clinical[ms_clinical$diagnosis == "Control", ])
    # Harmonize manually since column names differ
    sex_raw <- as.numeric(ms_controls$sex)
    sex_raw[sex_raw == -1] <- NA
    female <- ifelse(sex_raw == 2, 1, 0)
    stroke_raw <- as.numeric(ms_controls$stroke)
    stroke_raw[stroke_raw == -1] <- NA
    htn_raw <- as.numeric(ms_controls$hypertension)
    htn_raw[htn_raw == -1] <- NA
    subsets_list[["GNPC Mass Spec"]] <- tibble(
      Subset       = "GNPC Mass Spec",
      Age          = ms_controls$age,
      Female       = factor(female, levels = c(0, 1), labels = c("Male", "Female")),
      APOE4        = factor(rep(NA, nrow(ms_controls)), levels = c("No", "Yes")),
      Education    = NA_real_,
      MMSE         = as.numeric(ms_controls$cognitive_test_score),
      CDRSB        = NA_real_,
      ADAS13       = NA_real_,
      Stroke       = factor(stroke_raw, levels = c(0, 1), labels = c("No", "Yes")),
      Hypertension = factor(htn_raw, levels = c(0, 1), labels = c("No", "Yes"))
    )
  } else {
    cat("    Mass spec data files not found.\n")
  }
}, error = function(e) cat("    ERROR:", e$message, "\n"))

# (k) GNPC Plasma First Encounter
cat("  (k) GNPC Plasma...\n")
tryCatch({
  gnpc_plasma <- read.csv(file.path(DATA_DIR, "GNPC/cohorts_strict/first_encounter_plasma/all/first_encounter_plasma_all_meta.csv"), stringsAsFactors = FALSE)
  subsets_list[["GNPC Plasma"]] <- harmonize_gnpc_subset(gnpc_plasma, "GNPC Plasma")
}, error = function(e) cat("    ERROR:", e$message, "\n"))

# (l) GNPC CSF:Plasma Ratio
cat("  (l) GNPC CSF:Plasma...\n")
tryCatch({
  gnpc_ratio <- read.csv(file.path(DATA_DIR, "GNPC/cohorts_strict/csf_plasma_ratio/all/csf_plasma_ratio_all_meta.csv"), stringsAsFactors = FALSE)
  subsets_list[["GNPC CSF:Plasma"]] <- harmonize_gnpc_subset(gnpc_ratio, "GNPC CSF:Plasma")
}, error = function(e) cat("    ERROR:", e$message, "\n"))

# Combine all subsets into one stacked data frame
cat("  Combining subsets...\n")

# Find the union of all column names across subsets
all_cols <- unique(unlist(lapply(subsets_list, names)))

# Pad each subset with missing columns so bind_rows works cleanly
pad_subset <- function(df, all_cols) {
  for (col in setdiff(all_cols, names(df))) {
    # Determine type from other subsets
    if (col %in% c("Stroke", "Hypertension", "Diabetes", "Depression")) {
      df[[col]] <- factor(rep(NA, nrow(df)), levels = c("No", "Yes"))
    } else if (col %in% c("Age", "Education", "MMSE", "CDRSB", "ADAS13")) {
      df[[col]] <- NA_real_
    } else if (col %in% c("Female", "APOE4")) {
      if (is.factor(df[[col]])) next  # already exists
      df[[col]] <- factor(rep(NA, nrow(df)), levels = levels(df[[col]]))
    } else {
      df[[col]] <- NA
    }
  }
  df
}

subsets_list <- lapply(subsets_list, pad_subset, all_cols = all_cols)
subsets_df <- bind_rows(subsets_list)

# Set subset ordering
subsets_df$Subset <- factor(subsets_df$Subset, levels = unique(subsets_df$Subset))

# Drop columns that are entirely NA
subsets_df <- drop_all_na(subsets_df, exclude_cols = "Subset")

# Build gtsummary Table 2
cat("  Building gtsummary table...\n")

# Determine which columns are continuous vs categorical
cont_cols <- names(subsets_df)[sapply(subsets_df, is.numeric)]
cat_cols <- names(subsets_df)[sapply(subsets_df, is.factor) & names(subsets_df) != "Subset"]

tbl2 <- subsets_df %>%
  tbl_summary(
    by = Subset,
    type = list(
      all_of(cont_cols) ~ "continuous",
      all_of(cat_cols) ~ "categorical"
    ),
    statistic = list(
      all_continuous() ~ "{mean} ± {sd}",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      all_continuous() ~ 1,
      all_categorical() ~ c(0, 1)
    ),
    missing = "ifany",
    missing_text = "Missing"
  ) %>%
  bold_labels() %>%
  modify_caption("**Supplementary Table 2.** Demographics of Analysis Subsets")

tbl2_ft <- tbl2 %>%
  as_flex_table() %>%
  style_demographics_table() %>%
  set_caption(
    caption = as_paragraph(
      as_chunk("Supplementary Table 2. ", props = fp_text(bold = TRUE, font.size = 11, font.family = "Helvetica")),
      as_chunk("Demographics of analysis subsets.", props = fp_text(font.size = 11, font.family = "Helvetica"))
    )
  ) %>%
  add_footer_lines("Values are mean \u00b1 SD for continuous variables and n (%) for categorical variables. ADAS-13 = Alzheimer's Disease Assessment Scale-Cognitive Subscale; Long. = longitudinal; Amy = amyloid; Dx = diagnoses.")
cat("  Table 2 complete.\n")

# EXPORT: WORD DOCUMENTS (landscape for wide tables)

cat("\n=== Exporting Word documents ===\n")

# Combined document (landscape orientation for wide tables)
doc <- read_docx() %>%
  body_add_par("Supplementary Demographics Tables", style = "heading 1") %>%
  body_add_par(
    sprintf("Generated: %s", format(Sys.time(), "%B %d, %Y")),
    style = "Normal"
  ) %>%
  body_add_par("", style = "Normal") %>%
  body_add_par("Supplementary Table 1. Demographics of typical aging and amyloid cohorts.", style = "heading 2") %>%
  body_add_flextable(tbl1_ft) %>%
  body_end_section_landscape() %>%
  body_add_par("Supplementary Table 2. Demographics of analysis subsets.", style = "heading 2") %>%
  body_add_flextable(tbl2_ft) %>%
  body_end_section_landscape()

word_path <- file.path(OUTPUT_DIR, "Supplementary Table 1 and 2 - Demographics.docx")
print(doc, target = word_path)
cat("  Saved:", word_path, "\n")

# Individual Table 1
doc1 <- read_docx() %>%
  body_add_par("Supplementary Table 1. Demographics of typical aging and amyloid cohorts.", style = "heading 2") %>%
  body_add_flextable(tbl1_ft) %>%
  body_end_section_landscape()
word_path1 <- file.path(OUTPUT_DIR, "Supplementary Table 1 - Main Demographics.docx")
print(doc1, target = word_path1)
cat("  Saved:", word_path1, "\n")

# Individual Table 2
doc2 <- read_docx() %>%
  body_add_par("Supplementary Table 2. Demographics of analysis subsets.", style = "heading 2") %>%
  body_add_flextable(tbl2_ft) %>%
  body_end_section_landscape()
word_path2 <- file.path(OUTPUT_DIR, "Supplementary Table 2 - Analysis Subset Demographics.docx")
print(doc2, target = word_path2)
cat("  Saved:", word_path2, "\n")

# EXPORT: PDF (via save_as_image)

cat("\n=== Exporting PDF files ===\n")

# Helper: flextable → HTML → PDF via pagedown::chrome_print
export_flextable_pdf <- function(ft, pdf_path) {
  html_tmp <- tempfile(fileext = ".html")
  save_as_html(ft, path = html_tmp)
  chrome_print(html_tmp, output = pdf_path, extra_args = c("--no-sandbox", "--disable-gpu"))
  unlink(html_tmp)
}

pdf_path1 <- file.path(OUTPUT_DIR, "Supplementary Table 1 - Main Demographics.pdf")
tryCatch({
  export_flextable_pdf(tbl1_ft, pdf_path1)
  cat("  Saved:", pdf_path1, "\n")
}, error = function(e) cat("  PDF export error (Table 1):", e$message, "\n"))

pdf_path2 <- file.path(OUTPUT_DIR, "Supplementary Table 2 - Analysis Subset Demographics.pdf")
tryCatch({
  export_flextable_pdf(tbl2_ft, pdf_path2)
  cat("  Saved:", pdf_path2, "\n")
}, error = function(e) cat("  PDF export error (Table 2):", e$message, "\n"))

cat("\n=== All demographics tables generated successfully ===\n")
