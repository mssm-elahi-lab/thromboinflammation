# GNPC Analysis Pipeline - Helper Functions
# This file contains shared helper functions for standardized reporting across
# all analysis scripts (05-15).
#
# Key Functions:
# - standardize_beta(): Calculate standardized beta coefficients
# - clogg_test(): Formal test for coefficient difference (Clogg et al., 1995)
# - run_linear_model_std(): Linear model with standardized betas
# - run_logistic_model_std(): Logistic model with standardized coefficients
# - create_forest_plot(): Standardized forest plot with std betas

# Required packages (should be loaded by calling script)
# library(tidyverse)
# library(broom)

# STANDARDIZED BETA COEFFICIENTS

#' Calculate standardized beta coefficient from unstandardized coefficient
#' 
#' Converts unstandardized regression coefficient to standardized (z-score) form.
#' Formula: beta_std = beta * (SD_x / SD_y)
#' 
standardize_beta <- function(beta, sd_x, sd_y) {
  if (is.na(sd_x) || is.na(sd_y) || sd_y == 0) return(NA_real_)
  return(beta * (sd_x / sd_y))
}

#' Calculate standardized beta and SE from model and data
#' 
get_standardized_coefs <- function(model, predictor, data) {
  # Get unstandardized coefficient
  coefs <- coef(summary(model))
  if (!predictor %in% rownames(coefs)) {
    return(list(beta_std = NA_real_, se_std = NA_real_))
  }
  
  beta <- coefs[predictor, "Estimate"]
  se <- coefs[predictor, "Std. Error"]
  
  # Get outcome variable name
  outcome <- as.character(formula(model)[[2]])
  
  # Calculate SDs
  sd_x <- sd(data[[predictor]], na.rm = TRUE)
  sd_y <- sd(data[[outcome]], na.rm = TRUE)
  
  if (is.na(sd_x) || is.na(sd_y) || sd_y == 0 || sd_x == 0) {
    return(list(beta_std = NA_real_, se_std = NA_real_))
  }
  
  # Standardize
  beta_std <- beta * (sd_x / sd_y)
  se_std <- se * (sd_x / sd_y)
  
  return(list(beta_std = beta_std, se_std = se_std))
}

#' Get all standardized coefficients from a model
#' 
get_all_standardized_coefs <- function(model, data) {
  coefs <- coef(summary(model))
  outcome <- as.character(formula(model)[[2]])
  sd_y <- sd(data[[outcome]], na.rm = TRUE)
  
  if (is.na(sd_y) || sd_y == 0) {
    return(data.frame(
      term = rownames(coefs),
      beta_std = NA_real_,
      se_std = NA_real_
    ))
  }
  
  results <- lapply(rownames(coefs), function(term) {
    if (term == "(Intercept)") {
      return(data.frame(term = term, beta_std = NA_real_, se_std = NA_real_))
    }
    
    # Handle factor variables (e.g., "sexFemale")
    base_term <- gsub("^(sex|diagnosis|apoe_e4_label).*", "\\1", term)
    if (base_term %in% colnames(data)) {
      # For factors, use 1 as SD (effect is already in original units)
      sd_x <- 1
    } else if (term %in% colnames(data)) {
      sd_x <- sd(data[[term]], na.rm = TRUE)
    } else {
      sd_x <- NA_real_
    }
    
    if (is.na(sd_x) || sd_x == 0) {
      return(data.frame(term = term, beta_std = NA_real_, se_std = NA_real_))
    }
    
    beta <- coefs[term, "Estimate"]
    se <- coefs[term, "Std. Error"]
    
    data.frame(
      term = term,
      beta_std = beta * (sd_x / sd_y),
      se_std = se * (sd_x / sd_y)
    )
  })
  
  do.call(rbind, results)
}

# CLOGG TEST FOR COEFFICIENT COMPARISON

#' Clogg et al. (1995) test for comparing regression coefficients
#' 
#' Tests whether two regression coefficients from nested models are significantly
#' different. This is the formal test for assessing whether adjustment for a
#' covariate significantly changes the effect of the predictor.
#' 
#' Reference: Clogg, C. C., Petkova, E., & Haritou, A. (1995). Statistical 
#' methods for comparing regression coefficients between models. American 
#' Journal of Sociology, 100(5), 1261-1293.
#' 
clogg_test <- function(beta1, se1, beta2, se2) {
  # Handle missing values
  if (any(is.na(c(beta1, se1, beta2, se2)))) {
    return(list(
      z_diff = NA_real_,
      p_value = NA_real_,
      significant = NA
    ))
  }
  
  # Calculate z-statistic for difference
  # Note: This assumes the models are nested and uses a conservative approach
  # The pooled SE is sqrt(se1^2 + se2^2) which is conservative (overestimates SE)
  se_diff <- sqrt(se1^2 + se2^2)
  
  if (se_diff == 0) {
    return(list(
      z_diff = NA_real_,
      p_value = NA_real_,
      significant = NA
    ))
  }
  
  z_diff <- (beta1 - beta2) / se_diff
  p_value <- 2 * pnorm(-abs(z_diff))
  
  return(list(
    z_diff = round(z_diff, 3),
    p_value = p_value,
    significant = p_value < 0.05
  ))
}

#' Run Clogg test comparing two models
#' 
compare_models_clogg <- function(model1, model2, predictor, data, use_standardized = TRUE) {
  # Get coefficients from both models
  coef1 <- coef(summary(model1))
  coef2 <- coef(summary(model2))
  
  if (!predictor %in% rownames(coef1) || !predictor %in% rownames(coef2)) {
    return(NULL)
  }
  
  beta1 <- coef1[predictor, "Estimate"]
  se1 <- coef1[predictor, "Std. Error"]
  p1 <- coef1[predictor, "Pr(>|t|)"]
  
  beta2 <- coef2[predictor, "Estimate"]
  se2 <- coef2[predictor, "Std. Error"]
  p2 <- coef2[predictor, "Pr(>|t|)"]
  
  # Get standardized coefficients if requested
  if (use_standardized) {
    std1 <- get_standardized_coefs(model1, predictor, data)
    std2 <- get_standardized_coefs(model2, predictor, data)
    
    beta1_std <- std1$beta_std
    se1_std <- std1$se_std
    beta2_std <- std2$beta_std
    se2_std <- std2$se_std
  } else {
    beta1_std <- beta1
    se1_std <- se1
    beta2_std <- beta2
    se2_std <- se2
  }
  
  # Run Clogg test
  clogg_result <- clogg_test(beta1_std, se1_std, beta2_std, se2_std)
  
  # Determine robustness category based on Clogg test
  robustness <- case_when(
    is.na(clogg_result$p_value) ~ "Unable to test",
    p1 >= 0.05 & p2 >= 0.05 ~ "Not significant in either model",
    p1 < 0.05 & p2 >= 0.05 ~ "Attenuated to non-significant",
    p1 >= 0.05 & p2 < 0.05 ~ "Became significant after adjustment",
    clogg_result$significant ~ "Significantly changed (Clogg p<0.05)",
    TRUE ~ "Robust (no significant change)"
  )
  
  data.frame(
    beta_unadj = round(beta1, 4),
    se_unadj = round(se1, 4),
    beta_std_unadj = round(beta1_std, 4),
    se_std_unadj = round(se1_std, 4),
    p_unadj = p1,
    beta_adj = round(beta2, 4),
    se_adj = round(se2, 4),
    beta_std_adj = round(beta2_std, 4),
    se_std_adj = round(se2_std, 4),
    p_adj = p2,
    clogg_z = clogg_result$z_diff,
    clogg_p = clogg_result$p_value,
    clogg_sig = clogg_result$significant,
    robustness = robustness
  )
}

# ENHANCED LINEAR MODEL FUNCTION

#' Run linear model with standardized beta output
#' 
#' Enhanced version of run_linear_model that includes standardized coefficients.
#' 
run_linear_model_std <- function(df, outcome_var, predictor = "fibrinogen", 
                                  covariates = c("age", "sex"), min_n = 30) {
  # Check required variables
  all_vars <- c(outcome_var, predictor, covariates)
  if (!all(all_vars %in% colnames(df))) return(NULL)
  

  # Clean data
  df_clean <- df %>% 
    dplyr::select(all_of(all_vars)) %>% 
    tidyr::drop_na()
  
  if (nrow(df_clean) < min_n) return(NULL)
  
  # Build and fit model
  formula_str <- paste(outcome_var, "~", predictor, "+", paste(covariates, collapse = " + "))
  model <- lm(as.formula(formula_str), data = df_clean)
  
  # Get tidy output
  model_tidy <- broom::tidy(model)
  pred_row <- model_tidy %>% dplyr::filter(term == predictor)
  
  if (nrow(pred_row) == 0) return(NULL)
  
  # Get standardized coefficients
  std_coefs <- get_standardized_coefs(model, predictor, df_clean)
  
  # Get sex p-value if present
  sex_p <- model_tidy %>% 
    dplyr::filter(grepl("sex", term, ignore.case = TRUE)) %>% 
    pull(p.value) %>% 
    first()
  if (is.null(sex_p) || length(sex_p) == 0) sex_p <- NA_real_
  
  # Return enhanced results
  pred_row %>% 
    mutate(
      n = nrow(df_clean),
      outcome = outcome_var,
      r_squared = summary(model)$r.squared,
      sex_p = sex_p,
      beta_std = std_coefs$beta_std,
      se_std = std_coefs$se_std
    )
}

#' Run sensitivity model comparison with Clogg test
#' 
#' Compares unadjusted and adjusted models using formal Clogg test.
#' 
run_sensitivity_comparison <- function(df, outcome_var, predictor = "fibrinogen",
                                        base_covariates = c("age", "sex"),
                                        adjustment_var, min_n = 30) {
  # Check required variables
  all_vars <- c(outcome_var, predictor, base_covariates, adjustment_var)
  if (!all(all_vars %in% colnames(df))) return(NULL)
  
  # Clean data (must have all variables for fair comparison)
  df_clean <- df %>%
    dplyr::select(all_of(all_vars)) %>%
    tidyr::drop_na()
  
  if (nrow(df_clean) < min_n) return(NULL)
  
  tryCatch({
    # Model 1: Unadjusted (base covariates only)
    formula1 <- paste(outcome_var, "~", predictor, "+", paste(base_covariates, collapse = " + "))
    model1 <- lm(as.formula(formula1), data = df_clean)
    
    # Model 2: Adjusted (base covariates + adjustment variable)
    formula2 <- paste(outcome_var, "~", predictor, "+", 
                      paste(c(base_covariates, adjustment_var), collapse = " + "))
    model2 <- lm(as.formula(formula2), data = df_clean)
    
    # Run Clogg comparison
    comparison <- compare_models_clogg(model1, model2, predictor, df_clean, use_standardized = TRUE)
    
    if (is.null(comparison)) return(NULL)
    
    # Add model fit statistics
    comparison$n <- nrow(df_clean)
    comparison$outcome <- outcome_var
    comparison$adjustment <- adjustment_var
    comparison$aic_unadj <- AIC(model1)
    comparison$aic_adj <- AIC(model2)
    comparison$aic_diff <- AIC(model2) - AIC(model1)
    
    # Likelihood ratio test
    lr_test <- anova(model1, model2)
    comparison$lr_f <- lr_test$F[2]
    comparison$lr_p <- lr_test$`Pr(>F)`[2]
    
    comparison
  }, error = function(e) NULL)
}

# FOREST PLOT HELPERS

#' Create standardized forest plot data
#' 
#' Prepares data for forest plots using standardized betas.
#' 
prepare_forest_data <- function(results, group_var = NULL, label_var = "Marker") {
  if (!"beta_std" %in% colnames(results) || !"se_std" %in% colnames(results)) {
    warning("Results must contain beta_std and se_std columns")
    return(NULL)
  }
  
  results %>%
    mutate(
      ci_lower = beta_std - 1.96 * se_std,
      ci_upper = beta_std + 1.96 * se_std,
      sig = ifelse(p.value < 0.05, "Significant", "Not significant")
    )
}

#' Create forest plot with standardized betas
#' 
create_forest_plot <- function(data, title = "", subtitle = "", 
                                colors = c("Significant" = "#E69F00", "Not significant" = "#56B4E9")) {
  if (is.null(data) || nrow(data) == 0) return(NULL)
  
  # Determine label column
  label_col <- if ("label" %in% colnames(data)) "label" else "Marker"
  
  p <- ggplot(data, aes(x = beta_std, y = reorder(get(label_col), beta_std), color = sig)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.2) +
    geom_point(size = 3) +
    scale_color_manual(values = colors) +
    labs(
      x = expression(paste("Standardized ", beta, " (95% CI)")),
      y = NULL,
      color = NULL,
      title = title,
      subtitle = subtitle
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "top",
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey90", color = NA),
      strip.text = element_text(face = "bold")
    )
  
  return(p)
}

# ROW HIGHLIGHTING HELPER

#' Get row color for table highlighting
#' 
get_row_color <- function(fib_sig, cov_sig, both_or_int = FALSE) {
  # Handle NA values
  fib_sig <- isTRUE(fib_sig)
  cov_sig <- isTRUE(cov_sig)
  both_or_int <- isTRUE(both_or_int)
  
  if (both_or_int || (fib_sig & cov_sig)) return("background-color: #E6E6FA")  # Light purple
  if (fib_sig) return("background-color: #90EE90")  # Light green
  if (cov_sig) return("background-color: #FFFFE0")  # Light yellow
  return("")
}

# FORMATTING HELPERS

#' Format p-value for display
#' 
format_pvalue <- function(p, digits = 2) {
  if (is.na(p)) return("NA")
  if (p < 0.001) return("<0.001")
  formatC(p, format = "e", digits = digits)
}

#' Format beta with CI for display
#' 
format_beta_ci <- function(beta, se, digits = 3) {
  if (is.na(beta) || is.na(se)) return("NA")
  ci_lower <- beta - 1.96 * se
  ci_upper <- beta + 1.96 * se
  sprintf("%.*f (%.*f, %.*f)", digits, beta, digits, ci_lower, digits, ci_upper)
}

# MESSAGE/LOGGING HELPER

#' Print progress message with timestamp
#' 
log_progress <- function(msg, step = NULL, total = NULL) {
  timestamp <- format(Sys.time(), "%H:%M:%S")
  if (!is.null(step) && !is.null(total)) {
    message(sprintf("[%s] [%d/%d] %s", timestamp, step, total, msg))
  } else {
    message(sprintf("[%s] %s", timestamp, msg))
  }
}

# STANDARDIZED MEDIATION ANALYSIS

#' Run mediation analysis with standardized coefficients
#' 
#' Performs mediation analysis using standardized (z-scored) variables to ensure
#' cross-comparability of indirect effects across different mediators and outcomes.
#' 
#' The indirect effect (a*b) is computed from standardized path coefficients,
#' making it interpretable as: "a 1-SD increase in exposure is associated with
#' a beta_std SD change in outcome through the mediator."
#' 
run_standardized_mediation <- function(df, exposure, mediator, outcome,
                                        covariates = c("age", "sex"), min_n = 30) {
  # Check required variables
  vars_needed <- c(exposure, mediator, outcome, covariates)
  if (!all(vars_needed %in% colnames(df))) return(NULL)
  
  # Clean data
  df_clean <- df %>%
    dplyr::select(all_of(vars_needed)) %>%
    tidyr::drop_na()
  
  if (nrow(df_clean) < min_n) return(NULL)
  
  tryCatch({
    # Standardize continuous variables (z-score)
    df_std <- df_clean
    df_std[[exposure]] <- scale(df_clean[[exposure]])[, 1]
    df_std[[mediator]] <- scale(df_clean[[mediator]])[, 1]
    df_std[[outcome]] <- scale(df_clean[[outcome]])[, 1]
    
    # Also standardize continuous covariates (age)
    if ("age" %in% covariates && "age" %in% colnames(df_std)) {
      df_std$age <- scale(df_clean$age)[, 1]
    }
    
    # Build covariate formula part
    cov_formula <- if (length(covariates) > 0) paste("+", paste(covariates, collapse = " + ")) else ""
    
    # Path a: Exposure -> Mediator (standardized)
    formula_a <- as.formula(paste(mediator, "~", exposure, cov_formula))
    model_a <- lm(formula_a, data = df_std)
    a_coef <- broom::tidy(model_a) %>% dplyr::filter(term == exposure)
    
    # Path b: Mediator -> Outcome (controlling for exposure, standardized)
    formula_b <- as.formula(paste(outcome, "~ ", mediator, "+", exposure, cov_formula))
    model_b <- lm(formula_b, data = df_std)
    b_coef <- broom::tidy(model_b) %>% dplyr::filter(term == mediator)
    
    # Total effect: Exposure -> Outcome (standardized)
    formula_total <- as.formula(paste(outcome, "~", exposure, cov_formula))
    model_total <- lm(formula_total, data = df_std)
    total_coef <- broom::tidy(model_total) %>% dplyr::filter(term == exposure)
    
    # Direct effect (c'): Exposure -> Outcome controlling for mediator
    direct_coef <- broom::tidy(model_b) %>% dplyr::filter(term == exposure)
    
    # Standardized indirect effect: a * b
    indirect_std <- a_coef$estimate * b_coef$estimate
    
    # Sobel test for indirect effect
    sobel_se <- sqrt(a_coef$estimate^2 * b_coef$std.error^2 + 
                     b_coef$estimate^2 * a_coef$std.error^2)
    sobel_z <- indirect_std / sobel_se
    sobel_p <- 2 * pnorm(-abs(sobel_z))
    
    # CI for standardized indirect effect
    ci_lower <- indirect_std - 1.96 * sobel_se
    ci_upper <- indirect_std + 1.96 * sobel_se
    
    # Determine mediation type
    a_sig <- a_coef$p.value < 0.05
    b_sig <- b_coef$p.value < 0.05
    indirect_sig <- sobel_p < 0.05
    direct_sig <- direct_coef$p.value < 0.05
    
    med_type <- dplyr::case_when(
      a_sig & b_sig & indirect_sig & !direct_sig ~ "Complete mediation",
      a_sig & b_sig & indirect_sig & direct_sig ~ "Partial mediation",
      TRUE ~ "No mediation"
    )
    
    # Percent mediation (using standardized effects)
    pct_mediation <- ifelse(total_coef$estimate != 0, 
                            (indirect_std / total_coef$estimate) * 100, 
                            NA_real_)
    
    tibble::tibble(
      n = nrow(df_clean),
      # Standardized path coefficients
      Path_a_std = a_coef$estimate,
      Path_a_se_std = a_coef$std.error,
      Path_a_pval = a_coef$p.value,
      Path_b_std = b_coef$estimate,
      Path_b_se_std = b_coef$std.error,
      Path_b_pval = b_coef$p.value,
      # Standardized effects
      Direct_Effect_std = direct_coef$estimate,
      Indirect_Effect_std = indirect_std,
      Indirect_SE_std = sobel_se,
      Total_Effect_std = total_coef$estimate,
      # CI and significance
      CI_Lower_std = ci_lower,
      CI_Upper_std = ci_upper,
      Indirect_pval = sobel_p,
      Percent_Mediation = pct_mediation,
      Mediation_Type = med_type
    )
  }, error = function(e) NULL)
}

#' Wrapper for mediation with protein ID conversion
#' 
#' Convenience wrapper that handles protein ID format conversion and adds
#' protein identifier to output.
#' 
run_protein_mediation_std <- function(df, mediator_id, 
                                       exposure = "seq_4907_56",
                                       outcome = "ndg_s",
                                       covariates = c("age", "sex")) {
  result <- run_standardized_mediation(df, exposure, mediator_id, outcome, covariates)
  
  if (!is.null(result)) {
    # Convert seq_XXXX_XX to XXXX-XX format for protein ID
    result$Protein <- gsub("_", "-", gsub("seq_", "", mediator_id))
  }
  
  return(result)
}

# MANUSCRIPT FIGURE/TABLE NUMBERING SYSTEM
# 
# This system provides consistent manuscript-ready numbering across all scripts.
# Each script is assigned a manuscript figure number, and figures within scripts
# are labeled with letters (a, b, c, etc.).
#
# Script Order and Manuscript Figure Assignment:
# Script 05: Cohort Diagnostics           -> Figure 1 (a-d)
# Script 06: Fibrinogen Comprehensive     -> Figure 2 (a-h)
# Script 07: Mediation Validation         -> Figure 3 (a-f)
# Script 08: Mediator Clusters            -> Figure 4 (a-d)
# Script 09: Sensitivity (Total Protein)  -> Figure 5 (a-d)
# Script 10: Sensitivity (PC1)            -> Figure 6 (a-d)
# Script 11: Mediation Sensitivity        -> Figure 7 (a-c)
# Script 12: Mass Spec Replication        -> Figure 8 (a-d)
# Script 13: Cognitive Analysis           -> Figure 9 (a-f)
# Script 14: Parkinson's Analysis         -> Figure 10 (a-d)
#
# Usage in scripts:
#   MANUSCRIPT_FIG <- 2  # Set at top of script
#   fig_letter <- 0
#   next_fig_ms <- function() { 
#     fig_letter <<- fig_letter + 1
#     paste0("Figure_", MANUSCRIPT_FIG, letters[fig_letter])
#   }

# Mapping from script number to manuscript figure number
# NOTE: Script 06 (Fibrinogen Comprehensive) loads results from 07, 08, 12
#       so it must be rendered AFTER those scripts. Its figure number reflects this.
SCRIPT_TO_MANUSCRIPT_FIG <- c(
  "05" = 1,   # Cohort Diagnostics
  "07" = 2,   # Mediation Validation (runs first, no dependencies)
  "08" = 3,   # Mediator Clusters (depends on 07)
  "12" = 4,   # Mass Spec Replication (independent)
  "09" = 5,   # Sensitivity: Total Protein (independent)
  "11" = 6,   # Mediation Sensitivity (depends on 07)
  "06" = 7,   # Fibrinogen Comprehensive (integrates 07, 08, 12)
  "13" = 8,   # Cognitive Analysis
  "14" = 9    # Parkinson's Analysis
)

# Mapping from script number to manuscript table number (matches figure numbers)
SCRIPT_TO_MANUSCRIPT_TAB <- c(
  "05" = 1,   # Cohort Diagnostics
  "07" = 2,   # Mediation Validation
  "08" = 3,   # Mediator Clusters
  "12" = 4,   # Mass Spec Replication
  "09" = 5,   # Sensitivity: Total Protein
  "11" = 6,   # Mediation Sensitivity
  "06" = 7,   # Fibrinogen Comprehensive
  "13" = 8,   # Cognitive Analysis
  "14" = 9    # Parkinson's Analysis
)

#' Create manuscript figure counter for a script
#' 
create_manuscript_fig_counter <- function(script_num) {
  ms_fig <- SCRIPT_TO_MANUSCRIPT_FIG[script_num]
  if (is.na(ms_fig)) ms_fig <- as.numeric(script_num) - 4  # Fallback
  
  fig_letter <- 0
  
  list(
    ms_fig = ms_fig,
    next_fig = function() {
      fig_letter <<- fig_letter + 1
      paste0("Figure_", ms_fig, letters[fig_letter])
    },
    get_label = function() {
      paste0("Figure ", ms_fig, letters[fig_letter])
    },
    get_filename = function(description = "") {
      desc_clean <- gsub(" ", "_", tolower(description))
      if (nchar(desc_clean) > 0) desc_clean <- paste0("_", desc_clean)
      paste0("Fig", ms_fig, letters[fig_letter], desc_clean)
    }
  )
}

#' Create manuscript table counter for a script
#' 
create_manuscript_tab_counter <- function(script_num) {
  ms_tab <- SCRIPT_TO_MANUSCRIPT_TAB[script_num]
  if (is.na(ms_tab)) ms_tab <- as.numeric(script_num) - 4  # Fallback
  
  tab_num <- 0
  
  list(
    ms_tab = ms_tab,
    next_tab = function() {
      tab_num <<- tab_num + 1
      paste0("Table_", ms_tab, ".", tab_num)
    },
    get_label = function() {
      paste0("Table ", ms_tab, ".", tab_num)
    },
    get_filename = function(description = "") {
      desc_clean <- gsub(" ", "_", tolower(description))
      if (nchar(desc_clean) > 0) desc_clean <- paste0("_", desc_clean)
      paste0("Table", ms_tab, "_", tab_num, desc_clean)
    }
  )
}

#' Format figure caption for manuscript
#' 
format_fig_caption <- function(fig_label, title, description = "") {
  if (nchar(description) > 0) {
    paste0("**", fig_label, ": ", title, "** ", description)
  } else {
    paste0("**", fig_label, ": ", title, "**")
  }
}

#' Format table caption for manuscript
#' 
format_tab_caption <- function(tab_label, title, description = "") {
  if (nchar(description) > 0) {
    paste0(tab_label, ": ", title, ". ", description)
  } else {
    paste0(tab_label, ": ", title)
  }
}

# MANUSCRIPT THEME FOR GGPLOT2
# Mirrors the standardized Python regression plot style from helper_regression.py:
# - Top/right spines removed, left/bottom thin (0.5)
# - Dashed grid lines (alpha ~0.3)
# - Bold title (size 15), axis labels (14), tick labels (12)
# - No minor grid lines

#' Standardized manuscript theme for ggplot2
#'
theme_manuscript <- function(base_size = 6, base_family = "Helvetica") {
  theme_minimal(base_size = base_size, base_family = base_family) %+replace%
    theme(
      # Axis lines: keep left/bottom, remove top/right
      axis.line.x = element_line(color = "black", linewidth = 0.5),
      axis.line.y = element_line(color = "black", linewidth = 0.5),
      # Grid: subtle dashed major (matches Python alpha=0.3), no minor
      panel.grid.major = element_line(color = alpha("grey70", 0.3), linetype = "dashed", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      # Title and labels — matched to Illustrator template (pt)
      plot.title = element_text(size = 7, face = "bold", hjust = 0, margin = margin(b = 4)),
      plot.subtitle = element_text(size = 6, hjust = 0, margin = margin(b = 3)),
      axis.title = element_text(size = 6),
      axis.text = element_text(size = 4),
      # Caption
      plot.caption = element_text(size = 4, face = "italic", hjust = 0),
      # Legend: no background or border, just text
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = 4),
      legend.title = element_text(size = 5),
      # Strip (for facets)
      strip.text = element_text(size = 6, face = "bold")
    )
}

# END OF HELPER FUNCTIONS
