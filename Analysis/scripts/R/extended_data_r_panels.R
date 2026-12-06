# Extended Data panels whose data come from the R notebooks:
#   ED9 a-d  ADNI rates, head-to-head forest and mediation (Analysis/notebooks/adni/ADNI_Fibrinogen_Imaging_Analysis.Rmd)
#   ED9 e    GNPC fibrinogen by CDR (Analysis/gnpc/GNPC_Validation_Analysis.Rmd)
#   ED6 l    GNPC mass-spec fibrinogen vs neurogranin, z-scored within controls (same Rmd)
# Data-preparation chunks are run from the Rmds by label with file writers masked. Statistics on the
# panels come from ST16, ST33, ST34 and the ADNI tables, and the refits are checked against them.
# Run from the repo root:  Rscript Analysis/scripts/R/extended_data_r_panels.R

suppressPackageStartupMessages({
  library(tidyverse); library(data.table); library(broom); library(MASS)
})
select <- dplyr::select; filter <- dplyr::filter; rename <- dplyr::rename

ROOT <- normalizePath(".")
stopifnot(file.exists(file.path(ROOT, "Analysis/scripts/helpers/R/journal_style.R")))
source(file.path(ROOT, "Analysis/scripts/helpers/R/journal_style.R"))
OUT <- file.path(ROOT, "Results/Figures/Supplementary")
SUPP_T <- file.path(ROOT, "Results/Tables/Supplementary")
ADNI_T <- file.path(ROOT, "Results/ADNI/Tables")

# ---- slot sizes (mm) ---------------------------------------------------------------------
# ED9 on a 183 mm page: row 1 a | b | c (61 mm each); row 2 d (122 mm) | e (61 mm).
# ED6 l uses the ED6 grid: 4 columns of about 43 x 40 mm.
SLOT <- list(ed9_small = c(61, 50), ed9_wide = c(122, 50), ed6 = c(43, 40))

COL_VALID <- "#F98133"    # validation / typical-ageing cohorts (orange)
COL_FIB <- "#F98133"; COL_AMY <- "#5DADE2"

# ---- chunk runner ------------------------------------------------------------------------
read_chunks <- function(rmd) {
  lines <- readLines(rmd, warn = FALSE)
  starts <- grep("^```\\{r", lines); out <- list()
  for (s in starts) {
    label <- sub("^```\\{r[ ,]*([^, }]*).*", "\\1", lines[s])
    e <- s + which(grepl("^```\\s*$", lines[(s + 1):length(lines)]))[1]
    out[[label]] <- paste(lines[(s + 1):(e - 1)], collapse = "\n")
  }
  out
}

mask_writers <- function(env) {
  noop <- function(...) invisible(NULL)
  for (f in c("write_csv", "write.csv", "fwrite", "ggsave", "save_figure", "saveRDS",
              "writeLines", "write_xlsx", "saveWorkbook"))
    assign(f, noop, envir = env)
}

run_chunks <- function(rmd, labels, env) {
  ch <- read_chunks(rmd)
  missing <- setdiff(labels, names(ch))
  if (length(missing)) stop("chunks not found in ", basename(rmd), ": ", paste(missing, collapse = ", "))
  for (lb in labels) {
    con <- file(nullfile(), "w"); sink(con); sink(con, type = "message")
    # Attach the setup chunks' packages that are installed; skip the rest.
    code <- gsub("library\\(([A-Za-z0-9.]+)\\)", "suppressWarnings(require(\\1, quietly = TRUE))", ch[[lb]])
    res <- tryCatch({ eval(parse(text = code), envir = env); NULL }, error = function(e) conditionMessage(e))
    sink(type = "message"); sink(); close(con)
    mask_writers(env)          # re-mask: setup chunks define their own save helpers
    if (!is.null(res)) stop("chunk '", lb, "' failed: ", res)
  }
  invisible(env)
}

# ---- formatting helpers ------------------------------------------------------------------
minus_labels <- function(x) sub("^-", "\u2013", format(x, trim = TRUE, drop0trailing = TRUE))   # en dash for negatives
pct_half_up <- function(x) floor(100 * x + 0.5 + 1e-9)

# Plotmath label: italic symbol (rho, beta, OR) = value (P = ...), optional ', N = n'.
stat_label <- function(sym, est, p, n = NULL, label = "P", digits = 3, italic_sym = TRUE) {
  e <- if (digits == 3) beta_journal(est) else sub("^-", "\u2013", formatC(est, format = "f", digits = digits))
  s <- if (italic_sym) sprintf('italic("%s")', sym) else sprintf('"%s"', sym)
  # plotmath drops the leading space of a string after an italic symbol, so spaces are set with '~'
  out <- sprintf('%s ~ "=" ~ "%s" ~ "(" * italic("%s") ~ "=" ~ %s * ")"', s, e, label, fmt_num_journal(p))
  if (!is.null(n)) out <- sprintf('%s * "," ~ italic("N") ~ "=" ~ "%d"', out, n)
  out
}

check_equal <- function(what, refit, table, tol) {
  ok <- abs(refit - table) <= tol
  message(sprintf("  check %-38s refit %.4g vs table %.4g  %s", what, refit, table, if (ok) "OK" else "MISMATCH"))
  if (!ok) stop("refit differs from the supplementary table: ", what)
}

scatter_resid <- function(df, x, y, xlab, ylab, title, label) {
  ggplot(df, aes(.data[[x]], .data[[y]])) +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = pt_to_lwd(0.3)) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = pt_to_lwd(0.3)) +
    geom_point(colour = "grey30", alpha = 0.6, size = 0.35, stroke = 0) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "black", fill = "grey60",
                alpha = 0.25, linewidth = pt_to_lwd(0.6)) +
    annotate("text", x = -Inf, y = Inf, label = label, parse = TRUE, hjust = -0.04, vjust = 1.3,
             size = JOURNAL_SIZES$stats / .pt, family = JOURNAL_FONT) +
    scale_x_continuous(labels = minus_labels) + scale_y_continuous(labels = minus_labels) +
    labs(x = xlab, y = ylab, title = title) +
    theme_journal()
}

save_panel <- function(p, name, size, panel_mm = NULL) {
  base <- file.path(OUT, name)
  save_journal_panel(p, base, size[1], size[2], panel_mm = panel_mm)
  message("  wrote ", name, " {svg,pdf,png} at ", size[1], " x ", size[2], " mm")
}

# ADNI: ED9 a-d
message("ADNI (ED9 a-d)")
adni_rmd <- file.path(ROOT, "Analysis/notebooks/adni/ADNI_Fibrinogen_Imaging_Analysis.Rmd")
adni <- new.env(parent = globalenv()); mask_writers(adni)
# Only the path and colour definitions from 'setup' are needed.
run_chunks(adni_rmd, c("setup", "load-data", "amyloid-rate-load-longitudinal"), adni)
assign("amyloid_rate_available", TRUE, envir = adni)
run_chunks(adni_rmd, c("amyloid-rate-analysis", "load-ptau-longitudinal", "ptau-partial-spearman-combined"), adni)

st33_ptau <- read_csv(file.path(SUPP_T, "Supplementary Table 33 - ADNI pTau Rate.csv"), show_col_types = FALSE)
st33_rates <- read_csv(file.path(SUPP_T, "Supplementary Table 33 - ADNI Longitudinal Rates.csv"), show_col_types = FALSE)

# ---- ED9 a: pTau rate ------------------------------------------------------------------------
r_a <- st33_ptau %>% filter(Test == "Partial Spearman (adjusted)")
check_equal("ED9a partial Spearman rho", adni$partial_base$rho, r_a$Estimate, 5e-4)
check_equal("ED9a N", nrow(adni$ptau_rate_df), r_a$N, 0)
p_a <- scatter_resid(adni$ptau_rate_df, "fib_resid", "ptau_resid",
                     "CSF fibrinogen (residualized rank)", "pTau rate (residualized rank)",
                     "Partial Spearman (age, sex, baseline pTau)",
                     stat_label("ρ", r_a$Estimate, r_a$P_value, r_a$N))
save_panel(p_a, "Extended Data Figure 9 - A - ADNI pTau Rate", SLOT$ed9_small)

# ---- ED9 b: head-to-head forest (from Table_H2H, as in ST33) ---------------------------------
h2h <- read_csv(file.path(ADNI_T, "Table_H2H_Fib_vs_Amyloid.csv"), show_col_types = FALSE,
                col_types = cols(.default = "c")) %>%
  mutate(across(c(Beta, SE, p), as.numeric))
h2h_st <- st33_rates %>% filter(grepl("Head-to-Head", Test))
check_equal("ED9b H2H fibrinogen beta", h2h$Beta[h2h$Model == "H2H: Fibrinogen"],
            h2h_st$Estimate[grepl("Fibrinogen", h2h_st$Test)], 1e-5)
check_equal("ED9b H2H amyloid beta", h2h$Beta[h2h$Model == "H2H: Amyloid"],
            h2h_st$Estimate[grepl("Amyloid", h2h_st$Test)], 1e-5)
n_h2h <- unique(h2h_st$N)
forest <- h2h %>%
  mutate(Model = recode(Model, "Fibrinogen (single)" = "Single: fibrinogen", "Amyloid (single)" = "Single: amyloid",
                        "H2H: Fibrinogen" = "Combined: fibrinogen", "H2H: Amyloid" = "Combined: amyloid"),
         Model = factor(Model, levels = rev(Model)),
         colour = ifelse(grepl("fibrinogen", Model), COL_FIB, COL_AMY),
         lo = Beta - 1.96 * SE, hi = Beta + 1.96 * SE,
         star = ifelse(p < 0.05, "*", ""))
p_b <- ggplot(forest, aes(Beta, Model, colour = colour)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = pt_to_lwd(0.3)) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, orientation = "y", linewidth = pt_to_lwd(0.6)) +
  geom_point(size = 1.1) +
  geom_text(aes(x = hi, label = star), hjust = -0.4, vjust = 0.75, colour = "black",
            size = JOURNAL_SIZES$stats / .pt, family = JOURNAL_FONT) +
  scale_colour_identity() +
  scale_x_continuous(labels = minus_labels) +
  labs(x = "β (95% CI), tau PET rate (SUVR per year)", y = NULL,
       title = sprintf("Fibrinogen versus amyloid PET (N = %d)", n_h2h)) +
  theme_journal(legend_position = "none")
save_panel(p_b, "Extended Data Figure 9 - B - ADNI Fibrinogen vs Amyloid H2H", SLOT$ed9_small)

# ---- ED9 c: amyloid PET rate -------------------------------------------------------------------
r_c <- st33_rates %>% filter(Outcome == "Amyloid PET Rate", Test == "Partial Spearman (adjusted)")
check_equal("ED9c partial Spearman rho", adni$amyloid_partial_base$rho, r_c$Estimate, 5e-4)
check_equal("ED9c N", nrow(adni$amyloid_rate_df), r_c$N, 0)
p_c <- scatter_resid(adni$amyloid_rate_df, "fib_resid", "amy_resid",
                     "CSF fibrinogen (residualized rank)", "Amyloid PET rate (residualized rank)",
                     "Partial Spearman (age, sex, baseline centiloids)",
                     stat_label("ρ", r_c$Estimate, r_c$P_value, r_c$N))
save_panel(p_c, "Extended Data Figure 9 - C - ADNI Amyloid Rate", SLOT$ed9_small)

# ---- ED9 d: mediation diagram (from Table_6_Mediation, the education model) -------------------
med <- read_csv(file.path(ADNI_T, "Table_6_Mediation.csv"), show_col_types = FALSE, col_types = cols(.default = "c"))
stopifnot(all(grepl("education", med$Covariates)))
mv <- function(prefix, col) as.numeric(med[[col]][startsWith(med$Path, prefix)])
med_n <- as.integer(med$N[1])
a <- mv("a ", "Estimate"); b <- mv("b ", "Estimate"); cp <- mv("c'", "Estimate")
ind <- mv("Indirect", "Estimate"); tot <- mv("Total", "Estimate"); prop <- mv("Indirect", "Proportion_mediated")
pa <- mv("a ", "p"); pb <- mv("b ", "p"); pcp <- mv("c'", "p"); pind <- mv("Indirect", "p")
expect <- c(a = 0.406, b = 2.465, cp = 1.245, ind = 1.000, pct = 45, n = 51)
got <- c(a = a, b = b, cp = cp, ind = ind, pct = pct_half_up(prop), n = med_n)
message("  ED9d mediation (Table_6): ", paste(names(got), got, sep = " = ", collapse = ", "))
if (any(abs(got - expect) > 1e-6)) stop("ED9d numbers differ from the expected a 0.406, b 2.465, c' 1.245, indirect 1.000, 45%, N 51")

sig_col <- function(p) ifelse(p < 0.05, "#D55E00", "grey50")
path_lab <- function(sym, est, p) sprintf('"%s = %s (" * italic("P") ~ "=" ~ %s * ")"', sym,
                                           formatC(est, format = "f", digits = 3), fmt_num_journal(p))   # three decimals, as every β
fs <- JOURNAL_SIZES$stats / .pt
box <- function(x, y, lab) list(
  annotate("rect", xmin = x - 1.2, xmax = x + 1.2, ymin = y - 0.55, ymax = y + 0.55,
           fill = COL_AMY, alpha = 0.3, colour = NA),
  annotate("text", x = x, y = y, label = lab, size = JOURNAL_SIZES$axis_label / .pt, family = JOURNAL_FONT))
arr <- grid::arrow(length = grid::unit(1.6, "mm"), type = "closed")
p_d <- ggplot() +
  box(1.4, 1.5, "CSF fibrinogen") + box(6, 4.6, "Tau PET") + box(10.6, 1.5, "Cognition (ADAS-13)") +
  annotate("segment", x = 2.4, xend = 4.9, y = 2.1, yend = 4.2, arrow = arr, colour = sig_col(pa), linewidth = pt_to_lwd(0.6)) +
  annotate("segment", x = 7.1, xend = 9.6, y = 4.2, yend = 2.1, arrow = arr, colour = sig_col(pb), linewidth = pt_to_lwd(0.6)) +
  annotate("segment", x = 2.65, xend = 9.0, y = 1.5, yend = 1.5, arrow = arr, colour = sig_col(pcp),
           linewidth = pt_to_lwd(0.6), linetype = "dashed") +
  annotate("text", x = 3.2, y = 3.45, label = path_lab("a", a, pa), parse = TRUE, hjust = 1,
           colour = sig_col(pa), size = fs, family = JOURNAL_FONT) +
  annotate("text", x = 8.8, y = 3.45, label = path_lab("b", b, pb), parse = TRUE, hjust = 0,
           colour = sig_col(pb), size = fs, family = JOURNAL_FONT) +
  annotate("text", x = 5.8, y = 1.05, label = path_lab("c′", cp, pcp), parse = TRUE,
           colour = sig_col(pcp), size = fs, family = JOURNAL_FONT) +
  annotate("text", x = 6, y = 5.75, parse = TRUE, size = fs, family = JOURNAL_FONT,
           label = sprintf('"Indirect = %s (" * italic("P") ~ "=" ~ %s * "); %d%% mediated"',
                           formatC(ind, format = "f", digits = 3), fmt_num_journal(pind), pct_half_up(prop))) +
  coord_cartesian(xlim = c(0, 12), ylim = c(0.6, 6.1), expand = FALSE, clip = "off") +
  labs(title = "Tau PET as mediator of fibrinogen and cognition",
       subtitle = sprintf("Amyloid(+) ADNI participants, N = %d", med_n)) +
  theme_void(base_family = JOURNAL_FONT) +
  theme(plot.title = element_text(size = JOURNAL_SIZES$title, hjust = 0.5, margin = margin(b = 1)),
        plot.subtitle = element_text(size = JOURNAL_SIZES$stats, hjust = 0.5, margin = margin(b = 2)),
        plot.margin = margin(3, 3, 3, 3))
save_panel(p_d, "Extended Data Figure 9 - D - ADNI Tau Mediation", SLOT$ed9_wide)

# GNPC: ED9 e and ED6 l
message("GNPC (ED9 e, ED6 l)")
gnpc_rmd <- file.path(ROOT, "Analysis/gnpc/GNPC_Validation_Analysis.Rmd")
gnpc <- new.env(parent = globalenv()); mask_writers(gnpc)
assign("params", list(control_type = "strict"), envir = gnpc)
run_chunks(gnpc_rmd, c("setup", "directories", "marker-definitions", "helper-functions", "load-all-cohorts",
                       "massspec-analysis", "cdr-helper-functions", "cdr-by-group"), gnpc)

# ---- ED9 e: fibrinogen by CDR within AD ------------------------------------------------------
st34 <- read_csv(file.path(SUPP_T, "Supplementary Table 34 - GNPC Clinical Associations.csv"), show_col_types = FALSE)
r_e <- st34 %>% filter(Analysis == "CDR By Group", Group == "Ad")
cbg <- gnpc$cdr_by_group %>% filter(Group == "Ad")
check_equal("ED9e within-AD OR", cbg$OR, r_e$OR, 5e-4)
check_equal("ED9e N", cbg$N, r_e$N, 0)
# Plot the model sample (complete age, sex, education), so the N on the panel is the N of the test.
df_e <- gnpc$all_cohorts[["CSF_ad"]] %>%
  mutate(education = suppressWarnings(as.numeric(years_of_education))) %>%
  filter(!is.na(cdr), cdr >= 0, !is.na(fibrinogen), !is.na(age), !is.na(sex), !is.na(education))
check_equal("ED9e plotted N", nrow(df_e), r_e$N, 0)
lv <- sort(unique(df_e$cdr))
grad <- setNames(colorRampPalette(c("#5DADE2", "#85C1E9", "#F9E79F", "#F4D03F"))(length(lv)), as.character(lv))
few <- df_e %>% count(cdr) %>% filter(n < 5) %>% pull(cdr)     # too few for a box: show points
p_e <- ggplot(df_e, aes(factor(cdr), fibrinogen, fill = factor(cdr))) +
  geom_boxplot(data = filter(df_e, !cdr %in% few), alpha = 0.7, linewidth = pt_to_lwd(0.3),
               outlier.size = 0.3, outlier.alpha = 0.5, outlier.stroke = 0) +
  geom_point(data = filter(df_e, cdr %in% few), aes(colour = factor(cdr)), size = 0.6, alpha = 0.8) +
  scale_fill_manual(values = grad) + scale_colour_manual(values = grad) +
  scale_y_continuous(labels = minus_labels) +
  annotate("text", x = -Inf, y = Inf, parse = TRUE, hjust = -0.04, vjust = 1.3,
           size = JOURNAL_SIZES$stats / .pt, family = JOURNAL_FONT,
           label = stat_label("OR", r_e$OR, r_e$p_value, r_e$N, digits = 3, italic_sym = FALSE)) +
  labs(x = "CDR score", y = expression(log[2] * "(fibrinogen)"), title = "Fibrinogen by CDR score (AD only)") +
  theme_journal(legend_position = "none")
save_panel(p_e, "Extended Data Figure 9 - E - GNPC CDR Within AD", SLOT$ed9_small)

# ---- ED6 l: mass-spectrometry replication, z-scored within controls --------------------------
st16 <- read_csv(file.path(SUPP_T, "Supplementary Table 16 - Mass Spec Fibrinogen Neurogranin.csv"), show_col_types = FALSE)
r_l <- st16 %>% filter(Diagnosis == "Control")
ms_ctrl <- gnpc$ms_clinical %>% filter(diagnosis == "Control") %>%
  mutate(fib_z = scale(fibrinogen_composite)[, 1], nrgn_z = scale(neurogranin)[, 1])
fit_l <- lm(nrgn_z ~ fib_z + age + sex, data = ms_ctrl)
check_equal("ED6l beta (within-control z)", coef(fit_l)[["fib_z"]], r_l$`Beta (std)`, 5e-4)
check_equal("ED6l N", nrow(ms_ctrl), r_l$n, 0)
# Drawn in the style of ED6 a-k: orange points, black fit line, one-line title, statistics
# line inside the frame's top-left, and the same frame size.
stat_grob <- grid::textGrob(parse(text = stat_label("β", r_l$`Beta (std)`, r_l$`p-value`)),
                            x = grid::unit(11, "pt"), y = grid::unit(1, "npc") - grid::unit(10.69, "pt"),
                            just = c("left", "bottom"),   # bottom of a plotmath grob = its baseline (no descenders here)
                            gp = grid::gpar(fontsize = JOURNAL_SIZES$stats, fontfamily = JOURNAL_FONT))
yr <- range(ms_ctrl$nrgn_z)
p_l <- ggplot(ms_ctrl, aes(fib_z, nrgn_z)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "black", fill = COL_VALID,
              alpha = 0.2, linewidth = pt_to_lwd(0.6)) +
  geom_point(shape = 21, fill = COL_VALID, colour = "white", alpha = 0.55, size = 0.62, stroke = pt_to_lwd(0.15)) +
  annotation_custom(stat_grob) +
  scale_x_continuous(labels = minus_labels) +
  scale_y_continuous(labels = minus_labels, limits = c(yr[1], yr[2] + 0.18 * diff(yr))) +   # headroom for the label
  labs(x = "Fibrinogen composite (z)", y = "Neurogranin (z)", title = "Fibrinogen × neurogranin (GNPC MS)") +
  theme_journal() +
  theme(plot.title = element_text(size = 5.0, hjust = 0.5, face = "plain", margin = margin(b = 1.2)))
# Frame of ED6 a-k: axes 0.76 x 0.76 of a 43 x 40 mm slot
save_panel(p_l, "Extended Data Figure 6 - L - Mass Spec Replication", SLOT$ed6, panel_mm = c(0.76 * 43, 0.76 * 40))

message("done")
