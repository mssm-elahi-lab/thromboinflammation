# Journal house style for R/ggplot panels: the R twin of the journal profile in
# Analysis/scripts/helpers/python/general/font_config.py (FIG_STYLE=journal).
# Panels are drawn at the size they print, so these are the printed sizes.

JOURNAL_SIZES <- list(title = 5.5, section_title = 6.5, axis_label = 5.0, tick = 4.5,
                      stats = 4.5, panel_label = 9.3, legend = 4.5)
# FIG_SIZE_STEP=up: one step larger for dense ED figures (ED2-ED4), as in font_config.py
if (Sys.getenv("FIG_SIZE_STEP") == "up")
  JOURNAL_SIZES <- modifyList(JOURNAL_SIZES, list(title = 7, section_title = 7, axis_label = 6.5, tick = 5.5,
                                                  stats = 5.5, legend = 5.5))
JOURNAL_LINES <- list(axes = 0.3, ticks = 0.3, data = 0.6, hairline = 0.12)
JOURNAL_FONT <- "Arial"
pt_to_lwd <- function(pt) pt / (72.27 / 25.4)

theme_journal <- function(legend_position = "top") {
  s <- JOURNAL_SIZES; l <- JOURNAL_LINES
  ggplot2::theme_classic(base_size = s$tick, base_family = JOURNAL_FONT) +
    ggplot2::theme(
      text = ggplot2::element_text(family = JOURNAL_FONT, colour = "black", size = s$tick),
      plot.title = ggplot2::element_text(size = s$title, face = "plain", hjust = 0.5,
                                         margin = ggplot2::margin(b = 2)),
      plot.subtitle = ggplot2::element_text(size = s$stats, hjust = 0.5),
      axis.title = ggplot2::element_text(size = s$axis_label),
      axis.text = ggplot2::element_text(size = s$tick, colour = "black"),
      axis.line = ggplot2::element_line(linewidth = pt_to_lwd(l$axes), colour = "black"),
      axis.ticks = ggplot2::element_line(linewidth = pt_to_lwd(l$ticks), colour = "black"),
      axis.ticks.length = grid::unit(2, "pt"),
      legend.text = ggplot2::element_text(size = s$legend),
      legend.title = ggplot2::element_text(size = s$legend),
      legend.key.size = grid::unit(6, "pt"),
      legend.background = ggplot2::element_blank(),
      legend.position = legend_position,
      strip.text = ggplot2::element_text(size = s$title),
      strip.background = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(3, 3, 3, 3)
    )
}

# Number in journal style: 3 significant figures; below 0.01 as m.mm x 10^-n.
# Returns a plotmath fragment (parse = TRUE); every symbol is a quoted string so plotmath
# keeps it in Arial instead of switching to the Symbol font.
fmt_num_journal <- function(x) {
  if (is.na(x)) return('"NA"')
  if (abs(x) >= 0.01) return(sprintf('"%s"', sub("^-", "\u2013", formatC(signif(x, 3), format = "fg", digits = 3, flag = "#"))))
  x <- signif(x, 3); e <- floor(log10(abs(x))); m <- x / 10^e     # round first: 0.009996 is 1.00 x 10^-2
  sprintf('"%.2f \u00d7 10"^"%s"', m, sub("^-", "\u2212", as.character(e)))
}

# beta to three decimals, or three significant figures when 0 < |beta| < 0.01 (0.00934, not 0.009);
# a negative number takes the journal's en dash (exponents keep the true minus, as in fmt_num_journal).
beta_journal <- function(beta) {
  b <- if (abs(beta) > 0 && abs(beta) < 0.01) formatC(signif(beta, 3), format = "fg", digits = 3, flag = "#") else sprintf("%.3f", beta)
  sub("^-", "\u2013", b)
}

# Statistic label: italic beta and italic P or Q (Q only for BH-adjusted values from a
# declared family; a single pre-specified test is labelled P). For annotate(parse = TRUE).
stat_label_journal <- function(beta, p, label = c("P", "Q")) {
  label <- match.arg(label)
  b <- beta_journal(beta)
  sprintf('italic("\u03b2") * " = %s (" * italic("%s") * " = " * %s * ")"', b, label, fmt_num_journal(p))
}

# Figure style rules, shared with font_config.py: one plot-frame size per figure (pass panel_mm),
# three significant figures with trailing zeros kept, en dash for negative numbers and true minus in
# exponents and operators, log bases as subscripts (log[2], -log[10]), sentence case inside labels,
# the neurogranin SomaScan aptamer labelled NG36, Q only for BH values from a declared family.

# Write a panel at its printed size (mm) as SVG (editable text), PDF (embedded Arial) and PNG.
# panel_mm = c(w, h) fixes the plot frame (patchwork), so panels of one figure share one frame size.
save_journal_panel <- function(plot, base_name, width_mm, height_mm, dpi = 600, panel_mm = NULL,
                               anchor = c("centre", "bottomleft")) {
  # panel_mm fixes the plot area; anchor "bottomleft" pins it to the canvas's bottom-left (spacers take the
  # rest), so panels with legends or titles of different sizes still share their axes' x and y positions
  anchor <- match.arg(anchor)
  if (!is.null(panel_mm) && anchor == "centre")
    plot <- patchwork::wrap_plots(plot) + patchwork::plot_layout(widths = grid::unit(panel_mm[1], "mm"),
                                                                 heights = grid::unit(panel_mm[2], "mm"))
  if (!is.null(panel_mm) && anchor == "bottomleft")
    plot <- patchwork::wrap_plots(patchwork::plot_spacer(), patchwork::plot_spacer(), plot, patchwork::plot_spacer(),
                                  ncol = 2) +
      patchwork::plot_layout(widths = grid::unit(c(panel_mm[1], 1), c("mm", "null")),
                             heights = grid::unit(c(1, panel_mm[2]), c("null", "mm")))
  w <- width_mm / 25.4; h <- height_mm / 25.4
  svglite::svglite(paste0(base_name, ".svg"), width = w, height = h); print(plot); grDevices::dev.off()
  grDevices::cairo_pdf(paste0(base_name, ".pdf"), width = w, height = h, family = JOURNAL_FONT)
  print(plot); grDevices::dev.off()
  ragg::agg_png(paste0(base_name, ".png"), width = w, height = h, units = "in", res = dpi)
  print(plot); grDevices::dev.off()
  invisible(base_name)
}
