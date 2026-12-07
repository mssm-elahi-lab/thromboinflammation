# Fig. 4e: validated mediator expression across CNS cell types in the Walchli et al. brain vasculature atlas,
# relative to each gene's median across cell types (log1p of summed expression per cell type).
# Reads the table written by "Analysis - scRNAseq Heatmap - Walchli.R" (Results/scrnaseq/data/
# Fig4e_walchli_median_centered.csv), so the panel can be redrawn without the Seurat object.
# Genes and cell types are ordered by complete-linkage clustering on Euclidean distance, as in that script.
# Run from the repo root:  Rscript Analysis/scripts/R/figure_4e.R

suppressPackageStartupMessages(library(ggplot2))

ROOT <- normalizePath(".")
stopifnot(file.exists(file.path(ROOT, "Analysis/scripts/helpers/R/journal_style.R")))
source(file.path(ROOT, "Analysis/scripts/helpers/R/journal_style.R"))
IN <- file.path(ROOT, "Results/scrnaseq/data/Fig4e_walchli_median_centered.csv")
OUT <- file.path(ROOT, "Results/Figures/Main/Figure 4 - E - Mediator Expression by Cell Type")

m <- as.matrix(read.csv(IN, row.names = 1, check.names = FALSE))   # genes x cell types
gene_order <- rownames(m)[hclust(dist(m), method = "complete")$order]
cell_order <- colnames(m)[hclust(dist(t(m)), method = "complete")$order]

df <- data.frame(gene = rep(rownames(m), ncol(m)), cell = rep(colnames(m), each = nrow(m)),
                 value = as.vector(m))
df$gene <- factor(df$gene, levels = gene_order)
df$cell <- factor(df$cell, levels = rev(cell_order))                  # first cluster at the top

lim <- max(abs(m))                                                     # symmetric scale around the median
breaks <- seq(-2 * floor(lim / 2), 2 * floor(lim / 2), by = 2)
minus <- function(x) sub("^-", "–", format(x, trim = TRUE))       # en dash, as the journal sets negatives

CELL_MM <- c(3.3, 2.83)                                                # column and row size; columns widened to fill the figure row
p <- ggplot(df, aes(gene, cell, fill = value)) +
  geom_tile() +
  scale_fill_gradientn(colours = c("#5DADE2", "white", "#F4D03F"), limits = c(-lim, lim),
                       breaks = breaks, labels = minus, name = "Relative to median") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0), position = "right") +
  guides(fill = guide_colourbar(title.position = "right", title.hjust = 0.5,
                                theme = theme(legend.key.width = unit(0.61, "mm"),   # drawn 3x wide: a 1.85 mm (5.2 pt) bar
                                              legend.key.height = unit(29.7, "mm"),
                                              legend.ticks = element_line(colour = "black", linewidth = 0.25),
                                              legend.ticks.length = unit(0.6, "mm"),
                                              legend.frame = element_blank()))) +
  labs(x = NULL, y = NULL, title = "Validated mediator expression in CNS cell types\n(scRNA-seq)") +
  theme_void(base_family = JOURNAL_FONT) +
  theme(axis.text.x = element_text(size = 5.5, angle = 90, hjust = 1, vjust = 0.5, face = "italic",
                                   margin = margin(t = 1)),
        axis.text.y.right = element_text(size = 5.5, hjust = 0, margin = margin(l = 1.5)),
        legend.title = element_text(size = 6.5, angle = -90),
        legend.text = element_text(size = 5.5),
        plot.title = element_text(size = 5.5, hjust = 0.5, lineheight = 1.1, margin = margin(b = 2)))

save_journal_panel(p, OUT, 206, 58, panel_mm = c(nrow(m) * CELL_MM[1], ncol(m) * CELL_MM[2]))
cat(sprintf("Fig. 4e: %d genes x %d cell types; colour scale +/-%.2f, ticks %s\n",
            nrow(m), ncol(m), lim, paste(minus(breaks), collapse = " ")))
