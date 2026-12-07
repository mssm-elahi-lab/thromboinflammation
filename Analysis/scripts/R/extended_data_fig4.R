# Extended Data Fig. 4 a-d: fibrinogen chain (FGA, FGB, FGG) expression in the adult human brain.
# Data: Wälchli et al. human brain vascular atlas (scRNA-seq Seurat object); UMAP with cell clusters.
# Two steps, because the Seurat object needs a large-memory machine:
#   1. export (needs Seurat): Rscript extended_data_fig4.R export <seurat.rds> <out.csv.gz>
#      one row per cell: UMAP coordinates, cluster and log-normalised FGA/FGB/FGG; no identifiers.
#   2. draw (local): Rscript extended_data_fig4.R draw [table.csv.gz]
#      writes SVG + PDF + PNG per panel to Results/Figures/Supplementary/.
# Run from Analysis/scripts/R.

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[[1]] else "draw"

DEFAULT_TABLE <- "../../../Results/scrnaseq/data/ED4_walchli_umap_fibrinogen.csv.gz"
GENES <- c("FGA", "FGB", "FGG")

# ---- 1. export ---------------------------------------------------------------------
if (mode == "export") {
  suppressPackageStartupMessages(library(Seurat))
  rds <- args[[2]]; out <- args[[3]]
  obj <- readRDS(rds)
  DefaultAssay(obj) <- "RNA"
  emb <- Embeddings(obj, "umap")[, 1:2]
  # RNA assay, "data" slot (log-normalised)
  m <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "data"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "data"))
  missing <- setdiff(GENES, rownames(m))
  if (length(missing)) stop("genes not in RNA assay: ", paste(missing, collapse = ", "))
  expr <- as.data.frame(t(as.matrix(m[GENES, rownames(emb), drop = FALSE])))
  tab <- data.frame(umap_1 = emb[, 1], umap_2 = emb[, 2],
                    cluster = as.character(obj$Cellclusters),
                    expr[rownames(emb), GENES, drop = FALSE],
                    row.names = NULL, check.names = FALSE)
  set.seed(42)
  tab <- tab[sample(nrow(tab)), ]   # shuffle so row order carries no cell identity
  data.table::fwrite(tab, out)
  cat("cells:", nrow(tab), " clusters:", length(unique(tab$cluster)), "\n")
  for (g in GENES) cat(g, "cells > 0:", sum(tab[[g]] > 0), " max:", signif(max(tab[[g]]), 3), "\n")
  quit(save = "no")
}

# ---- 2. draw -----------------------------------------------------------------------
suppressPackageStartupMessages({ library(ggplot2); library(ggrastr) })
source("../helpers/R/journal_style.R")

table_path <- if (length(args) >= 2) args[[2]] else DEFAULT_TABLE
tab <- utils::read.csv(gzfile(table_path), check.names = FALSE)
out_dir <- "../../../Results/Figures/Supplementary"
base <- function(letter, stem) file.path(out_dir, sprintf("Extended Data Figure 4 - %s - %s", letter, stem))

# Slots: a 2 x 2 grid, 183 mm wide.
PAGE_W <- 183; SLOT_W <- PAGE_W / 2; SLOT_H <- 65
PT_SIZE <- 0.15     # point diameter (mm) for ~80,000 cells at print size
POS_SIZE <- 0.8     # expressing cells in b-d
RASTER_DPI <- 600
UMAP_MM <- c(60, 49.3)  # plot area for a-d, leaving room for the legend (UMAP aspect 1.218)

umap_axes <- list(
  labs(x = "UMAP 1", y = "UMAP 2"),
  coord_fixed(),
  theme_journal(legend_position = "right"),
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        axis.title.x = element_text(margin = margin(t = 2)),     # 2 pt between the axis and its title
        axis.title.y = element_text(margin = margin(r = 2)),
        legend.key.size = grid::unit(5, "pt"),
        legend.key.spacing.y = grid::unit(2.5, "pt"),   # two-line names stay with their own dot
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(2, "pt"))
)

# a: cell clusters
n_cl <- length(unique(tab$cluster))
cl_cols <- setNames(scales::hue_pal()(n_cl), sort(unique(tab$cluster)))
p_a <- ggplot(tab, aes(umap_1, umap_2, colour = cluster)) +
  rasterise(geom_point(size = PT_SIZE, stroke = 0, shape = 16), dpi = RASTER_DPI) +
  scale_colour_manual(values = cl_cols, name = NULL,
                      # sentence case, long names on two lines so the legend leaves the plot its full width
                      labels = function(x) stringr::str_wrap(sub("^(\\S+ and )M", "\\1m", x), 16)) +
  guides(colour = guide_legend(override.aes = list(size = 1.2), ncol = 1, byrow = TRUE)) +   # byrow: key spacing applies
  ggtitle("Cell clusters") + umap_axes

# b-d: one fibrinogen chain each; expressing cells drawn last so none is hidden
chain_title <- c(FGA = "FGA (fibrinogen α chain)",
                 FGB = "FGB (fibrinogen β chain)",
                 FGG = "FGG (fibrinogen γ chain)")
feature_panel <- function(g) {
  d <- tab[order(tab[[g]]), c("umap_1", "umap_2", g)]
  names(d)[3] <- "expr"
  # Few cells express any chain, so expressing cells are drawn on top at POS_SIZE.
  ggplot(d, aes(umap_1, umap_2, colour = expr)) +
    rasterise(geom_point(data = d[d$expr == 0, ], size = PT_SIZE, stroke = 0, shape = 16), dpi = RASTER_DPI) +
    geom_point(data = d[d$expr > 0, ], size = POS_SIZE, stroke = 0, shape = 16) +
    scale_colour_gradient(low = "grey85", high = "#2c3e9e", name = "Expression",
                          limits = c(0, max(d$expr, 1e-9))) +
    guides(colour = guide_colourbar(barwidth = grid::unit(3, "pt"), barheight = grid::unit(28, "pt"),
                                    title.position = "top")) +
    ggtitle(chain_title[[g]]) + umap_axes +
    theme(plot.title = element_text(face = "plain"))
}

save_journal_panel(p_a, base("A", "Cell_Clusters_UMAP"), SLOT_W, SLOT_H, panel_mm = UMAP_MM, anchor = "bottomleft")
save_journal_panel(feature_panel("FGA"), base("B", "FGA_UMAP"), SLOT_W, SLOT_H, panel_mm = UMAP_MM, anchor = "bottomleft")
save_journal_panel(feature_panel("FGB"), base("C", "FGB_UMAP"), SLOT_W, SLOT_H, panel_mm = UMAP_MM, anchor = "bottomleft")
save_journal_panel(feature_panel("FGG"), base("D", "FGG_UMAP"), SLOT_W, SLOT_H, panel_mm = UMAP_MM, anchor = "bottomleft")
cat("ED4 panels written to", normalizePath(out_dir), "\n")
