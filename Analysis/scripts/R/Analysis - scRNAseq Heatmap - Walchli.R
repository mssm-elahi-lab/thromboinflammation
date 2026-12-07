# scRNA-seq Cell Type Expression Heatmap - Walchli Dataset
# Human Brain Vasculature Atlas (Walchli et al.)
# 
# Purpose: Generate cell-type expression heatmaps for validated mediators
# Output: Main figure showing mediator expression across neurovascular cell types
#
# Methodology:
# - One-vs-rest differential expression (FindMarkers, Wilcoxon test)
# - Three scaling methods:
#   1. Min-max scaling: White (#FFFFFF) to Green (#00c697)
#   2. Median-centered: Blue (#5DADE2) to Yellow (#F4D03F)
#   3. Z-score scaling: Blue (#5DADE2) to Yellow (#F4D03F) [RECOMMENDED]
# - Each scaling method saved with and without significance filtering
# - Hypergeometric enrichment test for cell-type specificity
# - All heatmaps saved in PDF, PNG, and SVG formats

library(Seurat)
library(SeuratDisk)
library(pheatmap)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(writexl)

# Source helper to load validated mediators dynamically
# Get script directory for robust path resolution
script_dir <- tryCatch({
  dirname(sys.frame(1)$ofile)
}, error = function(e) {
  # Fallback: assume running from Analysis/scripts/R/
  getwd()
})
helper_path <- file.path(script_dir, "helpers", "load_validated_mediators.R")

# If that doesn't work, try common locations
if (!file.exists(helper_path)) {
  helper_path <- "helpers/load_validated_mediators.R"
}
if (!file.exists(helper_path)) {
  helper_path <- file.path(Sys.getenv("THROMBO_ROOT", here::here()), "Analysis/scripts/R/helpers/load_validated_mediators.R")
}
source(helper_path)

# CONFIGURATION

# Data paths (HPC)
SEURAT_PATH <- file.path(Sys.getenv("THROMBO_ROOT", here::here()), "Data/Misc/scRNAseq/walchli_object.h5Seurat")

# Output paths (absolute HPC paths - works from any directory)
BASE_DIR <- Sys.getenv("THROMBO_ROOT", here::here())
OUTPUT_DIR <- file.path(BASE_DIR, "Results/scrnaseq/data")
FIGURE_DIR <- file.path(BASE_DIR, "Results/figures/main")
TABLE_DIR <- file.path(BASE_DIR, "Results/tables/supplementary")

# Create directories
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUTPUT_DIR, "DE_results"), showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURE_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)

# Color palettes (consistent across all heatmap scripts)
MINMAX_PALETTE <- colorRampPalette(c("white", "#00c697"))(100)  # White to Green
DIVERGING_PALETTE <- colorRampPalette(c("#5DADE2", "white", "#F4D03F"))(100)  # Blue to Yellow (used for both median & z-score)

# LOAD VALIDATED MEDIATORS DYNAMICALLY

cat("=== Loading Validated Mediators ===\n")
validated_markers <- load_validated_mediator_genes()
cat(sprintf("Loaded %d validated mediator genes\n", length(validated_markers)))

# LOAD AND PREPARE SEURAT OBJECT

cat("\n=== Loading Seurat Object ===\n")
seurat_obj_original <- LoadH5Seurat(SEURAT_PATH, cleanup = TRUE)
DefaultAssay(seurat_obj_original) <- "RNA"

# NORMALIZE THE FULL DATASET FIRST - critical for proper scaling
cat("Normalizing data...\n")
seurat_obj_original <- NormalizeData(seurat_obj_original, verbose = FALSE)

# Check which markers exist in the data
markers_in_data <- validated_markers[validated_markers %in% rownames(seurat_obj_original)]
markers_missing <- validated_markers[!validated_markers %in% rownames(seurat_obj_original)]

cat(sprintf("Markers found in dataset: %d / %d\n", length(markers_in_data), length(validated_markers)))
if (length(markers_missing) > 0) {
  cat(sprintf("Missing markers: %s\n", paste(markers_missing, collapse = ", ")))
}

# Subset to markers of interest
seurat_obj <- subset(seurat_obj_original, features = markers_in_data)

# Set identity to cell clusters
Idents(seurat_obj) <- "Cellclusters"
cell_clusters <- sort(unique(seurat_obj$Cellclusters))
cat(sprintf("Cell clusters: %d\n", length(cell_clusters)))

# ONE-VS-REST DIFFERENTIAL EXPRESSION ANALYSIS

cat("\n=== Running One-vs-Rest Differential Expression ===\n")

de_results <- list()
sig_matrix <- matrix(0, nrow = length(markers_in_data), ncol = length(cell_clusters))
rownames(sig_matrix) <- markers_in_data
colnames(sig_matrix) <- cell_clusters

for (cluster in cell_clusters) {
  cat(sprintf("  Processing cluster: %s\n", cluster))
  
  tryCatch({
    cluster_markers <- FindMarkers(
      seurat_obj,
      ident.1 = cluster,
      only.pos = TRUE,
      min.pct = 0.1,
      logfc.threshold = 0,
      verbose = FALSE
    )
    
    if (nrow(cluster_markers) > 0) {
      cluster_markers$cluster <- cluster
      cluster_markers$gene <- rownames(cluster_markers)
      de_results[[as.character(cluster)]] <- cluster_markers
      
      # Update significance matrix
      for (gene in rownames(cluster_markers)) {
        if (cluster_markers[gene, "p_val_adj"] < 0.05) {
          sig_matrix[gene, cluster] <- 1
        }
      }
    }
  }, error = function(e) {
    cat(sprintf("    Error: %s\n", e$message))
  })
}

# CALCULATE AVERAGE EXPRESSION

cat("\n=== Calculating Average Expression ===\n")

avg_expr <- AggregateExpression(
  seurat_obj,
  features = markers_in_data,
  group.by = "Cellclusters"
)$RNA

# PREPARE HEATMAP DATA

cat("\n=== Preparing Heatmap Data ===\n")

# Log transform
log_expr <- log1p(avg_expr)

# APPROACH 1: Min-max scaling (0 to 1) - for expression heatmap
expr_minmax <- t(apply(log_expr, 1, function(x) {
  if (max(x) == min(x)) {
    rep(0.5, length(x))
  } else {
    (x - min(x)) / (max(x) - min(x))
  }
}))

# APPROACH 2: Median-centered (for up/down regulation heatmap)
expr_median_centered <- t(apply(log_expr, 1, function(x) {
  x - median(x)
}))
# Fig. 4e is drawn from this table by figure_4e.R (genes x cell types)
write.csv(formatC(expr_median_centered, digits = 17, format = "g"),   # full precision
          file.path(OUTPUT_DIR, "Fig4e_walchli_median_centered.csv"), quote = FALSE)

# APPROACH 3: Z-score scaling (most standard for scRNA-seq heatmaps)
expr_zscore <- t(apply(log_expr, 1, function(x) {
  if (sd(x) == 0) {
    rep(0, length(x))
  } else {
    (x - mean(x)) / sd(x)
  }
}))

# Create significance-masked versions (set non-significant to neutral value, not NA)
# This keeps all genes in the heatmap but shows non-significant as neutral color
masked_minmax <- expr_minmax
masked_minmax[sig_matrix == 0] <- 0  # Will show as white (lowest on scale)

masked_median <- expr_median_centered
masked_median[sig_matrix == 0] <- 0  # Will show as white (center of diverging scale)

masked_zscore <- expr_zscore
masked_zscore[sig_matrix == 0] <- 0  # Will show as white (center of diverging scale)

# Keep ALL genes - do not filter out genes without significant expression
# This ensures the heatmap shows all validated mediators
nonzero_rows <- rowSums(sig_matrix != 0) > 0
cat(sprintf("Total genes in heatmap: %d\n", nrow(expr_minmax)))
cat(sprintf("Genes with significant expression in ≥1 cluster: %d\n", sum(nonzero_rows)))

# CREATE HEATMAPS

cat("\n=== Creating Heatmaps ===\n")

# Helper function to save heatmap in all formats (PDF, PNG, SVG)
save_heatmap <- function(data, palette, breaks, title, base_filename, output_dir,
                         width = 20, height = 16, na_col = "grey90") {
  
  # Common pheatmap parameters
  make_heatmap <- function() {
    pheatmap(
      t(data),
      color = palette,
      breaks = breaks,
      cluster_rows = TRUE,
      cluster_cols = TRUE,
      fontsize = 10,
      fontsize_row = 9,
      fontsize_col = 8,
      main = title,
      angle_col = 45,
      border_color = NA,
      cellwidth = 12,
      cellheight = 12,
      na_col = na_col
    )
  }
  
  # PDF
  pdf(file.path(output_dir, paste0(base_filename, ".pdf")), width = width, height = height)
  make_heatmap()
  dev.off()
  
  # PNG
  png(file.path(output_dir, paste0(base_filename, ".png")), 
      width = width, height = height, units = "in", res = 600)
  make_heatmap()
  dev.off()
  
  # SVG
  svg(file.path(output_dir, paste0(base_filename, ".svg")), width = width, height = height)
  make_heatmap()
  dev.off()
  
  cat(sprintf("  Saved: %s (.pdf/.png/.svg)\n", base_filename))
}

# Calculate breaks for each scaling method
minmax_breaks <- seq(0, 1, length.out = 101)

# For median-centered: use symmetric breaks around 0
max_abs_median_sig <- max(abs(masked_median), na.rm = TRUE)
max_abs_median_all <- max(abs(expr_median_centered), na.rm = TRUE)
median_breaks_sig <- seq(-max_abs_median_sig, max_abs_median_sig, length.out = 101)
median_breaks_all <- seq(-max_abs_median_all, max_abs_median_all, length.out = 101)

# For z-score: cap at ±3 SD for better visualization
zscore_breaks <- seq(-3, 3, length.out = 101)

# HEATMAP SET 1: MIN-MAX SCALING

cat("\n--- Min-Max Scaling Heatmaps ---\n")

# 1a. Min-max, significance-filtered (non-significant shown as white)
save_heatmap(
  data = masked_minmax,
  palette = MINMAX_PALETTE,
  breaks = minmax_breaks,
  title = "Validated Mediator Expression (Min-Max, Significant Only)\n(Walchli et al. Human Brain Vasculature Atlas)",
  base_filename = "Figure 4 - E - Walchli_CellType_Expression_MinMax_Significant",
  output_dir = FIGURE_DIR
)

# 1b. Min-max, all genes (no significance filter)
save_heatmap(
  data = expr_minmax,
  palette = MINMAX_PALETTE,
  breaks = minmax_breaks,
  title = "Validated Mediator Expression (Min-Max, All Genes)\n(Walchli et al. Human Brain Vasculature Atlas)",
  base_filename = "Figure 4 - E - Walchli_CellType_Expression_MinMax_All",
  output_dir = FIGURE_DIR
)

# HEATMAP SET 2: MEDIAN-CENTERED SCALING

cat("\n--- Median-Centered Scaling Heatmaps ---\n")

# 2a. Median-centered, significance-filtered (non-significant shown as white)
save_heatmap(
  data = masked_median,
  palette = DIVERGING_PALETTE,
  breaks = median_breaks_sig,
  title = "Validated Mediator Expression (Median-Centered, Significant Only)\n(Walchli et al. Human Brain Vasculature Atlas)",
  base_filename = "Figure 4 - E - Walchli_CellType_Expression_MedianCentered_Significant",
  output_dir = FIGURE_DIR
)

# 2b. Median-centered, all genes (no significance filter)
save_heatmap(
  data = expr_median_centered,
  palette = DIVERGING_PALETTE,
  breaks = median_breaks_all,
  title = "Validated Mediator Expression (Median-Centered, All Genes)\n(Walchli et al. Human Brain Vasculature Atlas)",
  base_filename = "Figure 4 - E - Walchli_CellType_Expression_MedianCentered_All",
  output_dir = FIGURE_DIR
)

# HEATMAP SET 3: Z-SCORE SCALING (MOST STANDARD)

cat("\n--- Z-Score Scaling Heatmaps ---\n")

# 3a. Z-score, significance-filtered (non-significant shown as white)
save_heatmap(
  data = masked_zscore,
  palette = DIVERGING_PALETTE,
  breaks = zscore_breaks,
  title = "Validated Mediator Expression (Z-Score, Significant Only)\n(Walchli et al. Human Brain Vasculature Atlas)",
  base_filename = "Figure 4 - E - Walchli_CellType_Expression_ZScore_Significant",
  output_dir = FIGURE_DIR
)

# 3b. Z-score, all genes (no significance filter)
save_heatmap(
  data = expr_zscore,
  palette = DIVERGING_PALETTE,
  breaks = zscore_breaks,
  title = "Validated Mediator Expression (Z-Score, All Genes)\n(Walchli et al. Human Brain Vasculature Atlas)",
  base_filename = "Figure 4 - E - Walchli_CellType_Expression_ZScore_All",
  output_dir = FIGURE_DIR
)


cat("\n=== Creating Top 5 Cell Types Summary ===\n")

# Combine all DE results
all_de_results <- bind_rows(de_results, .id = "cell_type")

# For each gene, rank cell types by significance and effect size
top5_summary <- all_de_results %>%
  filter(p_val_adj < 0.05) %>%
  group_by(gene) %>%
  arrange(p_val_adj, desc(avg_log2FC)) %>%
  mutate(rank = row_number()) %>%
  filter(rank <= 5) %>%
  select(gene, rank, cell_type, p_val_adj, avg_log2FC, pct.1, pct.2) %>%
  mutate(
    enrichment_ratio = pct.1 / (pct.2 + 0.01),
    specificity = ifelse(enrichment_ratio > 5, "High", 
                         ifelse(enrichment_ratio > 2, "Moderate", "Low"))
  ) %>%
  ungroup()

# Create wide format for easy viewing
top5_wide <- top5_summary %>%
  select(gene, rank, cell_type, p_val_adj, enrichment_ratio) %>%
  pivot_wider(
    names_from = rank,
    values_from = c(cell_type, p_val_adj, enrichment_ratio),
    names_glue = "{.value}_rank{rank}"
  )

# Gene-level summary
gene_summary <- top5_summary %>%
  group_by(gene) %>%
  summarise(
    n_cell_types = n(),
    primary_cell_type = first(cell_type),
    primary_p_val = first(p_val_adj),
    primary_enrichment = first(enrichment_ratio),
    all_cell_types = paste(cell_type, collapse = ", "),
    is_specific = n() == 1,
    is_multi_cellular = n() >= 3
  ) %>%
  arrange(primary_p_val)

cat(sprintf("Genes with cell-type assignments: %d\n", nrow(gene_summary)))
cat(sprintf("Cell-type specific genes: %d\n", sum(gene_summary$is_specific)))
cat(sprintf("Multi-cellular genes (≥3 types): %d\n", sum(gene_summary$is_multi_cellular)))

# 
# Question: Are our validated mediators MORE LIKELY to be significantly expressed
# in a given cell type compared to random genes from the genome?
#
# For each cell type, we test:
#   - What fraction of ALL genes in the dataset are significantly expressed here?
#   - What fraction of OUR MEDIATORS are significantly expressed here?
#   - Is the mediator fraction significantly higher than expected by chance?
#
# This identifies cell types where mediators show PREFERENTIAL expression.

cat("\n=== Running Hypergeometric Enrichment Test ===\n")
cat("Testing: Are mediators preferentially expressed in specific cell types?\n")

# First, run DE analysis on ALL genes (not just mediators) to get background rates
# We need to know what % of all genes are significant in each cell type
cat("\nRunning genome-wide DE to establish background rates...\n")

# Get all genes in the dataset
all_genes_in_dataset <- rownames(seurat_obj_original)
n_total_genes <- length(all_genes_in_dataset)
cat(sprintf("Total genes in dataset: %d\n", n_total_genes))
cat(sprintf("Validated mediators found in dataset: %d\n", length(markers_in_data)))

# For background, we need genome-wide DE results
# Run FindAllMarkers on the FULL dataset (not subset)
cat("\nRunning FindAllMarkers on full dataset for background...\n")
Idents(seurat_obj_original) <- "Cellclusters"

all_markers_full <- FindAllMarkers(
  seurat_obj_original,
  only.pos = TRUE,
  min.pct = 0.1,
  logfc.threshold = 0,
  verbose = FALSE
)

# Count significant genes per cell type (background)
background_sig_counts <- all_markers_full %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  summarise(n_sig_genes_background = n_distinct(gene)) %>%
  rename(cell_type = cluster)

cat("\nBackground significant genes per cell type:\n")
print(background_sig_counts)

# Count mediators significant per cell type
mediator_sig_counts <- all_de_results %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cell_type) %>%
  summarise(n_sig_mediators = n_distinct(gene))

# Run hypergeometric test for each cell type
# Question: Given that X% of all genes are significant in this cell type,
#           is the % of mediators that are significant higher than expected?
hypergeom_results <- data.frame()

for (ct in unique(c(background_sig_counts$cell_type, mediator_sig_counts$cell_type))) {
  
  # Background: how many genes total are significant in this cell type?
  n_sig_background <- background_sig_counts %>%
    filter(cell_type == ct) %>%
    pull(n_sig_genes_background)
  if (length(n_sig_background) == 0) n_sig_background <- 0
  
  # Mediators: how many of our mediators are significant in this cell type?
  n_sig_mediators <- mediator_sig_counts %>%
    filter(cell_type == ct) %>%
    pull(n_sig_mediators)
  if (length(n_sig_mediators) == 0) n_sig_mediators <- 0
  
  # Hypergeometric test:
  # Population: all genes in dataset (N = n_total_genes)
  # Successes in population: genes significant in this cell type (K = n_sig_background)
  # Sample size: our mediators (n = length(markers_in_data))
  # Successes in sample: mediators significant in this cell type (k = n_sig_mediators)
  #
  # Question: If we randomly drew 47 genes, how likely would we get >= n_sig_mediators
  #           that are significant in this cell type?
  
  # phyper(q, m, n, k) where:
  # q = number of successes in sample - 1 (for P(X >= q+1))
  # m = number of successes in population (genes sig in this cell type)
  # n = number of failures in population (genes NOT sig in this cell type)
  # k = sample size (number of mediators)
  
  p_val <- phyper(
    q = n_sig_mediators - 1,
    m = n_sig_background,
    n = n_total_genes - n_sig_background,
    k = length(markers_in_data),
    lower.tail = FALSE
  )
  
  # Expected number of mediators significant by chance
  expected <- length(markers_in_data) * n_sig_background / n_total_genes
  
  # Fold enrichment
  fold_enrichment <- ifelse(expected > 0, n_sig_mediators / expected, NA)
  
  # Background rate (% of all genes significant in this cell type)
  background_rate <- n_sig_background / n_total_genes * 100
  
  # Mediator rate (% of mediators significant in this cell type)
  mediator_rate <- n_sig_mediators / length(markers_in_data) * 100
  
  hypergeom_results <- rbind(hypergeom_results, data.frame(
    cell_type = ct,
    n_sig_mediators = n_sig_mediators,
    n_total_mediators = length(markers_in_data),
    mediator_rate_pct = round(mediator_rate, 1),
    n_sig_background = n_sig_background,
    n_total_genes = n_total_genes,
    background_rate_pct = round(background_rate, 1),
    expected_mediators = round(expected, 2),
    fold_enrichment = round(fold_enrichment, 2),
    p_value = p_val,
    stringsAsFactors = FALSE
  ))
}

# Adjust for multiple testing
hypergeom_results$p_adj <- p.adjust(hypergeom_results$p_value, method = "BH")
hypergeom_results$significant <- hypergeom_results$p_adj < 0.05

# Sort by fold enrichment
hypergeom_results <- hypergeom_results %>%
  arrange(desc(fold_enrichment))

cat("\n=== Hypergeometric Enrichment Results ===\n")
cat("Testing if mediators are PREFERENTIALLY expressed in each cell type\n")
cat("(compared to background rate of all genes)\n\n")

print(hypergeom_results %>% 
        select(cell_type, n_sig_mediators, mediator_rate_pct, 
               background_rate_pct, fold_enrichment, p_adj, significant))

cat("\nCell types with SIGNIFICANT enrichment for mediators:\n")
sig_enriched <- hypergeom_results %>% filter(significant)
if (nrow(sig_enriched) > 0) {
  print(sig_enriched %>% select(cell_type, n_sig_mediators, fold_enrichment, p_adj))
} else {
  cat("No cell types show significant preferential expression of mediators.\n")
  cat("This suggests mediators are broadly expressed across cell types.\n")
}

# SAVE OUTPUTS

cat("\n=== Saving Outputs ===\n")

# DE results (compatible with existing notebooks)
write.csv(all_de_results, 
          file.path(OUTPUT_DIR, "DE_results", "DE_results_all_cell_types_combined.csv"),
          row.names = FALSE)

# Top 5 cell types per gene
write.csv(top5_summary,
          file.path(OUTPUT_DIR, "DE_results", "Top5_CellTypes_per_Gene_Long.csv"),
          row.names = FALSE)

write.csv(top5_wide,
          file.path(OUTPUT_DIR, "DE_results", "Top5_CellTypes_per_Gene_Wide.csv"),
          row.names = FALSE)

write.csv(gene_summary,
          file.path(OUTPUT_DIR, "DE_results", "Gene_CellType_Summary.csv"),
          row.names = FALSE)

# Hypergeometric enrichment results
write.csv(hypergeom_results,
          file.path(OUTPUT_DIR, "DE_results", "Hypergeometric_Enrichment_Results.csv"),
          row.names = FALSE)

# Excel workbook for Supplementary Table 24 - Cell Type DE Results
de_results_output <- list(
  "DE_Results_All" = all_de_results,
  "Gene_Summary" = gene_summary,
  "Top5_CellTypes_Long" = top5_summary,
  "Top5_CellTypes_Wide" = top5_wide,
  "Methods" = data.frame(
    Parameter = c("Dataset", "N_Validated_Mediators", "N_Found_in_Data", 
                  "DE_Method", "Significance_Threshold"),
    Value = c("Walchli et al. Human Brain Vasculature Atlas",
              length(validated_markers),
              length(markers_in_data),
              "Wilcoxon rank-sum (one-vs-rest)",
              "Bonferroni-adjusted P < 0.05")
  )
)

write_xlsx(de_results_output,
           file.path(TABLE_DIR, "Supplementary Table 24 - Cell Type Differential Expression.xlsx"))

# Save genome-wide DE results for transparency
write.csv(all_markers_full,
          file.path(OUTPUT_DIR, "DE_results", "DE_results_genome_wide_background.csv"),
          row.names = FALSE)

# Excel workbook for Supplementary Table 25 - Hypergeometric Enrichment
enrichment_output <- list(
  "Hypergeometric_Enrichment" = hypergeom_results,
  "Background_Sig_Counts" = background_sig_counts,
  "Methods" = data.frame(
    Parameter = c("Test", "Total_Genes_in_Dataset", "N_Validated_Mediators", "Correction", "Description"),
    Value = c("Hypergeometric enrichment test",
              as.character(n_total_genes),
              as.character(length(markers_in_data)),
              "Benjamini-Hochberg FDR",
              "Tests if mediators are preferentially expressed in each cell type compared to genome-wide background rate")
  )
)

write_xlsx(enrichment_output,
           file.path(TABLE_DIR, "Supplementary Table 25 - Cell Type Hypergeometric Enrichment.xlsx"))

# SUMMARY

cat("\n========================================\n")
cat("WALCHLI HEATMAP ANALYSIS COMPLETE\n")
cat("========================================\n\n")

cat("DATASET: Walchli et al. Human Brain Vasculature Atlas\n\n")

cat("VALIDATED MEDIATORS:\n")
cat(sprintf("  - Total validated: %d genes\n", length(validated_markers)))
cat(sprintf("  - Found in dataset: %d genes\n", length(markers_in_data)))
cat(sprintf("  - With significant expression: %d genes\n", sum(nonzero_rows)))

cat("\nCELL TYPE ASSIGNMENTS:\n")
cat(sprintf("  - Cell-type specific: %d genes\n", sum(gene_summary$is_specific)))
cat(sprintf("  - Multi-cellular (≥3 types): %d genes\n", sum(gene_summary$is_multi_cellular)))

cat("\nGENOME-WIDE BACKGROUND:\n")
cat(sprintf("  - Total genes in dataset: %d\n", n_total_genes))
cat(sprintf("  - Genome-wide DE results saved for transparency\n"))

cat("\nHYPERGEOMETRIC ENRICHMENT:\n")
cat(sprintf("  - Cell types tested: %d\n", nrow(hypergeom_results)))
cat(sprintf("  - Significantly enriched (FDR < 0.05): %d\n", sum(hypergeom_results$significant)))

cat("\nOUTPUT FILES:\n")
cat("\n  Figure 4 - E Heatmaps (PDF/PNG/SVG):\n")
cat(sprintf("    - %s\n", file.path(FIGURE_DIR, "Figure 4 - E - Walchli_CellType_Expression_MinMax_Significant.*")))
cat(sprintf("    - %s\n", file.path(FIGURE_DIR, "Figure 4 - E - Walchli_CellType_Expression_MinMax_All.*")))
cat(sprintf("    - %s\n", file.path(FIGURE_DIR, "Figure 4 - E - Walchli_CellType_Expression_MedianCentered_Significant.*")))
cat(sprintf("    - %s\n", file.path(FIGURE_DIR, "Figure 4 - E - Walchli_CellType_Expression_MedianCentered_All.*")))
cat(sprintf("    - %s\n", file.path(FIGURE_DIR, "Figure 4 - E - Walchli_CellType_Expression_ZScore_Significant.*")))
cat(sprintf("    - %s\n", file.path(FIGURE_DIR, "Figure 4 - E - Walchli_CellType_Expression_ZScore_All.*")))
cat("\n  Supplementary Tables:\n")
cat(sprintf("    - %s\n", file.path(TABLE_DIR, "Supplementary Table 24 - Cell Type Differential Expression.xlsx")))
cat(sprintf("    - %s\n", file.path(TABLE_DIR, "Supplementary Table 25 - Cell Type Hypergeometric Enrichment.xlsx")))

cat("\n========================================\n")
