#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript plot_combined_IFN_expression.R <source_data.xlsx> [output_directory]")
}

input_file <- args[1]
output_dir <- if (length(args) >= 2) args[2] else dirname(normalizePath(input_file))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

df <- read_excel(input_file, sheet = 1)

required_cols <- c("seurat_clusters", "IFN_sum")
missing_cols <- setdiff(required_cols, colnames(df))
if (length(missing_cols) > 0) {
  stop("Missing columns: ", paste(missing_cols, collapse = ", "))
}

df$seurat_clusters <- factor(df$seurat_clusters)

theme_plot <- theme_minimal(base_family = "Helvetica") +
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ymin <- min(df$IFN_sum, na.rm = TRUE)
ymax <- max(df$IFN_sum, na.rm = TRUE)

p <- ggplot(df, aes(x = seurat_clusters, y = IFN_sum, fill = seurat_clusters)) +
  geom_violin(scale = "width", adjust = 1.2, color = "black", alpha = 0.9) +
  geom_jitter(size = 0.6, alpha = 0.5, width = 0.25) +
  scale_y_continuous(limits = c(ymin - 0.15, ymax + 0.1)) +
  labs(
    title = "Combined IFN expression (IFNB1 + IFNL1/2/3)",
    x = "Cluster",
    y = "Expression Level"
  ) +
  theme_plot

ggsave(file.path(output_dir, "combined_IFN_expression_by_cluster.png"), p, width = 8, height = 6, dpi = 600)
ggsave(file.path(output_dir, "combined_IFN_expression_by_cluster.pdf"), p, width = 8, height = 6, device = cairo_pdf)
