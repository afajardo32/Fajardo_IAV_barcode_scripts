#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(readr)
    library(pheatmap)
    library(grid)
    library(gridExtra)
    library(ggplot2)
    library(cowplot)
})

# ============================================================
# Viral heatmap from source-data table
#
# Usage:
#   Rscript make_viral_heatmap_from_source_data.R <input_wide_csv> <output_prefix>
#
# Input:
#   A wide CSV table with one row per viral gene and one column per group.
#   The first column must be named 'viral_gene'.
#
# Example:
#   viral_gene,0,1,2,3,IFNL+
#   PB2,0.12,-0.45,0.31,0.08,1.22
#   PB1,0.05,-0.18,0.44,-0.09,1.10
#
# Output:
#   <output_prefix>.png
#   <output_prefix>.pdf
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
    stop(
        "Usage: Rscript make_viral_heatmap_from_source_data.R <input_wide_csv> <output_prefix>\n",
        call. = FALSE
    )
}

input_csv <- args[1]
output_prefix <- args[2]

if (!file.exists(input_csv)) {
    stop("Input file not found: ", input_csv, call. = FALSE)
}

out_dir <- dirname(output_prefix)
if (!dir.exists(out_dir) && out_dir != ".") {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

png_out <- paste0(output_prefix, ".png")
pdf_out <- paste0(output_prefix, ".pdf")

# ===========================
# Font
# ===========================
if ("Helvetica" %in% names(pdfFonts())) {
    helv <- "Helvetica"
} else {
    helv <- "sans"
}

theme_set(theme_minimal(base_family = helv))

# ===========================
# Read source data
# ===========================
df <- read_csv(input_csv, show_col_types = FALSE)

if (!"viral_gene" %in% colnames(df)) {
    stop("Input CSV must contain a column named 'viral_gene'.", call. = FALSE)
}

if (ncol(df) < 2) {
    stop("Input CSV must contain at least one data column besides 'viral_gene'.", call. = FALSE)
}

mat <- as.matrix(df[, setdiff(colnames(df), "viral_gene"), drop = FALSE])
rownames(mat) <- df$viral_gene
storage.mode(mat) <- "numeric"

if (any(is.na(mat))) {
    warning("NA values detected in the heatmap matrix.")
}

# ===========================
# Color scale
# ===========================
zmin <- floor(min(mat, na.rm = TRUE))
zmax <- ceiling(max(mat, na.rm = TRUE))

if (!is.finite(zmin) || !is.finite(zmax)) {
    stop("Input matrix does not contain finite numeric values.", call. = FALSE)
}

if (zmin == zmax) {
    zmin <- zmin - 1
    zmax <- zmax + 1
}

heatmap_breaks <- seq(zmin, zmax, length.out = 101)
legend_breaks <- round(seq(zmin, zmax, length.out = 5), 2)
heatmap_palette <- colorRampPalette(c("blue", "white", "red"))(100)

# ===========================
# Custom legend
# ===========================
legend_df <- data.frame(
    x = seq(zmin, zmax, length.out = 100),
    y = 1,
    fill = seq(zmin, zmax, length.out = 100)
)

legend_plot <- ggplot(legend_df, aes(x = x, y = y, fill = fill)) +
    geom_tile() +
    scale_fill_gradientn(
        colours = heatmap_palette,
        limits = c(zmin, zmax),
        breaks = legend_breaks,
        name = "Z-score"
    ) +
    theme_minimal(base_family = helv) +
    theme(
        axis.title = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank(),
        legend.title = element_text(size = 10, face = "bold"),
        legend.text = element_text(size = 8),
        legend.position = "right",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA),
        plot.margin = margin(0, 0, 0, 0)
    )

g_legend <- cowplot::get_legend(legend_plot)

# ===========================
# Heatmap
# ===========================
ph <- pheatmap(
    mat,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    color = heatmap_palette,
    breaks = heatmap_breaks,
    fontsize_row = 11,
    fontsize_col = 10,
    labels_col = colnames(mat),
    angle_col = 0,
    border_color = "grey90",
    legend = FALSE,
    fontsize = 11,
    silent = TRUE
)

heatmap_grob <- ph$gtable

final_plot <- arrangeGrob(
    heatmap_grob,
    g_legend,
    ncol = 2,
    widths = c(4, 0.6)
)

# ===========================
# Export
# ===========================
ggsave(
    filename = png_out,
    plot = final_plot,
    width = 10,
    height = 7,
    dpi = 300,
    bg = "white"
)

if (capabilities("cairo")) {
    ggsave(
        filename = pdf_out,
        plot = final_plot,
        width = 10,
        height = 7,
        device = cairo_pdf,
        bg = "white"
    )
} else {
    ggsave(
        filename = pdf_out,
        plot = final_plot,
        width = 10,
        height = 7,
        bg = "white"
    )
}

message("PNG written to: ", png_out)
message("PDF written to: ", pdf_out)
