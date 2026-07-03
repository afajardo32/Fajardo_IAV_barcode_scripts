#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(readr)
    library(ComplexHeatmap)
    library(circlize)
    library(grid)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
    stop(
        "Usage: Rscript make_viral_cluster_heatmap_from_wide_source_data.R <heatmap_wide.csv> <output_prefix>\n",
        "Example: Rscript make_viral_cluster_heatmap_from_wide_source_data.R viral_cluster_heatmap_heatmap_wide.csv viral_cluster_heatmap"
    )
}

input_csv <- args[1]
output_prefix <- args[2]

if (!file.exists(input_csv)) {
    stop("Input file not found: ", input_csv)
}

out_dir <- dirname(normalizePath(output_prefix, mustWork = FALSE))
if (!dir.exists(out_dir) && out_dir != ".") {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

png_file <- paste0(output_prefix, ".png")
pdf_file <- paste0(output_prefix, ".pdf")

# ================================
# READ WIDE SOURCE DATA
# ================================
df <- read_csv(input_csv, show_col_types = FALSE)

if (!"viral_gene" %in% colnames(df)) {
    stop("Input CSV must contain a column named 'viral_gene'.")
}

if (ncol(df) < 2) {
    stop("Input CSV must contain 'viral_gene' plus at least one cluster column.")
}

mat <- as.matrix(df[, setdiff(colnames(df), "viral_gene"), drop = FALSE])
rownames(mat) <- df$viral_gene
storage.mode(mat) <- "numeric"

# Preserve the expected viral-gene order when present.
gene_order <- c("PB2", "PB1", "PA", "HA", "NA", "NP", "M1", "M2", "NS1", "NS2")
gene_order <- gene_order[gene_order %in% rownames(mat)]
extra_genes <- setdiff(rownames(mat), gene_order)
mat <- mat[c(gene_order, extra_genes), , drop = FALSE]

# ================================
# COLOR SCALE
# ================================
col_fun <- colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))

# ================================
# HEATMAP
# ================================
ht <- Heatmap(
    mat,
    name = "Z-score",
    col = col_fun,
    cluster_rows = FALSE,
    cluster_columns = FALSE,

    row_names_side = "right",
    row_names_gp = gpar(fontsize = 8, fontfamily = "Helvetica"),

    column_names_side = "bottom",
    column_names_rot = 0,
    column_names_gp = gpar(fontsize = 7, fontfamily = "Helvetica"),

    heatmap_legend_param = list(
        title = "Z-score",
        title_gp = gpar(fontsize = 10, fontfamily = "Helvetica"),
        labels_gp = gpar(fontsize = 8, fontfamily = "Helvetica"),
        legend_height = unit(3, "cm")
    ),

    rect_gp = gpar(col = "white", lwd = 0.2)
)

# ================================
# EXPORT
# ================================
png(png_file, width = 2000, height = 1800, res = 300, bg = "white")
draw(ht, heatmap_legend_side = "right")
dev.off()

pdf(pdf_file, width = 7, height = 6, bg = "white")
draw(ht, heatmap_legend_side = "right")
dev.off()

message("PNG written to: ", png_file)
message("PDF written to: ", pdf_file)
