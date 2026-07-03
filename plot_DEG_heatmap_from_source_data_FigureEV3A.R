#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(Cairo)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop(
    "Usage:\n",
    "Rscript plot_DEG_heatmap_from_source_data.R source_data.xlsx [output_prefix]\n\n",
    "Example:\n",
    "Rscript plot_DEG_heatmap_from_source_data.R DEG_heatmap_source_data.xlsx DEG_heatmap\n"
  )
}

xlsx_path <- args[1]

if (!file.exists(xlsx_path)) {
  stop("Input Excel file does not exist: ", xlsx_path)
}

out_prefix <- if (length(args) >= 2) {
  args[2]
} else {
  file.path(
    dirname(xlsx_path),
    tools::file_path_sans_ext(basename(xlsx_path))
  )
}

helv <- "Helvetica"

heatmap_wide <- read_excel(xlsx_path, sheet = "heatmap_wide")
gene_order <- read_excel(xlsx_path, sheet = "gene_order")
cluster_order <- read_excel(xlsx_path, sheet = "cluster_order")

required_cols <- c("cell_id", "cluster")
if (!all(required_cols %in% colnames(heatmap_wide))) {
  stop("The sheet 'heatmap_wide' must contain columns: cell_id and cluster")
}

if (!"gene" %in% colnames(gene_order)) {
  stop("The sheet 'gene_order' must contain a column named 'gene'")
}

if (!"cluster" %in% colnames(cluster_order)) {
  stop("The sheet 'cluster_order' must contain a column named 'cluster'")
}

genes_use <- unique(as.character(gene_order$gene))
genes_use <- genes_use[!is.na(genes_use)]
genes_use <- genes_use[genes_use != ""]
genes_use <- genes_use[genes_use %in% colnames(heatmap_wide)]

if (length(genes_use) == 0) {
  stop("None of the genes in 'gene_order' were found in 'heatmap_wide'.")
}

cluster_levels <- unique(as.character(cluster_order$cluster))
cluster_levels <- cluster_levels[!is.na(cluster_levels)]
cluster_levels <- cluster_levels[cluster_levels != ""]

heatmap_wide <- heatmap_wide %>%
  mutate(
    cluster = as.character(cluster),
    original_order = row_number()
  ) %>%
  filter(cluster %in% cluster_levels) %>%
  mutate(cluster = factor(cluster, levels = cluster_levels)) %>%
  arrange(cluster, original_order) %>%
  mutate(cell_index = row_number())

cell_order <- heatmap_wide %>%
  select(cell_id, cluster, cell_index)

heatmap_long <- heatmap_wide %>%
  select(cell_id, cluster, cell_index, all_of(genes_use)) %>%
  pivot_longer(
    cols = all_of(genes_use),
    names_to = "gene",
    values_to = "zscore"
  ) %>%
  mutate(
    gene = factor(gene, levels = rev(genes_use)),
    gene_index = as.numeric(gene),
    zscore = as.numeric(zscore),
    zscore_capped = pmax(pmin(zscore, 2.5), -2.5)
  )

cluster_bar <- cell_order %>%
  mutate(
    y = 1,
    cluster = factor(as.character(cluster), levels = cluster_levels)
  )

cluster_colors <- setNames(
  grDevices::hcl.colors(length(cluster_levels), palette = "Dark 3"),
  cluster_levels
)

p_bar <- ggplot(cluster_bar, aes(x = cell_index, y = y, fill = cluster)) +
  geom_raster() +
  scale_fill_manual(
    values = cluster_colors,
    name = "Cluster"
  ) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_void(base_family = helv) +
  theme(
    legend.position = "top",
    legend.title = element_text(size = 12, face = "bold", family = helv),
    legend.text = element_text(size = 10, family = helv),
    plot.margin = margin(0, 5, 0, 5)
  )

p_heat <- ggplot(
  heatmap_long,
  aes(x = cell_index, y = gene_index, fill = zscore_capped)
) +
  geom_raster() +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-2.5, 2.5),
    name = "Z-score"
  ) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(
    breaks = seq_along(rev(genes_use)),
    labels = rev(genes_use),
    expand = c(0, 0)
  ) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_family = helv) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 6, family = helv),
    legend.position = "right",
    legend.title = element_text(size = 12, face = "bold", family = helv),
    legend.text = element_text(size = 10, family = helv),
    plot.margin = margin(0, 5, 5, 5)
  )

png_file <- paste0(out_prefix, "_heatmap.png")
pdf_file <- paste0(out_prefix, "_heatmap.pdf")

png(
  filename = png_file,
  width = 18,
  height = 10,
  units = "in",
  res = 600,
  type = "cairo"
)

grid.newpage()

pushViewport(viewport(layout = grid.layout(
  nrow = 2,
  ncol = 1,
  heights = unit(c(0.7, 9.3), "null")
)))

print(
  p_bar + guides(fill = guide_legend(nrow = 1, byrow = TRUE)),
  vp = viewport(layout.pos.row = 1, layout.pos.col = 1)
)

print(
  p_heat + guides(fill = guide_colorbar(title = "Z-score")),
  vp = viewport(layout.pos.row = 2, layout.pos.col = 1)
)

dev.off()

CairoPDF(
  file = pdf_file,
  width = 18,
  height = 10,
  family = helv
)

grid.newpage()

pushViewport(viewport(layout = grid.layout(
  nrow = 2,
  ncol = 1,
  heights = unit(c(0.7, 9.3), "null")
)))

print(
  p_bar + guides(fill = guide_legend(nrow = 1, byrow = TRUE)),
  vp = viewport(layout.pos.row = 1, layout.pos.col = 1)
)

print(
  p_heat + guides(fill = guide_colorbar(title = "Z-score")),
  vp = viewport(layout.pos.row = 2, layout.pos.col = 1)
)

dev.off()

cat("Saved:\n")
cat(png_file, "\n")
cat(pdf_file, "\n")
