#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(glue)
  library(Cairo)
})

input_file <- "SourceData_UMAP_Clusters.xlsx"
output_dir <- "figures"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

df <- read_excel(input_file)

required_cols <- c("cell", "umap_1", "umap_2", "seurat_clusters")
missing_cols <- setdiff(required_cols, colnames(df))
if (length(missing_cols) > 0) {
  stop("Missing required column(s): ", paste(missing_cols, collapse = ", "))
}

df <- df %>%
  mutate(
    seurat_clusters = factor(
      seurat_clusters,
      levels = sort(unique(as.numeric(seurat_clusters)))
    )
  )

seurat_colors <- c(
  "#F8766D", "#E58700", "#C99800", "#A3A500", "#6BB100",
  "#00BA38", "#00BF7D", "#00C08B", "#00C19F", "#00BFC4",
  "#00B9E3", "#00A9FF", "#619CFF", "#9590FF", "#C77CFF",
  "#DB72FB", "#F564E3", "#FF62BC", "#FF61A6", "#FF6293",
  "#FF6A83", "#FF7F78", "#FF9A71", "#FFB56B"
)

cluster_colors <- rep(seurat_colors, length.out = nlevels(df$seurat_clusters))

label_df <- df %>%
  group_by(seurat_clusters) %>%
  summarise(
    umap_1 = median(umap_1, na.rm = TRUE),
    umap_2 = median(umap_2, na.rm = TRUE),
    .groups = "drop"
  )

p <- ggplot(df, aes(x = umap_1, y = umap_2, color = seurat_clusters)) +
  geom_point(size = 0.35, alpha = 0.9) +
  geom_text(
    data = label_df,
    aes(label = seurat_clusters),
    color = "black",
    size = 5,
    fontface = "bold",
    family = "Helvetica",
    show.legend = FALSE
  ) +
  scale_color_manual(values = cluster_colors, name = "Cluster") +
  labs(
    x = "UMAP 1",
    y = "UMAP 2"
  ) +
  theme_classic(base_size = 14, base_family = "Helvetica") +
  theme(
    legend.position = "right",
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 11)
  )

timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

png_file <- glue("{output_dir}/UMAP_Clusters_{timestamp}.png")
pdf_file <- glue("{output_dir}/UMAP_Clusters_{timestamp}.pdf")
csv_file <- glue("{output_dir}/UMAP_Clusters_source_table_used_{timestamp}.csv")

ggsave(
  filename = png_file,
  plot = p,
  width = 7.5,
  height = 6,
  dpi = 600,
  type = "cairo-png"
)

ggsave(
  filename = pdf_file,
  plot = p,
  width = 7.5,
  height = 6,
  device = cairo_pdf
)

write.csv(df, csv_file, row.names = FALSE)

cat("Saved files:\n")
cat(png_file, "\n")
cat(pdf_file, "\n")
cat(csv_file, "\n")
