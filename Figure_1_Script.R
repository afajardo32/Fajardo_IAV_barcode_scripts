#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(Cairo)
})

source_dir <- "/Users/alvarofajardo/Desktop/Justin/Figure_1_Source_Data"
output_dir <- file.path(dirname(source_dir), "Figure_1_Output")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

read_panel <- function(folder, file) {
  read.csv(file.path(source_dir, folder, file), check.names = FALSE)
}

fig1A <- read_panel(
  "Fig1A_8hpi_UMAP_clusters",
  "Fig1A_8hpi_UMAP_clusters_source_data.csv"
)

fig1B <- read_panel(
  "Fig1B_8hpi_viral_burden_infection_status",
  "Fig1B_8hpi_viral_burden_infection_status_source_data.csv"
)

fig1C <- read_panel(
  "Fig1C_8hpi_IFN_positive_cells",
  "Fig1C_8hpi_IFN_positive_cells_source_data.csv"
)

fig1D <- read_panel(
  "Fig1D_8hpi_MX1_expression",
  "Fig1D_8hpi_MX1_expression_source_data.csv"
)

fig1E <- read_panel(
  "Fig1E_24hpi_UMAP_clusters",
  "Fig1E_24hpi_UMAP_clusters_source_data.csv"
)

fig1F <- read_panel(
  "Fig1F_24hpi_viral_burden_infection_status",
  "Fig1F_24hpi_viral_burden_infection_status_source_data.csv"
)

fig1G <- read_panel(
  "Fig1G_24hpi_IFN_positive_cells",
  "Fig1G_24hpi_IFN_positive_cells_source_data.csv"
)

fig1H <- read_panel(
  "Fig1H_24hpi_MX1_expression",
  "Fig1H_24hpi_MX1_expression_source_data.csv"
)

get_square_limits <- function(df) {
  x_min <- min(df$UMAP_1, na.rm = TRUE)
  x_max <- max(df$UMAP_1, na.rm = TRUE)
  y_min <- min(df$UMAP_2, na.rm = TRUE)
  y_max <- max(df$UMAP_2, na.rm = TRUE)

  r <- max(x_max - x_min, y_max - y_min)
  cx <- mean(c(x_min, x_max))
  cy <- mean(c(y_min, y_max))

  list(
    x_low = cx - r / 2,
    x_high = cx + r / 2,
    y_low = cy - r / 2,
    y_high = cy + r / 2
  )
}

base_umap <- function(lims) {
  coord_fixed(
    xlim = c(lims$x_low, lims$x_high),
    ylim = c(lims$y_low, lims$y_high),
    expand = FALSE
  )
}

umap_theme <- theme_void(base_size = 7) +
  theme(
    plot.margin = margin(2, 2, 2, 2),
    legend.title = element_text(size = 6),
    legend.text = element_text(size = 5),
    legend.key.size = unit(0.25, "cm")
  )

plot_clusters <- function(df, lims) {
  df$seurat_cluster <- factor(df$seurat_cluster)

  ggplot(df, aes(UMAP_1, UMAP_2, color = seurat_cluster)) +
    geom_point(size = 0.08, alpha = 0.9) +
    base_umap(lims) +
    guides(color = guide_legend(
      title = "Cluster",
      override.aes = list(size = 1.5, alpha = 1)
    )) +
    umap_theme
}

plot_infection <- function(df, lims) {
  df$infected <- factor(
    df$infected,
    levels = c(0, 1),
    labels = c("Uninfected", "Infected")
  )

  ggplot(df, aes(UMAP_1, UMAP_2, color = infected)) +
    geom_point(size = 0.08, alpha = 0.9) +
    base_umap(lims) +
    scale_color_manual(
      name = NULL,
      values = c("Uninfected" = "grey75", "Infected" = "firebrick3")
    ) +
    guides(color = guide_legend(override.aes = list(size = 1.5, alpha = 1))) +
    umap_theme
}

plot_ifn <- function(df, lims) {
  df$IFN_positive <- as.integer(df$IFN_positive)

  ggplot(df, aes(UMAP_1, UMAP_2)) +
    geom_point(color = "grey80", size = 0.08, alpha = 0.7) +
    geom_point(
      data = df[df$IFN_positive == 1, , drop = FALSE],
      color = "firebrick3",
      size = 0.35,
      alpha = 1
    ) +
    base_umap(lims) +
    umap_theme +
    theme(legend.position = "none")
}

plot_mx1 <- function(df, lims) {
  df$MX1_plot_value <- log10(df$MX1_counts + 1)

  ggplot(df, aes(UMAP_1, UMAP_2, color = MX1_plot_value)) +
    geom_point(size = 0.08, alpha = 0.9) +
    base_umap(lims) +
    scale_color_gradient(
      name = "MX1\nlog10(counts+1)",
      low = "grey85",
      high = "firebrick3"
    ) +
    umap_theme
}

add_letter <- function(p, letter, lims) {
  p + annotate(
    "text",
    x = lims$x_low,
    y = lims$y_high,
    label = letter,
    hjust = -0.2,
    vjust = 1.4,
    size = 6,
    fontface = "bold"
  )
}

lims_8h <- get_square_limits(fig1A)
lims_24h <- get_square_limits(fig1E)

A <- add_letter(plot_clusters(fig1A, lims_8h), "A", lims_8h)
B <- add_letter(plot_infection(fig1B, lims_8h), "B", lims_8h)
C <- add_letter(plot_ifn(fig1C, lims_8h), "C", lims_8h)
D <- add_letter(plot_mx1(fig1D, lims_8h), "D", lims_8h)

E <- add_letter(plot_clusters(fig1E, lims_24h), "E", lims_24h)
F <- add_letter(plot_infection(fig1F, lims_24h), "F", lims_24h)
G <- add_letter(plot_ifn(fig1G, lims_24h), "G", lims_24h)
H <- add_letter(plot_mx1(fig1H, lims_24h), "H", lims_24h)

margin_factor <- 0.20

top_row <- A | plot_spacer() | B | plot_spacer() | C | plot_spacer() | D
bottom_row <- E | plot_spacer() | F | plot_spacer() | G | plot_spacer() | H

final_plot <- top_row / plot_spacer() / bottom_row +
  plot_layout(
    widths = c(1, margin_factor, 1, margin_factor, 1, margin_factor, 1),
    heights = c(1, margin_factor, 1),
    guides = "keep"
  )

png_file <- file.path(output_dir, "Figure_1.png")
pdf_file <- file.path(output_dir, "Figure_1.pdf")

ggsave(
  png_file,
  plot = final_plot,
  width = 17.8 / 2.54,
  height = 9.5 / 2.54,
  dpi = 600,
  units = "in",
  type = "cairo-png"
)

cairo_pdf(
  filename = pdf_file,
  width = 17.8 / 2.54,
  height = 9.5 / 2.54
)
print(final_plot)
dev.off()

writeLines(
  capture.output(sessionInfo()),
  con = file.path(output_dir, "Figure_1_sessionInfo.txt")
)

message("Done.")
message("PNG: ", png_file)
message("PDF: ", pdf_file)
