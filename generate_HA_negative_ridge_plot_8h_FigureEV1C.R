#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(ggridges)
  library(tidyr)
  library(patchwork)
  library(scales)
  library(grid)
})

input_all_xlsx <- "viral_ridge_source_data_8h.xlsx"
input_subset_csv <- "Cells_HA_negative.csv"
out_dir <- "."
output_prefix <- "Ridges_scaled025_HA_negative_8h"
negative_label <- "HA-negative cells"
subset_density_scale <- 0.25

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) input_all_xlsx <- args[1]
if (length(args) >= 2) input_subset_csv <- args[2]
if (length(args) >= 3) out_dir <- args[3]
if (length(args) >= 4) output_prefix <- args[4]

if (!file.exists(input_all_xlsx)) stop("Input Excel file not found: ", input_all_xlsx)
if (!file.exists(input_subset_csv)) stop("Input subset CSV file not found: ", input_subset_csv)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if ("Helvetica" %in% names(pdfFonts())) {
  helv <- "Helvetica"
} else if ("Helvetica" %in% names(postscriptFonts())) {
  helv <- "Helvetica"
} else {
  helv <- theme_get()$text$family
}

gene_order <- c("PB2","PB1","PA","HA","NP","NA","M1","M2","NS1","NS2")

gene_colors <- c(
  "PB2"="#F8766D","PB1"="#D89000","PA"="#A3A500",
  "HA"="#39B600","NP"="#00BF7D","NA"="#00C1A3",
  "M1"="#00B0F6","M2"="#00A9FF",
  "NS1"="#619CFF","NS2"="#8B93FF"
)

prepare_table <- function(x) {
  if (!("total_viral" %in% names(x)) && "total_viral_10genes" %in% names(x)) {
    x$total_viral <- x$total_viral_10genes
  }
  required_cols <- c("cell_id", gene_order, "total_viral")
  missing_cols <- setdiff(required_cols, names(x))
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }
  x[, required_cols]
}

df_all <- prepare_table(readxl::read_xlsx(input_all_xlsx))
df_sub <- prepare_table(readr::read_csv(input_subset_csv, show_col_types = FALSE))

df_all$plot_total <- df_all$total_viral + 1
df_sub$plot_total <- df_sub$total_viral + 1

df_all_long <- df_all %>%
  pivot_longer(cols = all_of(gene_order), names_to = "gene", values_to = "count") %>%
  mutate(gene = factor(gene, levels = rev(gene_order)), count_plot = count + 1)

df_sub_long <- df_sub %>%
  pivot_longer(cols = all_of(gene_order), names_to = "gene", values_to = "count") %>%
  mutate(gene = factor(gene, levels = rev(gene_order)), count_plot = count + 1)

ticks <- 10^(0:4)
x_limits <- c(1, max(c(df_all$plot_total, df_sub$plot_total), na.rm = TRUE))

dummy_neg <- data.frame(
  x = 1,
  y = levels(df_all_long$gene)[1],
  dataset = negative_label
)

ridge_plot <- ggplot(df_all_long, aes(x = count_plot, y = gene)) +
  geom_density_ridges(
    aes(fill = gene, color = gene),
    alpha = 0.45,
    linewidth = 0.45,
    scale = 1.2
  ) +
  geom_density_ridges(
    data = df_sub_long,
    stat = "density",
    aes(x = count_plot, y = gene, height = after_stat(density) * subset_density_scale),
    fill = "grey70",
    color = "grey30",
    alpha = 0.5,
    linewidth = 0.40,
    scale = 1.2,
    inherit.aes = FALSE
  ) +
  geom_point(
    data = dummy_neg,
    aes(x = x, y = y, shape = dataset),
    fill = "grey70",
    color = "grey30",
    size = 5,
    stroke = 0.7,
    alpha = 0,
    inherit.aes = FALSE,
    show.legend = TRUE
  ) +
  scale_shape_manual(values = setNames(22, negative_label), name = NULL, drop = FALSE) +
  scale_fill_manual(values = gene_colors, breaks = gene_order, name = "gene") +
  scale_color_manual(values = gene_colors, breaks = gene_order, name = "gene") +
  scale_x_log10(limits = x_limits, breaks = ticks, labels = label_number()) +
  annotation_logticks(sides = "b") +
  labs(
    title = paste("Viral gene expression — ALL cells +", negative_label),
    x = "Counts (log10 scale)",
    y = ""
  ) +
  theme_ridges(grid = FALSE) +
  theme(
    text = element_text(family = helv, size = 14),
    plot.title = element_text(family = helv, face = "bold", size = 18),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  ) +
  guides(
    shape = guide_legend(order = 2, override.aes = list(alpha = 1)),
    fill = guide_legend(order = 1),
    color = guide_legend(order = 1)
  )

dens_plot <- ggplot() +
  geom_density(
    data = df_all,
    aes(x = plot_total, y = after_stat(density)),
    fill = "#00B0F6",
    color = "black",
    alpha = 0.5,
    linewidth = 0.6
  ) +
  geom_density(
    data = df_sub,
    aes(x = plot_total, y = after_stat(density) * subset_density_scale),
    fill = "grey70",
    color = "grey30",
    alpha = 0.5,
    linewidth = 0.6
  ) +
  scale_x_log10(limits = x_limits, breaks = ticks, labels = label_number()) +
  annotation_logticks(sides = "b") +
  labs(
    title = "Total viral transcripts",
    x = "Counts (log10 scale)",
    y = "Density"
  ) +
  theme_ridges(grid = FALSE) +
  theme(
    text = element_text(family = helv, size = 14),
    plot.title = element_text(family = helv, face = "bold", size = 16),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

final_plot <- ridge_plot / dens_plot + plot_layout(heights = c(4, 1))

ts <- format(Sys.time(), "%Y%m%d-%H%M%S")
base_name <- paste0(output_prefix, "_", ts)
png_file <- file.path(out_dir, paste0(base_name, ".png"))
pdf_file <- file.path(out_dir, paste0(base_name, ".pdf"))

ggsave(
  filename = png_file,
  plot = final_plot,
  width = 14,
  height = 18,
  units = "in",
  device = function(filename, width, height, units, ...) {
    grDevices::png(filename = filename, width = width, height = height, units = units, res = 600, type = "cairo")
  }
)

ggsave(
  filename = pdf_file,
  plot = final_plot,
  width = 14,
  height = 18,
  units = "in",
  device = function(filename, width, height, ...) {
    grDevices::cairo_pdf(filename = filename, width = width, height = height, family = helv)
  }
)

message("Saved:\n  ", png_file, "\n  ", pdf_file)
