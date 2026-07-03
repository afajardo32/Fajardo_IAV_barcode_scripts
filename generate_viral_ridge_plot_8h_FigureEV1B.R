#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(ggridges)
  library(tidyr)
  library(patchwork)
  library(scales)
  library(grid)
})

input_xlsx <- "viral_ridge_source_data_8h.xlsx"
out_dir <- "."
output_prefix <- "Ridges_log10_minorTicks_ALLCELLS_8h"

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) input_xlsx <- args[1]
if (length(args) >= 2) out_dir <- args[2]
if (length(args) >= 3) output_prefix <- args[3]

if (!file.exists(input_xlsx)) stop("Input file not found: ", input_xlsx)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

df <- readxl::read_xlsx(input_xlsx)

gene_order <- c("PB2","PB1","PA","HA","NP","NA","M1","M2","NS1","NS2")
required_cols <- c("cell_id", gene_order, "total_viral")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) stop("Missing required columns: ", paste(missing_cols, collapse = ", "))

if ("Helvetica" %in% names(pdfFonts())) {
  helv <- "Helvetica"
} else if ("Helvetica" %in% names(postscriptFonts())) {
  helv <- "Helvetica"
} else {
  helv <- theme_get()$text$family
}

gene_colors <- c(
  "PB2" = "#F8766D",
  "PB1" = "#D89000",
  "PA"  = "#A3A500",
  "HA"  = "#39B600",
  "NP"  = "#00BF7D",
  "NA"  = "#00C1A3",
  "M1"  = "#00B0F6",
  "M2"  = "#00A9FF",
  "NS1" = "#619CFF",
  "NS2" = "#8B93FF"
)

df_long <- df %>%
  pivot_longer(cols = all_of(gene_order), names_to = "gene", values_to = "count_raw") %>%
  mutate(
    gene = factor(gene, levels = rev(gene_order)),
    count_plot = count_raw + 1
  )

df$plot_total <- df$total_viral + 1

log_ticks <- function(min_exp = 0, max_exp = 4) {
  major <- 10^(min_exp:max_exp)
  minor <- c()
  for (e in min_exp:max_exp) minor <- c(minor, 10^e * (1:9))
  list(major = major, minor = minor)
}

ticks <- log_ticks(0, 4)
x_min <- 1
x_max <- max(c(df_long$count_plot, df$plot_total), na.rm = TRUE)
x_limits <- c(x_min, x_max)

ridge_plot <- ggplot(df_long, aes(x = count_plot, y = gene)) +
  geom_density_ridges(
    aes(fill = gene, color = gene),
    alpha = 0.45,
    linewidth = 0.45,
    scale = 1.2
  ) +
  scale_fill_manual(values = gene_colors, breaks = gene_order) +
  scale_color_manual(values = gene_colors, breaks = gene_order) +
  scale_x_log10(
    limits = x_limits,
    breaks = ticks$major,
    labels = label_number(),
    expand = c(0, 0)
  ) +
  annotation_logticks(sides = "b") +
  guides(
    fill = guide_legend(reverse = FALSE),
    color = guide_legend(reverse = FALSE)
  ) +
  labs(
    title = "Viral gene expression (8h; all cells; log10 scale with minor ticks)",
    x = "Counts (log10 scale)",
    y = ""
  ) +
  theme_ridges(grid = FALSE) +
  theme(
    text = element_text(family = helv, size = 14),
    plot.title = element_text(family = helv, face = "bold", size = 18),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.ticks.x = element_line(linewidth = 0.4),
    axis.ticks.length = unit(0.25, "cm")
  )

hist_plot <- ggplot(df, aes(x = plot_total)) +
  geom_histogram(bins = 80, fill = "#00B0F6", color = "black", alpha = 0.8) +
  scale_x_log10(
    limits = x_limits,
    breaks = ticks$major,
    labels = label_number(),
    expand = c(0, 0)
  ) +
  annotation_logticks(sides = "b") +
  labs(
    title = "Total viral transcripts (8h; all cells)",
    x = "Counts (log10 scale)",
    y = "Cells"
  ) +
  theme_ridges(grid = FALSE) +
  theme(
    text = element_text(family = helv, size = 14),
    plot.title = element_text(family = helv, face = "bold", size = 16),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.ticks.length = unit(0.25, "cm")
  )

final_plot <- ridge_plot / hist_plot + plot_layout(heights = c(4, 1))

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
    grDevices::png(
      filename = filename,
      width = width,
      height = height,
      units = units,
      res = 600,
      type = "cairo"
    )
  }
)

ggsave(
  filename = pdf_file,
  plot = final_plot,
  width = 14,
  height = 18,
  units = "in",
  device = function(filename, width, height, ...) {
    grDevices::cairo_pdf(
      filename = filename,
      width = width,
      height = height,
      family = helv
    )
  }
)

message("Saved:\n  ", png_file, "\n  ", pdf_file)
