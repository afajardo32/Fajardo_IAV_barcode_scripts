#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(Cairo)
  library(scales)
})

source_file <- "path/to/NS_insertion_screen_source_data.csv"
output_dir <- "path/to/output_directory"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

df <- read.csv(source_file, check.names = FALSE)

required_cols <- c("position", "Input", "S2", "AF")
missing_cols <- setdiff(required_cols, colnames(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

segment_length <- 890
packaging_signal_5 <- 61
packaging_signal_3 <- 58

orf_ns1_start <- 27
orf_ns1_end <- 716
orf_ns2_exon1_start <- 27
orf_ns2_exon1_end <- 82
orf_ns2_exon2_start <- 560
orf_ns2_exon2_end <- 864

utr5_start <- 0
utr5_end <- orf_ns1_start
utr3_start <- orf_ns2_exon2_end
utr3_end <- segment_length

theme_set(theme_classic(base_size = 8, base_family = "Helvetica"))

log_breaks <- c(1, 10, 100, 1000, 10000, 100000, 1000000)

log_labels <- function(x) {
  parse(text = paste0("10^", log10(x)))
}

panel_letter <- function(letter) {
  annotate(
    "text",
    x = -100,
    y = Inf,
    label = letter,
    hjust = 0.5,
    vjust = 1.7,
    size = 4.8,
    fontface = "bold",
    color = "grey20"
  )
}

shade_packaging_log <- list(
  annotate("rect", xmin = 0, xmax = packaging_signal_5, ymin = 1, ymax = Inf,
           fill = "grey70", alpha = 0.5),
  annotate("rect", xmin = segment_length - packaging_signal_3, xmax = segment_length,
           ymin = 1, ymax = Inf, fill = "grey70", alpha = 0.5)
)

plot_counts <- function(data, y_col, color, title, letter, ymax, show_x = FALSE, threshold = NULL) {
  panel_data <- data[!is.na(data[[y_col]]) & data[[y_col]] > 0, , drop = FALSE]

  if (!is.null(threshold)) {
    panel_data <- panel_data[panel_data[[y_col]] > threshold, , drop = FALSE]
  }

  p <- ggplot(panel_data, aes(x = position, y = .data[[y_col]])) +
    shade_packaging_log +
    geom_segment(
      aes(xend = position, y = 1, yend = .data[[y_col]]),
      linewidth = 0.28,
      color = color
    ) +
    scale_y_log10(
      breaks = log_breaks,
      labels = log_labels,
      limits = c(1, ymax),
      expand = expansion(mult = c(0, 0.04))
    ) +
    scale_x_continuous(
      limits = c(0, segment_length),
      breaks = seq(0, 800, 100),
      expand = c(0, 0)
    ) +
    coord_cartesian(xlim = c(0, segment_length), clip = "off") +
    labs(
      x = if (show_x) "Segment 8 position (nt)" else NULL,
      y = "Counts"
    ) +
    annotate(
      "text",
      x = 8,
      y = ymax / 2.2,
      label = title,
      hjust = 0,
      vjust = 1,
      size = 3.1,
      color = "grey20"
    ) +
    panel_letter(letter) +
    theme(
      axis.title.x = element_text(size = 9, color = "grey20", margin = margin(t = 3)),
      axis.title.y = element_text(size = 9, color = "grey20"),
      axis.text = element_text(size = 7, color = "grey20"),
      axis.line = element_line(linewidth = 0.35, color = "black"),
      axis.ticks = element_line(linewidth = 0.35, color = "black"),
      axis.ticks.length = unit(2, "pt"),
      plot.margin = margin(1.5, 4, 1.5, 34)
    )

  if (!is.null(threshold)) {
    p <- p +
      geom_hline(
        yintercept = threshold,
        linetype = "dashed",
        linewidth = 0.35,
        color = "grey35"
      )
  }

  if (!show_x) {
    p <- p +
      theme(
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()
      )
  }

  p
}

make_schematic <- function() {
  ggplot() +
    annotate("rect", xmin = 0, xmax = packaging_signal_5, ymin = 0, ymax = 1,
             fill = "grey70", alpha = 0.5) +
    annotate("rect", xmin = segment_length - packaging_signal_3, xmax = segment_length,
             ymin = 0, ymax = 1, fill = "grey70", alpha = 0.5) +
    annotate("rect", xmin = utr5_start, xmax = utr5_end, ymin = 0.47, ymax = 0.56,
             fill = "black") +
    annotate("rect", xmin = utr3_start, xmax = utr3_end, ymin = 0.47, ymax = 0.56,
             fill = "black") +
    annotate("rect", xmin = orf_ns1_start, xmax = orf_ns1_end, ymin = 0.58, ymax = 0.70,
             fill = "grey40") +
    annotate("text", x = (orf_ns1_start + orf_ns1_end) / 2, y = 0.74,
             label = "NS1", size = 3.0, fontface = "bold", color = "grey40") +
    annotate("rect", xmin = orf_ns2_exon1_start, xmax = orf_ns2_exon1_end,
             ymin = 0.32, ymax = 0.44, fill = "grey40") +
    annotate("rect", xmin = orf_ns2_exon2_start, xmax = orf_ns2_exon2_end,
             ymin = 0.32, ymax = 0.44, fill = "grey40") +
    annotate("segment", x = orf_ns2_exon1_end, xend = (orf_ns2_exon1_end + orf_ns2_exon2_start) / 2,
             y = 0.38, yend = 0.22, linewidth = 0.75, color = "grey40") +
    annotate("segment", x = (orf_ns2_exon1_end + orf_ns2_exon2_start) / 2, xend = orf_ns2_exon2_start,
             y = 0.22, yend = 0.38, linewidth = 0.75, color = "grey40") +
    annotate("text", x = (orf_ns2_exon1_end + orf_ns2_exon2_start) / 2,
             y = 0.19, label = "NS2", size = 3.0, fontface = "bold", color = "grey40") +
    annotate("text", x = -25, y = 0.52, label = "5′", size = 3.6,
             fontface = "bold", color = "grey35") +
    annotate("text", x = segment_length + 25, y = 0.52, label = "3′", size = 3.6,
             fontface = "bold", color = "grey35") +
    annotate("text", x = -100, y = 0.52, label = "D", hjust = 0.5,
             vjust = 0.5, size = 4.8, fontface = "bold", color = "grey20") +
    scale_x_continuous(limits = c(0, segment_length), expand = c(0, 0)) +
    coord_cartesian(xlim = c(0, segment_length), ylim = c(0, 1), clip = "off") +
    theme_void() +
    theme(plot.margin = margin(2, 4, 1, 34))
}

pA <- plot_counts(df, "Input", "black", "Input", "A", ymax = 70000, show_x = FALSE)
pB <- plot_counts(df, "S2", "#1F78B4", "Supernatant MDCK", "B", ymax = 200000, show_x = FALSE, threshold = 10)
pC <- plot_counts(df, "AF", "#E31A1C", "Allantoic Fluid", "C", ymax = 200000, show_x = TRUE, threshold = 10)
pD <- make_schematic()

figure <- pA / pB / pC / pD +
  plot_layout(heights = c(2, 2, 2, 1.1))

png_file <- file.path(output_dir, "NS_insertion_screen.png")
pdf_file <- file.path(output_dir, "NS_insertion_screen.pdf")

ggsave(
  png_file,
  plot = figure,
  width = 7.0,
  height = 8.1,
  dpi = 1200,
  units = "in",
  type = "cairo-png"
)

cairo_pdf(
  filename = pdf_file,
  width = 7.0,
  height = 8.1
)
print(figure)
dev.off()

writeLines(
  capture.output(sessionInfo()),
  con = file.path(output_dir, "NS_insertion_screen_sessionInfo.txt")
)
