#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(glue)
  library(Cairo)
})

input_file <- "SourceData_BarcodeNumber_Distribution.xlsx"
output_dir <- "figures"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

df <- read_excel(input_file)

required_cols <- c("Num_Clusters")
missing_cols <- setdiff(required_cols, colnames(df))
if (length(missing_cols) > 0) {
  stop("Missing required column(s): ", paste(missing_cols, collapse = ", "))
}

plot_data <- df %>%
  mutate(Num_Clusters = as.numeric(Num_Clusters)) %>%
  filter(!is.na(Num_Clusters)) %>%
  count(Num_Clusters, name = "Cells") %>%
  arrange(Num_Clusters) %>%
  mutate(
    Percentage = round(100 * Cells / sum(Cells), 1),
    Num_Clusters = factor(Num_Clusters, levels = Num_Clusters)
  )

seurat_colors <- c(
  "#F8766D", "#A3A500", "#00BF7D", "#00B0F6", "#E76BF3",
  "#FF61CC", "#B79F00", "#00BA38", "#619CFF", "#F564E3",
  "#00A9FF", "#FF8B00", "#00BE67", "#CD9600", "#7CAE00",
  "#C77CFF", "#00C19F", "#FF61C3", "#FF1493", "#7B68EE"
)

barcode_colors <- rep(seurat_colors, length.out = nrow(plot_data))

p <- ggplot(plot_data, aes(x = Num_Clusters, y = Percentage, fill = Num_Clusters)) +
  geom_col(width = 0.8, color = "black", linewidth = 0.25) +
  geom_text(
    aes(label = paste0(sprintf("%.1f", Percentage), "%")),
    vjust = -0.45,
    size = 3.2,
    family = "Helvetica"
  ) +
  scale_fill_manual(values = barcode_colors) +
  scale_y_continuous(
    limits = c(0, max(plot_data$Percentage) + 5),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "Percentage of Cells by Number of Barcodes",
    x = "Number of Barcodes per Cell",
    y = "Percentage of Cells"
  ) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5)
  )

timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

png_file <- glue("{output_dir}/BarcodeNumber_Distribution_{timestamp}.png")
pdf_file <- glue("{output_dir}/BarcodeNumber_Distribution_{timestamp}.pdf")
csv_file <- glue("{output_dir}/BarcodeNumber_Distribution_source_table_{timestamp}.csv")

ggsave(
  filename = png_file,
  plot = p,
  width = 8,
  height = 5,
  dpi = 600,
  type = "cairo-png"
)

ggsave(
  filename = pdf_file,
  plot = p,
  width = 8,
  height = 5,
  device = cairo_pdf
)

write.csv(plot_data, csv_file, row.names = FALSE)

cat("Saved figure files:\n")
cat(png_file, "\n")
cat(pdf_file, "\n")
cat("Saved plotted source table:\n")
cat(csv_file, "\n")
