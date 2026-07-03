#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(stringr)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop(
    "Usage:\n",
    "Rscript plot_umap_barcode_classification.R source_data.xlsx output_prefix [sheet]\n\n",
    "Input table must contain columns: umap_1, umap_2, and Class_Group.\n",
    "If Class_Group is absent, the script will derive it from Cell_Class."
  )
}

input_file <- args[1]
output_prefix <- args[2]
sheet <- ifelse(length(args) >= 3, args[3], 1)

read_input <- function(path, sheet) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("xlsx", "xls")) {
    read_excel(path, sheet = sheet, na = c("", "NA", "NaN"), .name_repair = "unique")
  } else if (ext == "csv") {
    read_csv(path, show_col_types = FALSE, na = c("", "NA", "NaN"))
  } else if (ext %in% c("tsv", "txt")) {
    read_tsv(path, show_col_types = FALSE, na = c("", "NA", "NaN"))
  } else {
    stop("Unsupported file type. Use .xlsx, .xls, .csv, .tsv, or .txt")
  }
}

df <- read_input(input_file, sheet)
names(df) <- make.names(names(df), unique = TRUE)

if (!all(c("umap_1", "umap_2") %in% names(df))) {
  stop("Input table must contain columns named umap_1 and umap_2")
}

if (!"Class_Group" %in% names(df)) {
  if (!"Cell_Class" %in% names(df)) {
    stop("Input table must contain either Class_Group or Cell_Class")
  }

  df <- df %>%
    mutate(
      Cell_Class = str_squish(as.character(Cell_Class)),
      Class_Group = case_when(
        str_detect(Cell_Class, regex("^Mixed", ignore_case = TRUE)) ~ "Mixed",
        str_detect(Cell_Class, regex("^Enriched$", ignore_case = TRUE)) ~ "Enriched",
        str_detect(Cell_Class, regex("^Depleted$", ignore_case = TRUE)) ~ "Depleted",
        str_detect(Cell_Class, regex("^Neutral$", ignore_case = TRUE)) ~ "Neutral",
        is.na(Cell_Class) | Cell_Class == "" ~ "No barcode",
        str_detect(Cell_Class, regex("^(NA|NaN|Unknown|Other|No barcode|Lost)$", ignore_case = TRUE)) ~ "No barcode",
        TRUE ~ "No barcode"
      )
    )
}

df <- df %>%
  mutate(
    umap_1 = suppressWarnings(as.numeric(umap_1)),
    umap_2 = suppressWarnings(as.numeric(umap_2)),
    Class_Group = factor(
      as.character(Class_Group),
      levels = c("Depleted", "Enriched", "Neutral", "Mixed", "No barcode")
    )
  ) %>%
  filter(is.finite(umap_1), is.finite(umap_2), !is.na(Class_Group))

class_colors <- c(
  "Depleted"   = "#E76F51",
  "Enriched"   = "#4CC9F0",
  "Neutral"    = "#E9C46A",
  "Mixed"      = "#B5179E",
  "No barcode" = "#6A994E"
)

background_gray <- "#DDDDDD"

theme_umap_boxed <- theme_minimal(base_family = "Helvetica", base_size = 11) +
  theme(
    panel.grid = element_blank(),
    plot.background = element_rect(fill = "white", color = "white"),
    panel.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
    axis.text = element_text(size = 9),
    axis.title = element_text(size = 10),
    legend.position = "none",
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5, margin = margin(b = 5))
  )

make_panel <- function(data, class_name, color_value) {
  ggplot() +
    geom_point(
      data = data,
      aes(x = umap_1, y = umap_2),
      color = background_gray,
      size = 0.25,
      alpha = 0.3
    ) +
    geom_point(
      data = data %>% filter(Class_Group == class_name),
      aes(x = umap_1, y = umap_2),
      color = color_value,
      size = 0.25,
      alpha = 0.9
    ) +
    coord_equal() +
    labs(title = class_name, x = "UMAP 1", y = "UMAP 2") +
    theme_umap_boxed
}

p_depleted  <- make_panel(df, "Depleted",   class_colors["Depleted"])
p_enriched  <- make_panel(df, "Enriched",   class_colors["Enriched"])
p_neutral   <- make_panel(df, "Neutral",    class_colors["Neutral"])
p_mixed     <- make_panel(df, "Mixed",      class_colors["Mixed"])
p_nobarcode <- make_panel(df, "No barcode", class_colors["No barcode"])

p_overlay <- ggplot(df, aes(x = umap_1, y = umap_2, color = Class_Group)) +
  geom_point(size = 0.25, alpha = 0.8) +
  scale_color_manual(values = class_colors, drop = FALSE) +
  coord_equal() +
  labs(title = "All classifications", x = "UMAP 1", y = "UMAP 2") +
  theme_umap_boxed

final_plot <- (p_depleted | p_enriched | p_neutral) /
              (p_mixed | p_nobarcode | p_overlay)

ggsave(paste0(output_prefix, ".png"), final_plot, width = 14, height = 9, dpi = 600, bg = "white")
ggsave(paste0(output_prefix, ".pdf"), final_plot, width = 14, height = 9, bg = "white")

cat("Saved:\n")
cat(paste0(output_prefix, ".png"), "\n")
cat(paste0(output_prefix, ".pdf"), "\n")
