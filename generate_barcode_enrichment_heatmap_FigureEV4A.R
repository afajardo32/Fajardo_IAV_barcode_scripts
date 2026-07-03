#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(readxl)
    library(dplyr)
    library(ggplot2)
    library(Cairo)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
    stop(
        "Usage:\n",
        "Rscript generate_barcode_enrichment_heatmap.R source_data.xlsx [output_prefix]\n\n",
        "The source_data.xlsx file must contain the sheets: Heatmap_Long_PlotReady, Group_Labels, and Plot_Colors."
    )
}

source_file <- args[1]
out_prefix <- if (length(args) >= 2) args[2] else file.path(
    dirname(source_file),
    paste0(tools::file_path_sans_ext(basename(source_file)), "_heatmap")
)

out_dir <- dirname(out_prefix)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

required_sheets <- c("Heatmap_Long_PlotReady", "Group_Labels", "Plot_Colors")
available_sheets <- excel_sheets(source_file)
missing_sheets <- setdiff(required_sheets, available_sheets)

if (length(missing_sheets) > 0) {
    stop("Missing required sheet(s): ", paste(missing_sheets, collapse = ", "))
}

heatmap_long <- read_excel(source_file, sheet = "Heatmap_Long_PlotReady")
group_labels <- read_excel(source_file, sheet = "Group_Labels")
plot_colors <- read_excel(source_file, sheet = "Plot_Colors")

required_heatmap_cols <- c("Cluster", "enriched_reps", "y_num", "Replicate", "Class")
missing_heatmap_cols <- setdiff(required_heatmap_cols, names(heatmap_long))
if (length(missing_heatmap_cols) > 0) {
    stop("Missing required column(s) in Heatmap_Long_PlotReady: ", paste(missing_heatmap_cols, collapse = ", "))
}

required_label_cols <- c("label", "y_label", "ymin", "ymax")
missing_label_cols <- setdiff(required_label_cols, names(group_labels))
if (length(missing_label_cols) > 0) {
    stop("Missing required column(s) in Group_Labels: ", paste(missing_label_cols, collapse = ", "))
}

required_color_cols <- c("Class", "Fill_Color")
missing_color_cols <- setdiff(required_color_cols, names(plot_colors))
if (length(missing_color_cols) > 0) {
    stop("Missing required column(s) in Plot_Colors: ", paste(missing_color_cols, collapse = ", "))
}

rep_levels <- heatmap_long %>%
    distinct(Replicate) %>%
    pull(Replicate)

if ("Replicate_Number" %in% names(heatmap_long)) {
    rep_levels <- heatmap_long %>%
        distinct(Replicate_Number, Replicate) %>%
        arrange(Replicate_Number) %>%
        pull(Replicate)
}

class_levels <- plot_colors$Class
heat_cols <- setNames(plot_colors$Fill_Color, plot_colors$Class)

heatmap_long <- heatmap_long %>%
    mutate(
        Replicate = factor(Replicate, levels = rep_levels),
        Class = factor(Class, levels = class_levels),
        y_num = as.numeric(y_num)
    )

group_labels <- group_labels %>%
    mutate(
        y_label = as.numeric(y_label),
        ymin = as.numeric(ymin),
        ymax = as.numeric(ymax)
    )

helv <- if ("Helvetica" %in% names(pdfFonts())) "Helvetica" else theme_get()$text$family
x_center <- mean(seq_along(rep_levels))
xmin <- 0.5
xmax <- length(rep_levels) + 0.5

p <- ggplot(heatmap_long, aes(x = Replicate, y = y_num, fill = Class))

for (i in seq_len(nrow(group_labels))) {
    p <- p + annotate(
        "rect",
        xmin = xmin,
        xmax = xmax,
        ymin = group_labels$ymin[i],
        ymax = group_labels$ymax[i],
        fill = "white",
        color = NA
    )
}

p <- p +
    geom_tile(color = "grey60", linewidth = 0.2) +
    scale_fill_manual(values = heat_cols, drop = FALSE) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_reverse(expand = c(0, 0)) +
    labs(x = "Biological Replicate", y = "Barcode") +
    theme_bw(base_size = 12) +
    theme(
        text = element_text(family = helv),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid = element_blank(),
        legend.title = element_blank()
    )

for (i in seq_len(nrow(group_labels))) {
    p <- p + annotate(
        "text",
        x = x_center,
        y = group_labels$y_label[i],
        label = group_labels$label[i],
        family = helv,
        fontface = "bold",
        size = 7
    )
}

png_file <- paste0(out_prefix, ".png")
pdf_file <- paste0(out_prefix, ".pdf")

ggsave(png_file, p, width = 10, height = 20, dpi = 600)

CairoPDF(pdf_file, width = 10, height = 20)
print(p)
dev.off()

cat("Saved PNG:\n", png_file, "\n", sep = "")
cat("Saved PDF:\n", pdf_file, "\n", sep = "")
