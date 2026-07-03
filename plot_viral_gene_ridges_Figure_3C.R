#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(readxl)
    library(dplyr)
    library(tidyr)
    library(ggplot2)
    library(ggridges)
    library(patchwork)
})

input_file <- "source_data_viral_gene_ridges.xlsx"

if (!file.exists(input_file)) {
    stop("Input file not found: ", input_file)
}

out_dir <- dirname(normalizePath(input_file))
ts <- format(Sys.time(), "%Y%m%d-%H%M%S")

if ("Helvetica" %in% names(pdfFonts())) {
    helv <- "Helvetica"
} else if ("Helvetica" %in% names(postscriptFonts())) {
    helv <- "Helvetica"
} else {
    helv <- theme_get()$text$family
}

gene_order <- c("PB2","PB1","PA","HA","NP","NA","M1","M2","NS1","NS2")

gene_colors <- c(
    "PB2"="#F8766D", "PB1"="#D89000", "PA"="#A3A500",
    "HA"="#39B600", "NP"="#00BF7D", "NA"="#00C1A3",
    "M1"="#00B0F6", "M2"="#00A9FF", "NS1"="#619CFF",
    "NS2"="#8B93FF"
)

df <- read_excel(input_file)

missing_cols <- setdiff(c("cell_id", gene_order), colnames(df))
if (length(missing_cols) > 0) {
    stop("Missing columns: ", paste(missing_cols, collapse = ", "))
}

df <- df[complete.cases(df[, gene_order]), ]

total_viral <- rowSums(df[, gene_order])

df_long <- df %>%
    pivot_longer(
        cols = all_of(gene_order),
        names_to = "gene",
        values_to = "count"
    ) %>%
    mutate(
        gene = factor(gene, levels = rev(gene_order)),
        log10_val = log10(count + 1)
    )

ridge_plot <- ggplot(df_long, aes(x = log10_val, y = gene)) +
    geom_density_ridges(
        aes(fill = gene, color = gene),
        alpha = 0.45,
        scale = 1.15
    ) +
    scale_fill_manual(values = gene_colors, breaks = gene_order, name = "Viral gene") +
    scale_color_manual(values = gene_colors, breaks = gene_order, name = "Viral gene") +
    theme_ridges(grid = TRUE) +
    labs(
        title = "Viral gene expression — log10(count + 1)",
        x = "log10(count + 1)",
        y = ""
    ) +
    theme(
        text = element_text(family = helv, size = 14),
        plot.title = element_text(size = 18, face = "bold", family = helv)
    )

density_plot <- ggplot(data.frame(total_viral = total_viral),
                       aes(x = log10(total_viral + 1))) +
    geom_density(
        fill = "#00B0F6",
        color = NA,
        alpha = 0.5,
        adjust = 1.2
    ) +
    theme_ridges(grid = TRUE) +
    labs(
        title = "Total viral transcripts (all cells)",
        x = "log10(total viral transcripts + 1)",
        y = "Density"
    ) +
    theme(
        text = element_text(family = helv, size = 14),
        plot.title = element_text(size = 16, face = "bold", family = helv)
    )

final_plot <- ridge_plot / density_plot + plot_layout(heights = c(3, 2))

png_file <- file.path(out_dir, paste0("ViralGene_Ridges_SINGLECURVE_SQUARE_", ts, ".png"))
pdf_file <- file.path(out_dir, paste0("ViralGene_Ridges_SINGLECURVE_SQUARE_", ts, ".pdf"))

ggsave(png_file, final_plot, width = 13, height = 13, dpi = 600)
ggsave(pdf_file, final_plot, width = 13, height = 13, device = cairo_pdf)

cat("\nSaved:\n", png_file, "\n", pdf_file, "\n")
