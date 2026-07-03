#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(readxl)
    library(ggforce)
    library(ggpubr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
    stop("Usage: Rscript generate_sinaplot_viral_transcripts_by_barcodes.R <source_data.xlsx> [output_directory]")
}

input_file <- args[1]
out_dir <- ifelse(length(args) >= 2, args[2], dirname(normalizePath(input_file)))
ts <- format(Sys.time(), "%Y%m%d-%H%M%S")

if ("Helvetica" %in% names(pdfFonts())) {
    helv <- "Helvetica"
} else if ("Helvetica" %in% names(postscriptFonts())) {
    helv <- "Helvetica"
} else {
    helv <- theme_get()$text$family
}

data_raw <- read_excel(input_file)

required_cols <- c("Num_Clusters", "Total_Transcripts_Deduped_logNorm")
missing_cols <- setdiff(required_cols, colnames(data_raw))
if (length(missing_cols) > 0) {
    stop("Missing required column(s): ", paste(missing_cols, collapse = ", "))
}

df <- data_raw %>%
    mutate(
        Num_Barcodes = case_when(
            Num_Clusters == 0 ~ "0",
            Num_Clusters == 1 ~ "1",
            Num_Clusters == 2 ~ "2",
            Num_Clusters == 3 ~ "3",
            Num_Clusters == 4 ~ "4",
            Num_Clusters >= 5 ~ "5+",
            TRUE ~ NA_character_
        ),
        Num_Barcodes = factor(Num_Barcodes, levels = c("0", "1", "2", "3", "4", "5+")),
        logNorm_total = Total_Transcripts_Deduped_logNorm
    ) %>%
    filter(!is.na(Num_Barcodes), !is.na(logNorm_total))

pal <- c(
    "0"  = "#7D1F1F",
    "1"  = "#C44727",
    "2"  = "#E06B2D",
    "3"  = "#1C86A3",
    "4"  = "#145EA8",
    "5+" = "#4A1F6F"
)

stats_df <- df %>%
    group_by(Num_Barcodes) %>%
    summarise(
        media = mean(logNorm_total),
        sd = sd(logNorm_total),
        .groups = "drop"
    ) %>%
    mutate(
        x = as.numeric(Num_Barcodes),
        ymin = media - sd,
        ymax = media + sd
    )

comparisons <- list(
    c("0", "1"),
    c("1", "2"),
    c("2", "3"),
    c("3", "4"),
    c("4", "5+")
)

label_y <- 8.35 + 0.22 * (0:(length(comparisons) - 1))

p <- ggplot(df, aes(x = Num_Barcodes, y = logNorm_total, color = Num_Barcodes)) +
    geom_sina(size = 1.0, alpha = 0.55, maxwidth = 0.55) +
    geom_rect(
        data = stats_df,
        aes(xmin = x - 0.28, xmax = x + 0.28, ymin = ymin, ymax = ymax, fill = Num_Barcodes),
        inherit.aes = FALSE,
        alpha = 0.17,
        color = NA
    ) +
    geom_segment(
        data = stats_df,
        aes(x = x - 0.28, xend = x + 0.28, y = media, yend = media),
        inherit.aes = FALSE,
        linewidth = 0.7,
        color = "black"
    ) +
    scale_color_manual(values = pal) +
    scale_fill_manual(values = pal) +
    stat_compare_means(
        comparisons = comparisons,
        method = "wilcox.test",
        label = "p.signif",
        hide.ns = FALSE,
        bracket.size = 0.4,
        size = 5,
        tip.length = 0.003,
        label.y = label_y
    ) +
    scale_y_continuous(
        limits = c(0, 9.8),
        expand = expansion(mult = c(0, 0.02))
    ) +
    xlab("Number of Barcodes") +
    ylab("Viral Transcripts (LogNorm)") +
    theme_classic(base_size = 18) +
    theme(
        text = element_text(family = helv),
        legend.position = "none",
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16)
    )

png_file <- file.path(out_dir, paste0("sinaplot_viral_transcripts_by_barcodes_", ts, ".png"))
pdf_file <- file.path(out_dir, paste0("sinaplot_viral_transcripts_by_barcodes_", ts, ".pdf"))

ggsave(png_file, p, width = 6.5, height = 5, dpi = 450)
ggsave(pdf_file, p, width = 6.5, height = 5)

cat("Generated files:\n")
cat(png_file, "\n")
cat(pdf_file, "\n")
