#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

rds_path <- "/Users/alvarofajardo/Desktop/Justin/8 hs/PR8_8h_analysis_output/PR8_8hpi_seurat_20251112-193915.rds"
out_dir <- "/Users/alvarofajardo/Desktop/Justin/Figure_1_Source_Data"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

viral_genes <- c(
  "PR8-PB2", "PR8-PB1", "PR8-PA", "PR8-HA", "PR8-NP",
  "PR8-NA", "PR8-M1", "PR8-M2", "PR8-NS1", "PR8-NS2"
)

ifn_genes <- c("IFNB1", "IFNL1", "IFNL2", "IFNL3", "IFNL4")
mx1_gene <- "MX1"

get_counts_matrix <- function(seu) {
  for (assay in unique(c("RNA", "SCT", Assays(seu)))) {
    if (!assay %in% Assays(seu)) next

    mat <- tryCatch(
      GetAssayData(seu, assay = assay, layer = "counts"),
      error = function(e) {
        tryCatch(
          GetAssayData(seu, assay = assay, slot = "counts"),
          error = function(e2) NULL
        )
      }
    )

    if (!is.null(mat) && nrow(mat) > 0 && ncol(mat) > 0) return(mat)
  }

  stop("No counts matrix found.")
}

write_csv <- function(df, file) {
  write.csv(df, file = file, row.names = FALSE, quote = TRUE)
}

seu <- readRDS(rds_path)

if ("seurat_clusters" %in% colnames(seu@meta.data)) {
  Idents(seu) <- "seurat_clusters"
}

counts_mat <- get_counts_matrix(seu)
cells <- colnames(seu)

umap <- as.data.frame(Embeddings(seu, "umap"))
colnames(umap)[1:2] <- c("UMAP_1", "UMAP_2")
umap$cell_id <- rownames(umap)

clusters <- data.frame(
  cell_id = cells,
  seurat_cluster = as.character(Idents(seu)),
  stringsAsFactors = FALSE
)

viral_genes_present <- intersect(viral_genes, rownames(counts_mat))
viral_mat <- counts_mat[viral_genes_present, cells, drop = FALSE]

viral_counts <- as.data.frame(t(as.matrix(viral_mat)))
viral_counts$cell_id <- rownames(viral_counts)

total_viral_UMIs <- Matrix::colSums(viral_mat)
total_cell_UMIs <- Matrix::colSums(counts_mat[, cells, drop = FALSE])

viral_summary <- data.frame(
  cell_id = cells,
  total_viral_UMIs = as.numeric(total_viral_UMIs),
  total_cell_UMIs = as.numeric(total_cell_UMIs),
  viral_fraction = as.numeric(total_viral_UMIs / total_cell_UMIs),
  infected = ifelse(as.numeric(total_viral_UMIs / total_cell_UMIs) > 0.10, 1, 0),
  stringsAsFactors = FALSE
)

ifn_present <- intersect(ifn_genes, rownames(counts_mat))

if (length(ifn_present) > 0) {
  ifn_df <- as.data.frame(t(as.matrix(counts_mat[ifn_present, cells, drop = FALSE])))
  ifn_df$cell_id <- rownames(ifn_df)
  ifn_df$IFN_positive <- ifelse(
    rowSums(ifn_df[, ifn_present, drop = FALSE] > 0, na.rm = TRUE) > 0,
    1,
    0
  )
} else {
  ifn_df <- data.frame(cell_id = cells, IFN_positive = NA)
}

if (mx1_gene %in% rownames(counts_mat)) {
  mx1_counts <- as.numeric(counts_mat[mx1_gene, cells])
  mx1_df <- data.frame(
    cell_id = cells,
    MX1_counts = mx1_counts,
    MX1_positive = ifelse(mx1_counts > 0, 1, 0),
    stringsAsFactors = FALSE
  )
} else {
  mx1_df <- data.frame(cell_id = cells, MX1_counts = NA, MX1_positive = NA)
}

master <- Reduce(
  function(x, y) merge(x, y, by = "cell_id", all = TRUE),
  list(umap, clusters, viral_summary, viral_counts, ifn_df, mx1_df)
)

fig1A_dir <- file.path(out_dir, "Fig1A_8hpi_UMAP_clusters")
fig1B_dir <- file.path(out_dir, "Fig1B_8hpi_viral_burden_infection_status")
fig1C_dir <- file.path(out_dir, "Fig1C_8hpi_IFN_positive_cells")
fig1D_dir <- file.path(out_dir, "Fig1D_8hpi_MX1_expression")

dir.create(fig1A_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig1B_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig1C_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig1D_dir, showWarnings = FALSE, recursive = TRUE)

fig1A <- master[, c("cell_id", "UMAP_1", "UMAP_2", "seurat_cluster")]

fig1B_cols <- c(
  "cell_id", "UMAP_1", "UMAP_2", "seurat_cluster",
  "total_viral_UMIs", "total_cell_UMIs", "viral_fraction", "infected",
  viral_genes_present
)

fig1C_cols <- c(
  "cell_id", "UMAP_1", "UMAP_2", "seurat_cluster",
  ifn_present, "IFN_positive"
)

fig1D <- master[, c("cell_id", "UMAP_1", "UMAP_2", "seurat_cluster", "MX1_counts", "MX1_positive")]

write_csv(fig1A, file.path(fig1A_dir, "Fig1A_8hpi_UMAP_clusters_source_data.csv"))
write_csv(master[, fig1B_cols, drop = FALSE], file.path(fig1B_dir, "Fig1B_8hpi_viral_burden_infection_status_source_data.csv"))
write_csv(master[, fig1C_cols, drop = FALSE], file.path(fig1C_dir, "Fig1C_8hpi_IFN_positive_cells_source_data.csv"))
write_csv(fig1D, file.path(fig1D_dir, "Fig1D_8hpi_MX1_expression_source_data.csv"))
write_csv(master, file.path(out_dir, "Figure1_8hpi_master_source_data.csv"))
