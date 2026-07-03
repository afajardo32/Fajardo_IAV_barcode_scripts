#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

rds_path <- "/Users/alvarofajardo/Desktop/Justin/untitled folder/seurat_10x_24hpi_SCTnormalized.rds"
out_dir <- "/Users/alvarofajardo/Desktop/Justin/Figure_1_Source_Data"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

segment_list <- setNames(
  list(
    c("PR8-PB2-1-1171", "PR8-PB2-1172-2341"),
    c("PR8-PB1-1-1171", "PR8-PB1-1172-2341"),
    c("PR8-PA-1-1117",  "PR8-PA-1118-2233"),
    c("PR8-HA"),
    c("PR8-NP"),
    c("PR8-NA"),
    c("PR8-M1"),
    c("PR8-M2"),
    c("PR8-NS1"),
    c("PR8-NS2")
  ),
  c("PB2", "PB1", "PA", "HA", "NP", "NA", "M1", "M2", "NS1", "NS2")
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

viral_features <- unique(unlist(segment_list))
viral_features_present <- intersect(viral_features, rownames(counts_mat))
viral_mat <- counts_mat[viral_features_present, cells, drop = FALSE]

segment_counts <- data.frame(cell_id = cells)

for (seg in names(segment_list)) {
  features <- intersect(segment_list[[seg]], rownames(counts_mat))

  if (length(features) == 0) {
    segment_counts[[seg]] <- 0
  } else {
    segment_counts[[seg]] <- as.numeric(Matrix::colSums(counts_mat[features, cells, drop = FALSE]))
  }
}

total_viral_UMIs <- Matrix::colSums(viral_mat)
total_cell_UMIs <- Matrix::colSums(counts_mat[, cells, drop = FALSE)

)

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
  list(umap, clusters, viral_summary, segment_counts, ifn_df, mx1_df)
)

fig1E_dir <- file.path(out_dir, "Fig1E_24hpi_UMAP_clusters")
fig1F_dir <- file.path(out_dir, "Fig1F_24hpi_viral_burden_infection_status")
fig1G_dir <- file.path(out_dir, "Fig1G_24hpi_IFN_positive_cells")
fig1H_dir <- file.path(out_dir, "Fig1H_24hpi_MX1_expression")

dir.create(fig1E_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig1F_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig1G_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig1H_dir, showWarnings = FALSE, recursive = TRUE)

fig1E <- master[, c("cell_id", "UMAP_1", "UMAP_2", "seurat_cluster")]

fig1F_cols <- c(
  "cell_id", "UMAP_1", "UMAP_2", "seurat_cluster",
  "total_viral_UMIs", "total_cell_UMIs", "viral_fraction", "infected",
  names(segment_list)
)

fig1G_cols <- c(
  "cell_id", "UMAP_1", "UMAP_2", "seurat_cluster",
  ifn_present, "IFN_positive"
)

fig1H <- master[, c("cell_id", "UMAP_1", "UMAP_2", "seurat_cluster", "MX1_counts", "MX1_positive")]

write_csv(fig1E, file.path(fig1E_dir, "Fig1E_24hpi_UMAP_clusters_source_data.csv"))
write_csv(master[, fig1F_cols, drop = FALSE], file.path(fig1F_dir, "Fig1F_24hpi_viral_burden_infection_status_source_data.csv"))
write_csv(master[, fig1G_cols, drop = FALSE], file.path(fig1G_dir, "Fig1G_24hpi_IFN_positive_cells_source_data.csv"))
write_csv(fig1H, file.path(fig1H_dir, "Fig1H_24hpi_MX1_expression_source_data.csv"))
write_csv(master, file.path(out_dir, "Figure1_24hpi_master_source_data.csv"))
