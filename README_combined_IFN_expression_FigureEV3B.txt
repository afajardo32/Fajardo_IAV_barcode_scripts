Script:
plot_combined_IFN_expression.R

Purpose:
Generates a violin plot of combined interferon expression grouped by cluster.

Input:
An Excel source-data file (.xlsx) containing cell-level expression values.

Required columns:
seurat_clusters
IFN_sum

The IFN_sum column should contain the per-cell combined expression value for IFNB1, IFNL1, IFNL2, and IFNL3.

Usage:
Rscript plot_combined_IFN_expression.R <source_data.xlsx> [output_directory]

Outputs:
combined_IFN_expression_by_cluster.png
combined_IFN_expression_by_cluster.pdf

Required R packages:
readxl
ggplot2
