Script:
plot_IRF7_expression.R

Purpose:
Generates a violin plot of IRF7 expression grouped by cluster.

Input:
An Excel source-data file (.xlsx) containing cell-level expression values.

Required columns:
seurat_clusters
IRF7

Usage:
Rscript plot_IRF7_expression.R <source_data.xlsx> [output_directory]

Outputs:
IRF7_expression_by_cluster.png
IRF7_expression_by_cluster.pdf

Required R packages:
readxl
ggplot2
