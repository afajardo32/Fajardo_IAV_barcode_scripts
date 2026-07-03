DEG heatmap plotting script

File
plot_DEG_heatmap_from_source_data.R

Purpose
This script generates a DEG heatmap from an Excel source-data table.

Required R packages
readxl, dplyr, tidyr, ggplot2, Cairo, grid.

Input
An Excel file containing the following sheets:

1. heatmap_wide
Required columns:
- cell_id
- cluster
- one column per gene containing scaled expression/Z-score values

2. gene_order
Required column:
- gene

This sheet defines the gene order used in the heatmap. Duplicate genes are ignored after their first occurrence.

3. cluster_order
Required column:
- cluster

This sheet defines the cluster order used in the top annotation bar and in the cell ordering.

Usage from terminal
Rscript plot_DEG_heatmap_from_source_data.R source_data.xlsx [output_prefix]

Example
Rscript plot_DEG_heatmap_from_source_data.R DEG_heatmap_source_data.xlsx DEG_heatmap

Usage from R or RStudio
xlsx_path <- "/path/to/DEG_heatmap_source_data.xlsx"
out_prefix <- "/path/to/DEG_heatmap"
source("plot_DEG_heatmap_from_source_data.R")

Output
The script generates:

- output_prefix_heatmap.png
- output_prefix_heatmap.pdf

Plot details
Cells are ordered by cluster according to the cluster_order sheet.
Genes are ordered according to the gene_order sheet.
The heatmap displays scaled expression/Z-score values.
For visualization, Z-score values are capped between -2.5 and 2.5.
The color scale is centered at 0.
The top bar indicates cluster identity.
The exported PNG is 600 dpi.
The exported PDF is generated using Cairo.
