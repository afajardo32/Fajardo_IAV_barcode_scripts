Viral heatmap from source-data table
===================================

This script generates a viral gene expression heatmap from a wide source-data CSV table.

Input
-----
A CSV file with one row per viral gene and one column per cell group or cluster.
The first column must be named:

viral_gene

Example format:

viral_gene,0,1,2,3,IFNL+
PB2,0.12,-0.45,0.31,0.08,1.22
PB1,0.05,-0.18,0.44,-0.09,1.10
PA,-0.20,0.14,0.37,-0.11,0.95

Values should correspond to the mean scaled expression / Z-score used for the heatmap.

Required R packages
-------------------
readr
pheatmap
grid
gridExtra
ggplot2
cowplot

Usage
-----
Rscript make_viral_heatmap_from_source_data.R input_wide.csv output_prefix

Example
-------
Rscript make_viral_heatmap_from_source_data.R HEATMAP_SOURCE_DATA_wide.csv viral_heatmap

Output
------
viral_heatmap.png
viral_heatmap.pdf

Notes
-----
Rows and columns are plotted in the same order as provided in the input CSV.
No row or column clustering is applied.
The heatmap uses a blue-white-red Z-score color scale and exports both PNG and PDF files.
