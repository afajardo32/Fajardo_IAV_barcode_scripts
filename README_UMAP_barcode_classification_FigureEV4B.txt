UMAP barcode classification plot

This script generates a six-panel UMAP plot showing the spatial distribution of barcode classification groups.

Required input

A table in .xlsx, .xls, .csv, .tsv, or .txt format containing:

umap_1
umap_2
Class_Group

If Class_Group is not present, the script can derive it from Cell_Class.

Accepted Class_Group values are:

Depleted
Enriched
Neutral
Mixed
No barcode

Usage

Rscript plot_umap_barcode_classification.R source_data.xlsx output_prefix

Optional sheet name or number for Excel files:

Rscript plot_umap_barcode_classification.R source_data.xlsx output_prefix UMAP_Source_Data

Output

output_prefix.png
output_prefix.pdf

Required R packages

readxl
readr
dplyr
ggplot2
stringr
patchwork
