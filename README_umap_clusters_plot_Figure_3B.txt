UMAP cluster plot

This script generates a UMAP scatter plot colored by Seurat cluster identity.

Input file
The script expects an Excel file named:

SourceData_UMAP_Clusters.xlsx

Required columns:
cell
umap_1
umap_2
seurat_clusters

What the script does
1. Reads the Excel source-data file.
2. Checks that all required columns are present.
3. Converts seurat_clusters into an ordered factor.
4. Plots each cell using umap_1 and umap_2 coordinates.
5. Colors cells by seurat_clusters using an extended Seurat-like color palette.
6. Adds cluster number labels at the median UMAP position of each cluster.
7. Uses Helvetica as the base font.
8. Exports high-resolution PNG and PDF files using Cairo.
9. Exports the source table used for plotting as CSV.

Outputs
All outputs are written to a folder named:

figures

Generated files:
UMAP_Clusters_<timestamp>.png
UMAP_Clusters_<timestamp>.pdf
UMAP_Clusters_source_table_used_<timestamp>.csv

Required R packages
readxl
dplyr
ggplot2
glue
Cairo

