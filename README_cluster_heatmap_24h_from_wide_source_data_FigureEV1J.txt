Viral cluster heatmap from source data

This script generates a viral-gene heatmap from a wide-format source-data CSV file.

Input
-----
A CSV file with one row per viral gene and one column per cluster/group.
The first column must be named:

viral_gene

All remaining columns must contain numeric values corresponding to the mean scaled expression Z-score for each cluster/group.

Example input structure:

viral_gene,0,1,2,3
PB2,0.12,-0.35,0.48,1.02
PB1,0.05,-0.21,0.33,0.74
PA,-0.10,-0.40,0.20,0.61

Usage
-----
Rscript make_viral_cluster_heatmap_from_wide_source_data.R <heatmap_wide.csv> <output_prefix>

Example:
Rscript make_viral_cluster_heatmap_from_wide_source_data.R viral_cluster_heatmap_heatmap_wide.csv viral_cluster_heatmap

Output
------
The script generates:

<output_prefix>.png
<output_prefix>.pdf

Required R packages
-------------------
readr
ComplexHeatmap
circlize
grid

Method
------
The script reads the wide-format source-data matrix, preserves the viral-gene order PB2, PB1, PA, HA, NA, NP, M1, M2, NS1, NS2 when present, and plots the matrix using ComplexHeatmap without row or column clustering.

The color scale is centered at zero and maps low values to blue, zero to white, and high values to red.
