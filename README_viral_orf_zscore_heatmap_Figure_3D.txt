Viral ORF Z-score heatmap

This script generates a heatmap showing relative viral transcript abundance across Seurat clusters.

Input file
The script expects an Excel file named:

SourceData_Viral_ORF_Heatmap.xlsx

Required columns:
seurat_clusters
PB2_deduped_logNorm
PB1_deduped_logNorm
PA_deduped_logNorm
HA_deduped_logNorm
NP_deduped_logNorm
NA_deduped_logNorm
M1_deduped_logNorm
M2_deduped_logNorm
NS1_deduped_logNorm
NS2_deduped_logNorm

What the script does
1. Reads the source-data Excel file.
2. Calculates the mean expression of each viral ORF per Seurat cluster.
3. Calculates Total_Viral as the sum of the mean values of all viral ORFs per cluster.
4. Z-score normalizes each ORF across clusters.
5. Clips Z-scores to the range -3 to +3.
6. Plots a heatmap with ORFs as rows and Seurat clusters as columns.
7. Places Total_Viral as the top row of the heatmap.
8. Uses a blue-white-red Z-score color scale.
9. Uses Helvetica when available.
10. Exports high-quality PNG and PDF files using Cairo.
11. Exports the long-format table used for plotting as CSV.

Outputs
All outputs are written to a folder named:

figures

Generated files:
Heatmap_Viral_ORFs_Zscore_WITH_TOTAL_<timestamp>.png
Heatmap_Viral_ORFs_Zscore_WITH_TOTAL_<timestamp>.pdf
Heatmap_Viral_ORFs_Zscore_WITH_TOTAL_source_table_<timestamp>.csv

Required R packages
readxl
dplyr
tidyr
ggplot2
grid
cowplot
gridExtra
Cairo

