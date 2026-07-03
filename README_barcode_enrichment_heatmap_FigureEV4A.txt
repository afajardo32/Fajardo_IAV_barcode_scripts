Barcode enrichment heatmap

This script generates a heatmap showing the enrichment class of each barcode across biological replicates.

Input

The script accepts either:

1. A source-data Excel file containing these sheets:
   - Heatmap_Long_PlotReady
   - Group_Labels
   - Plot_Colors

or

2. An Excel file containing a barcode table with:
   - one column named Cluster
   - replicate classification columns ending in Class

The classification columns must contain values such as Enriched, Depleted, Neutral, or Lost. Lost is plotted as Neutral.

Output

The script generates:

- <output_prefix>.png
- <output_prefix>.pdf

Usage

Rscript generate_barcode_enrichment_heatmap.R input.xlsx output_prefix

If the input workbook has multiple sheets and does not contain the source-data sheets listed above, provide the barcode-table sheet name:

Rscript generate_barcode_enrichment_heatmap.R input.xlsx output_prefix Barcodes_in_Cells

Required R packages

- readxl
- dplyr
- tidyr
- ggplot2
- Cairo

Figure logic

Only barcodes enriched in at least one replicate are plotted. Barcodes are grouped by the number of replicates in which they are classified as Enriched. Groups are ordered from barcodes enriched in one replicate to barcodes enriched in all replicates. Tile colors are Enriched = red, Depleted = blue, and Neutral = white.
