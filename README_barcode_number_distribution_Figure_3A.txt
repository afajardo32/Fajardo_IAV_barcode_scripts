Barcode number distribution barplot

This script generates a barplot showing the percentage of cells grouped by the number of detected barcodes.

Input file
The script expects an Excel file named:

SourceData_BarcodeNumber_Distribution.xlsx

Required column:
Num_Clusters

Optional column:
cellID

What the script does
1. Reads the Excel source-data file.
2. Counts how many cells have each Num_Clusters value.
3. Converts counts into percentages of total cells.
4. Generates a barplot using an extended Seurat-like color palette.
5. Labels each bar with the percentage using one decimal place.
6. Uses Helvetica as the base font.
7. Exports high-resolution PNG and PDF files using Cairo.
8. Exports the summarized table used for plotting as CSV.

Outputs
All outputs are written to a folder named:

figures

Generated files:
BarcodeNumber_Distribution_<timestamp>.png
BarcodeNumber_Distribution_<timestamp>.pdf
BarcodeNumber_Distribution_source_table_<timestamp>.csv

Required R packages
readxl
dplyr
ggplot2
glue
Cairo

Example use
Place the script and the Excel file in the same folder, then run:

Rscript barcode_number_distribution_barplot.R
