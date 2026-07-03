This script generates a composite ridge-plot figure from an Excel source-data table.

Input
- One .xlsx file with the following columns:
  cell_id, PB2, PB1, PA, HA, NP, NA, M1, M2, NS1, NS2, total_viral

What the script does
- Reads the Excel table.
- Generates ridge plots for the distribution of counts of each viral gene across all cells.
- Generates a histogram for total viral counts across all cells.
- Uses log10 x-axes and exports the final figure as PNG and PDF.

Output
- One PNG file.
- One PDF file.

Usage
Rscript generate_viral_ridge_plot_8h.R input_file.xlsx output_directory output_prefix

Example
Rscript generate_viral_ridge_plot_8h.R viral_ridge_source_data_8h.xlsx results Ridges_log10_minorTicks_ALLCELLS_8h

Required R packages
readxl, dplyr, ggplot2, ggridges, tidyr, patchwork, scales
