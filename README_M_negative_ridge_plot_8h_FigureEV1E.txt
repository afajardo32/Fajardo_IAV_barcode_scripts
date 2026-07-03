This script generates the 8 hpi ridge-plot figure overlaying all cells with the M-negative cells subset.

Input
- One all-cells Excel source-data file with:
  cell_id, PB2, PB1, PA, HA, NP, NA, M1, M2, NS1, NS2, total_viral
- One subset CSV file for M-negative cells. The subset file must contain the same viral gene columns and either total_viral or total_viral_10genes.

What the script does
- Reads the all-cells Excel table.
- Reads the M-negative cells subset CSV table.
- Plots viral-gene count distributions for all cells.
- Overlays the M-negative cells distributions in grey, scaled to 0.25.
- Plots total viral count density for all cells and the same subset.
- Exports PNG and PDF files.

Usage
Rscript generate_M_negative_ridge_plot_8h.R all_cells_source_data.xlsx Cells_M_negative.csv output_directory output_prefix

Example
Rscript generate_M_negative_ridge_plot_8h.R viral_ridge_source_data_8h.xlsx Cells_M_negative.csv results Ridges_scaled025_M_negative_8h

Required R packages
readxl, readr, dplyr, ggplot2, ggridges, tidyr, patchwork, scales
