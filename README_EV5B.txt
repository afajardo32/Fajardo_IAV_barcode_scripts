Figure EV5B scripts

Files:
export_EV5B_source_data.py
plot_EV5B_from_source_data.py

Input for export_EV5B_source_data.py:
A cell-level Excel workbook with one row per cell, a biological-replicate column, and a column containing the barcode cluster or barcode clusters detected in that cell. Multiple barcode clusters within the barcode column should be separated by semicolons, commas, or vertical bars.

Output of export_EV5B_source_data.py:
EV5B source-data Excel workbook with cell-level barcode assignments, cell-rarefaction summary values, and per-iteration subsampling values.

Run:
python3 export_EV5B_source_data.py input_cell_metadata.xlsx EV5B_source_data.xlsx biological_replicate_column barcode_cluster_column 200 123
python3 plot_EV5B_from_source_data.py EV5B_source_data.xlsx Figure_EV5B

The panel reconstructs barcode rarefaction by profiled cell number. Cells are subsampled within each biological replicate, and the number of unique cell-associated barcode clusters recovered at each depth is quantified. Lines show the median across 200 iterations.
